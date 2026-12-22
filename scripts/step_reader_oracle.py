#!/usr/bin/env python3
"""Write a STEP corpus (AP203/AP214/AP242) with original Open CASCADE (OCP) and
record OCCT's volume, area and topology counts for every file.

    python scripts/step_reader_oracle.py target/step_corpus
    cargo test -p occt-rs --release --test r03_step_corpus -- --ignored --nocapture

Every file is read back with OCCT before its numbers are recorded, so the
manifest describes what an OCCT consumer sees. `manifest.tsv` columns:
file, case, schema, volume, area, solids, shells, faces, edges, vertices, then
volume and area by the second quadrature.
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepLib import BRepLib
from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert,
                                BRepBuilderAPI_Sewing, BRepBuilderAPI_Transform)
from OCP.BRepFilletAPI import BRepFilletAPI_MakeChamfer, BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepOffsetAPI import (BRepOffsetAPI_MakeOffsetShape, BRepOffsetAPI_MakePipe,
                               BRepOffsetAPI_MakePipeShell, BRepOffsetAPI_MakeThickSolid,
                               BRepOffsetAPI_ThruSections)
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.Geom import Geom_CylindricalSurface, Geom_Hyperbola, Geom_Parabola
from OCP.Geom2d import Geom2d_Line
from OCP.GeomAPI import GeomAPI_Interpolate, GeomAPI_PointsToBSpline
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideClosed
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TColgp import TColgp_Array1OfPnt, TColgp_HArray1OfPnt
from OCP.TopAbs import (TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID,
                        TopAbs_VERTEX)
from OCP.TopExp import TopExp, TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopTools import TopTools_IndexedMapOfShape, TopTools_ListOfShape
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import (gp_Ax1, gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Dir2d, gp_Elips, gp_Pnt,
                    gp_Pnt2d, gp_Trsf, gp_Vec)

SCHEMAS = {"ap203": "AP203", "ap214": "AP214IS", "ap242": "AP242DIS"}


def pnt(x, y, z):
    return gp_Pnt(float(x), float(y), float(z))


def spline(points):
    array = TColgp_Array1OfPnt(1, len(points))
    for i, p in enumerate(points, 1):
        array.SetValue(i, pnt(*p))
    return GeomAPI_PointsToBSpline(array).Curve()


def edge(*args):
    return BRepBuilderAPI_MakeEdge(*args).Edge()


def wire(*edges):
    maker = BRepBuilderAPI_MakeWire()
    for item in edges:
        maker.Add(item)
    return maker.Wire()


def face(outer):
    return BRepBuilderAPI_MakeFace(outer, True).Face()


def circle(z, radius, x=0.0, y=0.0):
    ax = gp_Ax2(pnt(x, y, z), gp_Dir(0, 0, 1))
    return wire(edge(gp_Circ(ax, float(radius))))


def box(dx, dy, dz, at=(0, 0, 0)):
    return BRepPrimAPI_MakeBox(pnt(*at), float(dx), float(dy), float(dz)).Shape()


def cylinder(radius, height, at=(0, 0, 0), axis=(0, 0, 1)):
    ax = gp_Ax2(pnt(*at), gp_Dir(*axis))
    return BRepPrimAPI_MakeCylinder(ax, float(radius), float(height)).Shape()


def explore(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def unique(shape, kind):
    found = TopTools_IndexedMapOfShape()
    TopExp.MapShapes_s(shape, kind, found)
    return found.Size()


def move(shape, translation=(0, 0, 0), angle=0.0, axis=(0, 0, 1)):
    rotation = gp_Trsf()
    rotation.SetRotation(gp_Ax1(pnt(0, 0, 0), gp_Dir(*axis)), angle)
    shift = gp_Trsf()
    shift.SetTranslation(gp_Vec(*[float(v) for v in translation]))
    return shape.Moved(TopLoc_Location(shift.Multiplied(rotation)))


def compound(*shapes):
    builder, result = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(result)
    for item in shapes:
        builder.Add(result, item)
    return result


def filleted_box(radius=2.0, edges=None):
    base = box(20, 15, 10)
    maker = BRepFilletAPI_MakeFillet(base)
    for i, item in enumerate(explore(base, TopAbs_EDGE)):
        if edges is None or i in edges:
            maker.Add(radius, TopoDS.Edge_s(item))
    return maker.Shape()


def loft(ruled=False, solid=True):
    maker = BRepOffsetAPI_ThruSections(solid, ruled)
    for z, r in ((0, 10), (8, 6), (16, 9), (24, 4)):
        maker.AddWire(circle(z, r))
    maker.Build()
    return maker.Shape()


def swept():
    path = spline([(0, 0, 0), (0, 0, 10), (5, 0, 18), (12, 4, 24)])
    profile = wire(edge(gp_Circ(gp_Ax2(pnt(0, 0, 0), gp_Dir(0, 0, 1)), 2.0)))
    return BRepOffsetAPI_MakePipe(wire(edge(path)), face(profile)).Shape()


def revolved_spline():
    profile = spline([(5, 0, 0), (8, 0, 4), (4, 0, 9), (6, 0, 14)])
    loop = wire(edge(profile), edge(pnt(6, 0, 14), pnt(2, 0, 14)),
                edge(pnt(2, 0, 14), pnt(2, 0, 0)), edge(pnt(2, 0, 0), pnt(5, 0, 0)))
    axis = gp_Ax1(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    return BRepPrimAPI_MakeRevol(face(loop), axis).Shape()


def extruded_spline():
    profile = spline([(0, 0, 0), (4, 3, 0), (8, -1, 0), (12, 2, 0)])
    loop = wire(edge(profile), edge(pnt(12, 2, 0), pnt(12, 10, 0)),
                edge(pnt(12, 10, 0), pnt(0, 10, 0)), edge(pnt(0, 10, 0), pnt(0, 0, 0)))
    return BRepPrimAPI_MakePrism(face(loop), gp_Vec(0, 0, 7)).Shape()


def ellipse_prism():
    ax = gp_Ax2(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    loop = wire(edge(gp_Elips(ax, 9.0, 4.0)))
    return BRepPrimAPI_MakePrism(face(loop), gp_Vec(0, 0, 6)).Shape()


def polygon_prism():
    pts = [(0, 0, 0), (10, 0, 0), (10, 4, 0), (4, 4, 0), (4, 12, 0), (0, 12, 0)]
    loop = wire(*[edge(pnt(*a), pnt(*b)) for a, b in zip(pts, pts[1:] + pts[:1])])
    return BRepPrimAPI_MakePrism(face(loop), gp_Vec(0, 0, 5)).Shape()


def plate_with_holes():
    shape = box(30, 20, 4)
    for x, y in ((6, 6), (24, 6), (6, 14), (24, 14)):
        shape = BRepAlgoAPI_Cut(shape, cylinder(2.5, 8, (x, y, -2))).Shape()
    return shape


def thick_shell():
    base = box(20, 16, 12)
    faces = list(explore(base, TopAbs_FACE))
    removed = TopTools_ListOfShape()
    removed.Append(faces[5])
    maker = BRepOffsetAPI_MakeThickSolid()
    maker.MakeThickSolidByJoin(base, removed, -1.5, 1e-4)
    return maker.Shape()


def hollow_box():
    return BRepAlgoAPI_Cut(box(20, 20, 20), box(10, 10, 10, (5, 5, 5))).Shape()


def open_shell():
    plate = plate_with_holes()
    faces = list(explore(plate, TopAbs_FACE))
    top = max(faces, key=area_of)
    return top


def area_of(shape):
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props)
    return props.Mass()


def offset_loft():
    maker = BRepOffsetAPI_MakeOffsetShape()
    maker.PerformByJoin(loft(), 1.0, 1e-4)
    return maker.Shape()


def nurbs(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def mirrored(shape):
    t = gp_Trsf()
    t.SetMirror(gp_Ax2(pnt(0, 0, 0), gp_Dir(1, 0, 0)))
    return BRepBuilderAPI_Transform(shape, t, True).Shape()


def assembly():
    part = BRepAlgoAPI_Cut(box(10, 6, 4), cylinder(1.5, 8, (5, 3, -2))).Shape()
    pin = cylinder(1.0, 9)
    inner = compound(part, move(pin, (20, 0, 0), math.pi / 3, (1, 0, 0)))
    return compound(inner, move(inner, (0, 30, 5), math.pi / 2),
                    move(part, (-15, -4, 2), math.pi / 6, (0, 1, 0)))


def cut(a, b):
    return BRepAlgoAPI_Cut(a, b).Shape()


def common(a, b):
    return BRepAlgoAPI_Common(a, b).Shape()


def prism(loop, height):
    return BRepPrimAPI_MakePrism(face(loop), gp_Vec(0, 0, float(height))).Shape()


def parabola_prism():
    ax = gp_Ax2(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    curve = Geom_Parabola(ax, 2.0)
    arc = edge(curve, -5.0, 4.0)
    a, b = curve.Value(-5.0), curve.Value(4.0)
    return prism(wire(arc, edge(b, a)), 3)


def hyperbola_prism():
    ax = gp_Ax2(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    curve = Geom_Hyperbola(ax, 3.0, 2.0)
    arc = edge(curve, -1.0, 1.4)
    a, b = curve.Value(-1.0), curve.Value(1.4)
    return prism(wire(arc, edge(b, a)), 3)


def periodic_spline(z, radii):
    n = len(radii)
    array = TColgp_HArray1OfPnt(1, n)
    for i, r in enumerate(radii):
        a = 2 * math.pi * i / n
        array.SetValue(i + 1, pnt(r * math.cos(a), r * math.sin(a), z))
    maker = GeomAPI_Interpolate(array, True, 1e-7)
    maker.Perform()
    return wire(edge(maker.Curve()))


def periodic_loft():
    maker = BRepOffsetAPI_ThruSections(True, False)
    maker.AddWire(periodic_spline(0, [9, 7, 8, 6, 9, 7]))
    maker.AddWire(periodic_spline(10, [5, 6, 5, 7, 5, 6]))
    maker.AddWire(periodic_spline(18, [7, 7, 8, 7, 6, 7]))
    maker.Build()
    return maker.Shape()


def periodic_prism():
    return prism(periodic_spline(0, [9, 4, 8, 5, 9, 4]), 5)


def revolved_ellipse():
    ax = gp_Ax2(pnt(8, 0, 0), gp_Dir(0, -1, 0))
    loop = wire(edge(gp_Elips(ax, 3.0, 1.5)))
    axis = gp_Ax1(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    return BRepPrimAPI_MakeRevol(face(loop), axis).Shape()


def revolved_partial():
    pts = [(2, 0, 0), (7, 0, 1), (5, 0, 8), (2, 0, 8)]
    loop = wire(*[edge(pnt(*a), pnt(*b)) for a, b in zip(pts, pts[1:] + pts[:1])])
    axis = gp_Ax1(pnt(0, 0, 0), gp_Dir(0, 0, 1))
    return BRepPrimAPI_MakeRevol(face(loop), axis, 4.0).Shape()


def helical_sweep():
    surface = Geom_CylindricalSurface(gp_Ax3(gp_Ax2(pnt(0, 0, 0), gp_Dir(0, 0, 1))), 8.0)
    line = Geom2d_Line(gp_Pnt2d(0, 0), gp_Dir2d(2 * math.pi, 6.0))
    turns = 1.5 * math.hypot(2 * math.pi, 6.0)
    path = BRepBuilderAPI_MakeEdge(line, surface, 0.0, turns).Edge()
    BRepLib.BuildCurves3d_s(path)
    spine = wire(path)
    ax = gp_Ax2(pnt(8, 0, 0), gp_Dir(0, 2 * math.pi * 8, 6.0))
    profile = wire(edge(gp_Circ(ax, 1.2)))
    maker = BRepOffsetAPI_MakePipeShell(spine)
    maker.SetMode(True)
    maker.Add(profile)
    maker.Build()
    maker.MakeSolid()
    return maker.Shape()


def variable_fillet():
    base = box(20, 15, 10)
    maker = BRepFilletAPI_MakeFillet(base)
    maker.Add(1.0, 4.0, TopoDS.Edge_s(next(iter(explore(base, TopAbs_EDGE)))))
    return maker.Shape()


def chamfer_cylinder():
    base = cylinder(6, 9)
    maker = BRepFilletAPI_MakeChamfer(base)
    for item in explore(base, TopAbs_EDGE):
        try:
            maker.Add(1.0, TopoDS.Edge_s(item))
        except Exception:
            pass
    return maker.Shape()


def filleted_cylinder():
    base = cylinder(6, 9)
    maker = BRepFilletAPI_MakeFillet(base)
    for item in explore(base, TopAbs_EDGE):
        maker.Add(1.5, TopoDS.Edge_s(item))
    return maker.Shape()


def open_box():
    faces = list(explore(box(10, 8, 6), TopAbs_FACE))[:5]
    sewing = BRepBuilderAPI_Sewing()
    for item in faces:
        sewing.Add(item)
    sewing.Perform()
    return sewing.SewedShape()


def square_to_circle():
    pts = [(-6, -6, 0), (6, -6, 0), (6, 6, 0), (-6, 6, 0)]
    square = wire(*[edge(pnt(*a), pnt(*b)) for a, b in zip(pts, pts[1:] + pts[:1])])
    maker = BRepOffsetAPI_ThruSections(True, False)
    maker.AddWire(square)
    maker.AddWire(circle(12, 4))
    maker.Build()
    return maker.Shape()


def periodic_prism_area():
    """Arc-length integration of the profile: both GProp quadratures miss its near-cusp."""
    edge_ = next(iter(explore(periodic_spline(0, [9, 4, 8, 5, 9, 4]), TopAbs_EDGE)))
    curve = BRepAdaptor_Curve(TopoDS.Edge_s(edge_))
    steps = 200000
    first, last = curve.FirstParameter(), curve.LastParameter()
    h = (last - first) / steps
    length = cap = 0.0
    p, d = gp_Pnt(), gp_Vec()
    for i in range(steps):
        curve.D1(first + (i + 0.5) * h, p, d)
        length += d.Magnitude() * h
        cap += 0.5 * (p.X() * d.Y() - p.Y() * d.X()) * h
    return 5 * length + 2 * abs(cap)


def harder_cases():
    sphere = BRepPrimAPI_MakeSphere(7.0).Shape()
    torus = BRepPrimAPI_MakeTorus(12.0, 3.0).Shape()
    cone = BRepPrimAPI_MakeCone(8.0, 2.0, 12.0).Shape()
    yield "sphere_drilled", cut(sphere, cylinder(2, 30, (0, 0, -15), (0, 0, 1)))
    yield "sphere_side_drilled", cut(sphere, cylinder(2, 30, (-15, 1, 2), (1, 0, 0)))
    yield "sphere_blind_side", cut(sphere, cylinder(2, 6, (3, 1, 2), (1, 0, 0)))
    yield "sphere_in_box", common(sphere, box(10, 10, 10, (-5, -5, -5)))
    yield "sphere_octant", common(sphere, box(10, 10, 10))
    yield "torus_drilled", cut(torus, cylinder(1.5, 20, (12, 0, -10)))
    yield "torus_halved", common(torus, box(40, 20, 10, (-20, 0.5, -5)))
    yield "torus_sliced", cut(torus, box(40, 40, 10, (-20, -20, 1)))
    yield "cylinder_cross_hole", cut(cylinder(6, 20), cylinder(2.5, 20, (-10, 0.7, 9), (1, 0, 0)))
    yield "cylinder_slotted", cut(cylinder(6, 20), box(4, 20, 8, (-2, -10, 6)))
    yield "cylinder_oblique", common(cylinder(4, 20), move(box(30, 30, 10, (-15, -15, 0)), (0, 0, 5), 0.4, (1, 0, 0)))
    yield "cone_hyperbola", cut(cone, box(20, 30, 20, (3, -15, -3)))
    yield "cone_parabola", cut(cone, move(box(30, 30, 30, (0, -15, -15)), (3, 0, 4), -math.atan(0.5), (0, 1, 0)))
    yield "cone_drilled", cut(cone, cylinder(1.5, 30, (-15, 0.5, 5), (1, 0, 0)))
    yield "parabola_prism", parabola_prism()
    yield "hyperbola_prism", hyperbola_prism()
    yield "periodic_loft", periodic_loft()
    yield "periodic_prism", periodic_prism()
    yield "periodic_loft_drilled", cut(periodic_loft(), cylinder(1.5, 40, (-20, 0.5, 8), (1, 0, 0)))
    yield "revolved_ellipse", revolved_ellipse()
    yield "revolved_partial", revolved_partial()
    yield "helical_sweep", helical_sweep()
    yield "variable_fillet", variable_fillet()
    yield "chamfer_cylinder", chamfer_cylinder()
    yield "filleted_cylinder", filleted_cylinder()
    yield "square_to_circle", square_to_circle()
    yield "mirrored_drilled", mirrored(cut(cylinder(6, 20), cylinder(2.5, 20, (-10, 0.7, 9), (1, 0, 0))))
    yield "nurbs_drilled", nurbs(cut(sphere, cylinder(2, 30, (0, 0, -15))))
    yield "nurbs_bool", nurbs(BRepAlgoAPI_Fuse(
        cylinder(4, 20, (0, 0, -10)), cylinder(3, 20, (-10, 0, 0), (1, 0, 0))).Shape())
    yield "open_box", open_box()


def cases():
    sphere = BRepPrimAPI_MakeSphere(7.0).Shape()
    torus = BRepPrimAPI_MakeTorus(12.0, 3.0).Shape()
    cone = BRepPrimAPI_MakeCone(6.0, 3.0, 9.0).Shape()
    apex = BRepPrimAPI_MakeCone(6.0, 0.0, 9.0).Shape()
    yield "box", box(10, 20, 30)
    yield "box_rotated", move(box(10, 20, 30), (3, -4, 5), 0.7, (1, 2, 3))
    yield "cylinder", cylinder(5, 12)
    yield "cylinder_tilted", cylinder(3, 8, (1, 2, 3), (1, 1, 1))
    yield "cone_frustum", cone
    yield "cone_apex", apex
    yield "sphere", sphere
    yield "torus", torus
    yield "half_sphere", BRepPrimAPI_MakeSphere(7.0, 0.0, math.pi / 2).Shape()
    yield "sphere_wedge", BRepPrimAPI_MakeSphere(7.0, -math.pi / 3, math.pi / 4, 1.9).Shape()
    yield "cylinder_wedge", BRepPrimAPI_MakeCylinder(5.0, 9.0, 4.2).Shape()
    yield "torus_wedge", BRepPrimAPI_MakeTorus(12.0, 3.0, 2.1).Shape()
    yield "ellipse_prism", ellipse_prism()
    yield "polygon_prism", polygon_prism()
    yield "filleted_box", filleted_box()
    yield "filleted_box_partial", filleted_box(2.0, {0, 2, 5})
    yield "plate_with_holes", plate_with_holes()
    yield "thick_shell", thick_shell()
    yield "hollow_box", hollow_box()
    yield "open_shell", open_shell()
    yield "loft", loft()
    yield "loft_ruled", loft(ruled=True)
    yield "swept", swept()
    yield "revolved_spline", revolved_spline()
    yield "extruded_spline", extruded_spline()
    yield "offset_loft", offset_loft()
    yield "nurbs_box", nurbs(box(10, 20, 30))
    yield "nurbs_cylinder", nurbs(cylinder(5, 12))
    yield "nurbs_sphere", nurbs(sphere)
    yield "nurbs_torus", nurbs(torus)
    yield "nurbs_filleted_box", nurbs(filleted_box())
    yield "bool_cyl_cyl", BRepAlgoAPI_Fuse(
        cylinder(4, 20, (0, 0, -10)), cylinder(3, 20, (-10, 0, 0), (1, 0, 0))).Shape()
    yield "bool_box_sphere", BRepAlgoAPI_Cut(
        box(10, 10, 10), BRepPrimAPI_MakeSphere(pnt(10, 10, 10), 6.0).Shape()).Shape()
    yield "bool_sphere_cyl", BRepAlgoAPI_Common(sphere, cylinder(4, 20, (1, 0, -10))).Shape()
    yield "mirrored", mirrored(filleted_box(1.5, {0, 1, 2, 3}))
    yield "two_solids", compound(box(2, 3, 4), box(2, 3, 4, (10, 0, 0)))
    yield "assembly", assembly()
    yield from harder_cases()


def record(shape):
    """volume, area (adaptive), solids, shells, faces, edges, vertices, volume, area (fixed).

    OCCT integrates twice because neither GProp quadrature converges everywhere:
    the fixed order one is off by up to 1e-2 on closed or rational faces, the
    adaptive one by 3e-4 on an extruded spline. Closed faces are split first.
    """
    divider = ShapeUpgrade_ShapeDivideClosed(shape)
    divider.SetNbSplitPoints(15)
    divider.Perform()
    split = divider.Result()
    solids = sum(1 for _ in explore(shape, TopAbs_SOLID))
    values = []
    for tolerance in ((1e-10,), ()):
        volume = GProp_GProps()
        BRepGProp.VolumeProperties_s(split, volume, *tolerance)
        area = GProp_GProps()
        BRepGProp.SurfaceProperties_s(split, area, *tolerance)
        values.append((volume.Mass() if solids else 0.0, area.Mass()))
    return (*values[0], solids,
            sum(1 for _ in explore(shape, TopAbs_SHELL)),
            sum(1 for _ in explore(shape, TopAbs_FACE)),
            unique(shape, TopAbs_EDGE), unique(shape, TopAbs_VERTEX), *values[1])


def write(shape, path, schema, unit="MM", assembly_mode=0):
    writer = STEPControl_Writer()
    assert Interface_Static.SetCVal_s("write.step.schema", SCHEMAS[schema])
    assert Interface_Static.SetCVal_s("write.step.unit", unit)
    Interface_Static.SetIVal_s("write.step.assembly", assembly_mode)
    writer.Model(True)
    assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone, path
    assert writer.Write(str(path)) == IFSelect_RetDone, path


def read(path):
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, path
    reader.TransferRoots()
    return reader.OneShape()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--only", help="comma separated case names")
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    only = set(args.only.split(",")) if args.only else None
    STEPControl_Writer()
    rows = []
    jobs = []
    for name, shape in cases():
        if only and name not in only:
            continue
        for schema in SCHEMAS:
            mode = 1 if name == "assembly" else 0
            jobs.append((name, shape, schema, "MM", mode))
    for unit in ("INCH", "M"):
        name = f"filleted_box_{unit.lower()}"
        if not only or name in only:
            jobs.append((name, filleted_box(), "ap214", unit, 0))
    for name, shape, schema, unit, mode in jobs:
        path = args.out / f"{name}.{schema}.stp"
        write(shape, path, schema, unit, mode)
        values = record(read(path))
        if name == "periodic_prism":
            exact = periodic_prism_area()
            values = (values[0], exact, *values[2:8], exact)
        rows.append("\t".join([path.name, name, schema] + [repr(v) for v in values]))
    (args.out / "manifest.tsv").write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"wrote {len(rows)} files to {args.out}")


if __name__ == "__main__":
    main()
