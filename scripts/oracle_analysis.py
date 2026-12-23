"""Oracle for `occt_rs::analysis` against Open CASCADE (OCP 7.9).

Writes BREP operands and the answers of BRepExtrema_DistShapeShape,
BRepClass3d_SolidClassifier and BRepCheck_Analyzer. The Rust tests in
`crates/occt-rs/tests/r13_oracle.rs` read them back; no Python is needed there.

  python scripts/oracle_analysis.py crates/occt-rs/tests/r13_data
"""
import math
import random
import sys
from pathlib import Path

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakePolygon, BRepBuilderAPI_MakeSolid,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_Sewing)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepClass3d import BRepClass3d_SolidClassifier
from OCP.BRepExtrema import BRepExtrema_DistShapeShape
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepLib import BRepLib
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.BRepTools import BRepTools
from OCP.Bnd import Bnd_Box
from OCP.Geom import Geom_BSplineCurve, Geom_BSplineSurface, Geom_CylindricalSurface, Geom_SphericalSurface
from OCP.Geom2d import Geom2d_Line
from OCP.TColStd import (TColStd_Array1OfInteger, TColStd_Array1OfReal,
                         TColStd_Array2OfReal)
from OCP.TColgp import TColgp_Array1OfPnt, TColgp_Array2OfPnt
from OCP.TopAbs import (TopAbs_EDGE, TopAbs_FACE, TopAbs_IN, TopAbs_ON, TopAbs_OUT,
                        TopAbs_SHELL, TopAbs_SOLID, TopAbs_VERTEX, TopAbs_WIRE)
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shell
from OCP.gp import gp_Ax1, gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Pnt, gp_Pnt2d, gp_Dir2d, gp_Vec


def pnt(p):
    return gp_Pnt(*p)


def ax2(origin, z=(0, 0, 1), x=None):
    if x is None:
        return gp_Ax2(pnt(origin), gp_Dir(*z))
    return gp_Ax2(pnt(origin), gp_Dir(*z), gp_Dir(*x))


def shapes(shape, kind):
    it = TopExp_Explorer(shape, kind)
    out = []
    while it.More():
        out.append(it.Current())
        it.Next()
    return out


def box(origin, dx, dy, dz):
    return BRepPrimAPI_MakeBox(pnt(origin), dx, dy, dz).Shape()


def cylinder(origin, z, r, h, angle=None):
    if angle is None:
        return BRepPrimAPI_MakeCylinder(ax2(origin, z), r, h).Shape()
    return BRepPrimAPI_MakeCylinder(ax2(origin, z), r, h, angle).Shape()


def cone(origin, z, r1, r2, h):
    return BRepPrimAPI_MakeCone(ax2(origin, z), r1, r2, h).Shape()


def sphere(centre, r):
    return BRepPrimAPI_MakeSphere(pnt(centre), r).Shape()


def torus(origin, z, major, minor):
    return BRepPrimAPI_MakeTorus(ax2(origin, z), major, minor).Shape()


def knots(count, degree):
    inner = count - degree - 1
    values = TColStd_Array1OfReal(1, inner + 2)
    mults = TColStd_Array1OfInteger(1, inner + 2)
    for i in range(inner + 2):
        values.SetValue(i + 1, i / (inner + 1))
        mults.SetValue(i + 1, degree + 1 if i in (0, inner + 1) else 1)
    return values, mults


def nurbs_surface(grid, degree_u=3, degree_v=3, weights=None):
    nu, nv = len(grid), len(grid[0])
    poles = TColgp_Array2OfPnt(1, nu, 1, nv)
    w = TColStd_Array2OfReal(1, nu, 1, nv)
    for i in range(nu):
        for j in range(nv):
            poles.SetValue(i + 1, j + 1, pnt(grid[i][j]))
            w.SetValue(i + 1, j + 1, weights[i][j] if weights else 1.0)
    ku, mu = knots(nu, degree_u)
    kv, mv = knots(nv, degree_v)
    return Geom_BSplineSurface(poles, w, ku, kv, mu, mv, degree_u, degree_v)


def wave(origin, size, height, n=6, phase=0.0, rational=False):
    grid = [[(origin[0] + size * i / (n - 1), origin[1] + size * j / (n - 1),
              origin[2] + height * math.sin(1.3 * i + phase) * math.cos(1.7 * j))
             for j in range(n)] for i in range(n)]
    weights = [[1.0 + 0.6 * ((i * 3 + j) % 4 == 1) for j in range(n)]
               for i in range(n)] if rational else None
    return nurbs_surface(grid, 3, 3, weights)


def face_of(surface):
    return BRepBuilderAPI_MakeFace(surface, 1e-7).Face()


def uv_polygon_face(surface, points, holes=()):
    def wire(loop):
        make = BRepBuilderAPI_MakeWire()
        for i, a in enumerate(loop):
            b = loop[(i + 1) % len(loop)]
            d = (b[0] - a[0], b[1] - a[1])
            length = math.hypot(*d)
            line = Geom2d_Line(gp_Pnt2d(*a), gp_Dir2d(*d))
            make.Add(BRepBuilderAPI_MakeEdge(line, surface, 0.0, length).Edge())
        return make.Wire()
    make = BRepBuilderAPI_MakeFace(surface, wire(points), True)
    for hole in holes:
        make.Add(wire(list(reversed(hole))))
    face = make.Face()
    BRepLib.BuildCurves3d_s(face)
    return face


def polygon(points):
    make = BRepBuilderAPI_MakePolygon()
    for p in points:
        make.Add(pnt(p))
    make.Close()
    return make.Wire()


def planar(points, holes=()):
    make = BRepBuilderAPI_MakeFace(polygon(points), True)
    for hole in holes:
        make.Add(polygon(hole))
    return make.Face()


def prism(face, vector):
    return BRepPrimAPI_MakePrism(face, gp_Vec(*vector)).Shape()


def disc_with_hole():
    outer = BRepBuilderAPI_MakeEdge(gp_Circ(ax2((0, 0, 0)), 5.0)).Edge()
    inner = BRepBuilderAPI_MakeEdge(gp_Circ(ax2((0.5, 0, 0)), 2.0)).Edge()
    make = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(outer).Wire(), True)
    make.Add(TopoDS.Wire_s(BRepBuilderAPI_MakeWire(inner).Wire().Reversed()))
    return make.Face()


def fillet_box(origin, dx, dy, dz, radius):
    solid = box(origin, dx, dy, dz)
    make = BRepFilletAPI_MakeFillet(solid)
    for edge in shapes(solid, TopAbs_EDGE):
        make.Add(radius, TopoDS.Edge_s(edge))
    return make.Shape()


def spline_prism():
    points = [(0, 0, 0), (3, -1, 0), (5, 2, 0), (2, 3, 0), (-1, 2, 0)]
    poles = TColgp_Array1OfPnt(1, len(points) + 1)
    for i, p in enumerate(points + [points[0]]):
        poles.SetValue(i + 1, pnt(p))
    values, mults = knots(len(points) + 1, 3)
    curve = Geom_BSplineCurve(poles, values, mults, 3)
    edge = BRepBuilderAPI_MakeEdge(curve).Edge()
    face = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire(), True).Face()
    return prism(face, (0, 0, 2))


def spline_revolution():
    points = [(2, 0, 0), (4, 0, 0.5), (3, 0, 2), (4.5, 0, 3), (2, 0, 3.5)]
    poles = TColgp_Array1OfPnt(1, len(points))
    for i, p in enumerate(points):
        poles.SetValue(i + 1, pnt(p))
    values, mults = knots(len(points), 3)
    curve = Geom_BSplineCurve(poles, values, mults, 3)
    make = BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(curve).Edge())
    for a, b in [(points[-1], (1, 0, 3.5)), ((1, 0, 3.5), (1, 0, 0)), ((1, 0, 0), points[0])]:
        make.Add(BRepBuilderAPI_MakeEdge(pnt(a), pnt(b)).Edge())
    face = BRepBuilderAPI_MakeFace(make.Wire(), True).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))).Shape()


def cylinder_patch():
    surface = Geom_CylindricalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 3.0)
    return uv_polygon_face(surface, [(-0.6, 0), (0.9, 0), (0.9, 4), (-0.6, 4)],
                           holes=[[(-0.1, 1.5), (0.4, 1.5), (0.4, 2.5), (-0.1, 2.5)]])


def sphere_cap():
    surface = Geom_SphericalSurface(gp_Ax3(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 4.0)
    return uv_polygon_face(surface, [(0.2, 0.1), (1.4, 0.2), (1.2, 1.1), (0.3, 0.9)])


def nurbs_trimmed():
    surface = wave((0, 0, 0), 10.0, 1.5, rational=True)
    return uv_polygon_face(surface, [(0.15, 0.2), (0.7, 0.15), (0.8, 0.6), (0.4, 0.85), (0.1, 0.6)],
                           holes=[[(0.35, 0.35), (0.55, 0.4), (0.45, 0.55)]])


def drilled():
    return BRepAlgoAPI_Cut(box((0, 0, 0), 10, 8, 4), cylinder((4, 4, -1), (0, 0, 1), 2.0, 6)).Shape()


def bored_ball():
    return BRepAlgoAPI_Cut(sphere((0, 0, 0), 4), cylinder((0, 0, -5), (0, 0, 1), 1.5, 10)).Shape()


def distance_cases():
    yield "box_box_corner", box((0, 0, 0), 2, 3, 4), box((5, 7, 9), 1, 1, 1)
    yield "box_sphere_face", box((0, 0, 0), 4, 4, 4), sphere((7, 1.5, 2.2), 1.25)
    yield "box_sphere_edge", box((0, 0, 0), 4, 4, 4), sphere((6, 6.5, 2.2), 1.25)
    yield "torus_box", torus((0, 0, 0), (0.2, 0.3, 1), 5, 1), box((6, 4, 2), 2, 2, 2)
    yield "torus_links", torus((0, 0, 0), (0, 0, 1), 5, 0.7), torus((5.3, 0.2, 0.1), (0, 1, 0.1), 4, 0.6)
    yield "tilted_cone_box", cone((0, 0, 0), (0.4, -0.2, 0.9), 3, 1, 5), box((4, 1, 1), 2, 2, 2)
    yield "tilted_cone_torus", cone((0, 0, 0), (0.5, 0.5, 0.7), 2, 0, 4), torus((7, 6, 3), (0.3, 1, 0.2), 3, 0.8)
    yield "cylinders_skew", cylinder((0, 0, 0), (1, 0, 0.1), 1.0, 8), cylinder((3, 5, 4), (0.2, -0.3, 1), 1.5, 6)
    yield "sphere_cone", sphere((6, -2, 3), 2), cone((0, 0, 0), (0.3, 0.1, 1), 4, 2, 6)
    yield "nurbs_sphere", face_of(wave((0, 0, 0), 10, 1.5)), sphere((4.2, 5.7, 4.5), 1.0)
    yield "nurbs_nurbs", face_of(wave((0, 0, 0), 10, 1.2)), face_of(wave((1, 2, 5), 8, 1.4, phase=1.1, rational=True))
    yield "nurbs_box", face_of(wave((0, 0, 0), 10, 1.5, rational=True)), box((3.3, 4.1, 2.6), 2, 1, 1)
    yield "nurbs_torus", face_of(wave((0, 0, 0), 10, 1.0)), torus((5, 5, 4), (0.1, 0.2, 1), 3, 0.5)
    yield "disc_hole_ball", disc_with_hole(), sphere((0.9, 0.3, 1.5), 0.4)
    yield "cyl_patch_outside_trim", cylinder_patch(), sphere((-5, -1, 2), 0.5)
    yield "cyl_patch_hole", cylinder_patch(), sphere((4.2, 0.55, 2.0), 0.3)
    yield "sphere_cap_outside", sphere_cap(), box((-7, -2, -1), 2, 2, 2)
    yield "nurbs_trim_outside", nurbs_trimmed(), sphere((9.3, 9.1, 2.5), 0.8)
    yield "nurbs_trim_hole", nurbs_trimmed(), sphere((4.6, 4.3, 3.0), 0.3)
    yield "fillet_fillet", fillet_box((0, 0, 0), 4, 4, 4, 1.0), fillet_box((5, 5.5, 1), 3, 3, 3, 0.5)
    yield "drilled_pin", drilled(), cylinder((4.3, 4.1, -2), (0, 0, 1), 0.8, 8)
    yield "drilled_pin_tilted", drilled(), cylinder((4, 4, -2), (0.08, 0.05, 1), 0.7, 9)
    yield "bored_ball_rod", bored_ball(), cylinder((0.2, 0.1, -6), (0.02, 0.01, 1), 1.0, 12)
    yield "spline_prism_box", spline_prism(), box((6, 3, 1), 1, 1, 1)
    yield "spline_revolution_ball", spline_revolution(), sphere((6, 3, 2), 0.75)
    yield "ball_in_box", box((0, 0, 0), 10, 10, 10), sphere((5, 5, 5), 2)
    yield "cylinder_on_box", box((0, 0, 0), 6, 6, 2), cylinder((3, 3, 2), (0, 0, 1), 1, 3)
    yield "overlap", box((0, 0, 0), 6, 6, 2), sphere((5, 5, 2), 1.5)


WRITTEN = {}


def write(shape, path):
    """Writes BREP once per distinct content and returns the file name."""
    BRepTools.Write_s(shape, str(path))
    name = WRITTEN.setdefault(path.read_bytes(), path.name)
    if name != path.name:
        path.unlink()
    return name


def state_name(state):
    return {TopAbs_IN: "IN", TopAbs_OUT: "OUT", TopAbs_ON: "ON"}.get(state, "UNKNOWN")


def point_shapes():
    cavity = BRepAlgoAPI_Cut(box((0, 0, 0), 8, 8, 8), sphere((4, 4, 4), 2.5)).Shape()
    yield "torus", torus((1, -1, 0.5), (0.3, -0.2, 1), 4, 1.5)
    yield "cone", cone((0, 0, 0), (0.4, -0.2, 0.9), 3, 1, 5)
    yield "drilled", drilled()
    yield "cavity", cavity
    yield "fillet", fillet_box((0, 0, 0), 4, 5, 3, 1.0)
    yield "bored", bored_ball()
    yield "splineprism", spline_prism()
    yield "splinerevol", spline_revolution()
    yield "nurbsprism", prism(nurbs_trimmed(), (0, 0, 3))


def points_of(shape, rng, count):
    bbox = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, bbox, False, False)
    lo, hi = bbox.CornerMin().Coord(), bbox.CornerMax().Coord()
    out = [tuple(rng.uniform(lo[k] - 0.5, hi[k] + 0.5) for k in range(3))
           for _ in range(count - 8)]
    faces = shapes(shape, TopAbs_FACE)
    while len(out) < count:
        face = TopoDS.Face_s(rng.choice(faces))
        surface = BRep_Tool.Surface_s(face)
        u0, u1, v0, v1 = BRepTools.UVBounds_s(face)
        p = surface.Value(rng.uniform(u0, u1), rng.uniform(v0, v1))
        out.append((p.X(), p.Y(), p.Z()))
    return out


def shell_of(faces):
    builder = BRep_Builder()
    shell = TopoDS_Shell()
    builder.MakeShell(shell)
    for face in faces:
        builder.Add(shell, face)
    shell.Closed(True)
    return shell


def solid_of(*shells):
    builder = BRepBuilderAPI_MakeSolid()
    for shell in shells:
        builder.Add(TopoDS.Shell_s(shell))
    return builder.Solid()


def faces_of(shape):
    return [TopoDS.Face_s(f) for f in shapes(shape, TopAbs_FACE)]


def shell_from(shape):
    return TopoDS.Shell_s(shapes(shape, TopAbs_SHELL)[0])


def invalid_shapes():
    bow = [(0, 0, 0), (2, 2, 0), (2, 0, 0), (0, 2, 0)]
    yield "bowtie_prism", prism(planar(bow), (0, 0, 1))
    yield "reversed_solid", box((0, 0, 0), 2, 2, 2).Reversed()
    faces = faces_of(box((0, 0, 0), 2, 2, 2))
    flipped = [TopoDS.Face_s(faces[0].Reversed())] + faces[1:]
    yield "flipped_face", solid_of(shell_of(flipped))
    yield "open_box", solid_of(shell_of(faces[1:]))
    both = faces_of(box((0, 0, 0), 2, 2, 2)) + faces_of(box((1, 1, 1), 2, 2, 2))
    yield "interpenetrating", solid_of(shell_of(both))
    outer = shell_from(box((0, 0, 0), 4, 4, 4))
    away = shell_from(box((10, 10, 10), 1, 1, 1))
    yield "cavity_outside", solid_of(outer, TopoDS.Shell_s(away.Reversed()))
    across = shell_from(box((3, 1, 1), 2, 1, 1))
    yield "cavity_crosses", solid_of(outer, TopoDS.Shell_s(across.Reversed()))
    inside = shell_from(box((1, 1, 1), 1, 1, 1))
    yield "cavity_not_reversed", solid_of(outer, inside)
    square = [(0, 0, 0), (4, 0, 0), (4, 4, 0), (0, 4, 0)]
    crossing = [(3, 1, 0), (3, 2, 0), (5, 2, 0), (5, 1, 0)]
    yield "hole_crosses_outer", prism(planar(square, [crossing]), (0, 0, 1))
    outside = [(6, 1, 0), (6, 2, 0), (7, 2, 0), (7, 1, 0)]
    yield "hole_outside_outer", prism(planar(square, [outside]), (0, 0, 1))
    moved = box((0, 0, 0), 2, 2, 2)
    vertex = TopoDS.Vertex_s(shapes(moved, TopAbs_VERTEX)[0])
    BRep_Builder().UpdateVertex(vertex, gp_Pnt(0.3, -0.2, 0.1), 1e-7)
    yield "vertex_moved", moved
    star = [(0, 3, 0), (2, -2, 0), (-3, 1, 0), (3, 1, 0), (-2, -2, 0)]
    yield "star_prism", prism(planar(star), (0, 0, 1))


def valid_shapes():
    yield "v_box", box((0, 0, 0), 2, 3, 4)
    yield "v_sphere", sphere((1, 2, 3), 2)
    yield "v_torus", torus((0, 0, 0), (0.1, 0.2, 1), 4, 1)
    yield "v_cone", cone((0, 0, 0), (0, 0, 1), 3, 0, 4)
    yield "v_drilled", drilled()
    yield "v_bored", bored_ball()
    yield "v_fillet", fillet_box((0, 0, 0), 4, 5, 3, 1.0)
    yield "v_spline_prism", spline_prism()
    yield "v_spline_revolution", spline_revolution()
    yield "v_nurbs_prism", prism(nurbs_trimmed(), (0, 0, 3))
    yield "v_cavity", BRepAlgoAPI_Cut(box((0, 0, 0), 8, 8, 8), sphere((4, 4, 4), 2.5)).Shape()
    yield "v_fused", BRepAlgoAPI_Fuse(box((0, 0, 0), 4, 4, 4), cylinder((4, 2, 2), (1, 0.3, 0.2), 1, 3)).Shape()


def main():
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    rows = []
    for name, a, b in distance_cases():
        first = write(a, out / f"d_{name}_a.brep")
        second = write(b, out / f"d_{name}_b.brep")
        job = BRepExtrema_DistShapeShape(a, b)
        assert job.IsDone(), name
        rows.append(f"{name} {first} {second} {job.Value():.15g} {int(job.InnerSolution())}")
    (out / "distance.txt").write_text("\n".join(rows) + "\n", newline="\n")
    rng = random.Random(13)
    rows = []
    for name, shape in point_shapes():
        file = write(shape, out / f"p_{name}.brep")
        solid = shapes(shape, TopAbs_SOLID)[0]
        for p in points_of(solid, rng, 60):
            state = BRepClass3d_SolidClassifier(solid, pnt(p), 1e-7).State()
            rows.append(f"{file} {p[0]!r} {p[1]!r} {p[2]!r} {state_name(state)}")
    (out / "points.txt").write_text("\n".join(rows) + "\n", newline="\n")
    rows = []
    for name, shape in list(invalid_shapes()) + list(valid_shapes()):
        file = write(shape, out / f"c_{name}.brep")
        rows.append(f"{name} {file} {int(BRepCheck_Analyzer(shape).IsValid())}")
    (out / "check.txt").write_text("\n".join(rows) + "\n", newline="\n")
    size = sum(f.stat().st_size for f in out.iterdir())
    print(f"wrote {len(list(out.iterdir()))} files, {size} bytes to {out}")


if __name__ == "__main__":
    main()
