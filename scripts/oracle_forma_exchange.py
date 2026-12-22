"""Oracle for the `occt-exchange` CLI against Open CASCADE (OCP 7.9).

Writes operand pairs with OCCT (STEP, IGES and BREP), runs section/cut/add/intersect
through both kernels, reads our result files back with OCCT and compares
validity, solid count, volume, area and section length.

  python scripts/oracle_forma_exchange.py                 # full comparison
  python scripts/oracle_forma_exchange.py --gen DIR       # only write the inputs
"""
import argparse
import json
import math
import subprocess
import sys
from pathlib import Path

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Builder
from OCP.BRepAdaptor import BRepAdaptor_Surface
from OCP.GeomAbs import GeomAbs_SurfaceType
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepTools import BRepTools
from OCP.BRepAlgoAPI import (BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse,
                             BRepAlgoAPI_Section)
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert,
                                BRepBuilderAPI_Transform)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.Geom import Geom_BSplineCurve
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader, IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.STEPCAFControl import STEPCAFControl_Writer
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDataStd import TDataStd_Name
from OCP.TDocStd import TDocStd_Document
from OCP.TopLoc import TopLoc_Location
from OCP.XCAFDoc import XCAFDoc_DocumentTool
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shape
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

ROOT = Path(__file__).resolve().parents[1]


def children(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def box(x, y, z, dx, dy, dz):
    return BRepPrimAPI_MakeBox(gp_Pnt(x, y, z), dx, dy, dz).Shape()


def axis(origin, direction=(0, 0, 1)):
    return gp_Ax2(gp_Pnt(*origin), gp_Dir(*direction))


def cylinder(origin, r, h, direction=(0, 0, 1)):
    return BRepPrimAPI_MakeCylinder(axis(origin, direction), r, h).Shape()


def cone(origin, r1, r2, h):
    return BRepPrimAPI_MakeCone(axis(origin), r1, r2, h).Shape()


def sphere(center, r):
    return BRepPrimAPI_MakeSphere(gp_Pnt(*center), r).Shape()


def torus(center, major, minor):
    return BRepPrimAPI_MakeTorus(axis(center), major, minor).Shape()


def compound(*shapes):
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for shape in shapes:
        builder.Add(out, shape)
    return out


def turned(shape, degrees, direction=(0, 0, 1), origin=(0, 0, 0)):
    tr = gp_Trsf()
    tr.SetRotation(gp_Ax1(gp_Pnt(*origin), gp_Dir(*direction)), math.radians(degrees))
    return BRepBuilderAPI_Transform(shape, tr, True).Shape()


def nurbs(shape):
    return BRepBuilderAPI_NurbsConvert(shape, True).Shape()


def filleted(shape, radius):
    op = BRepFilletAPI_MakeFillet(shape)
    for edge in children(shape, TopAbs_EDGE):
        op.Add(radius, TopoDS.Edge_s(edge))
    return op.Shape()


def spline_prism(height=12.0):
    """A prism over a closed profile made of a cubic B-spline and a line."""
    points = [(0, 0), (4, -3), (10, -2), (14, 3), (20, 0)]
    poles = TColgp_Array1OfPnt(1, len(points))
    for i, (x, y) in enumerate(points, 1):
        poles.SetValue(i, gp_Pnt(x, y, 0))
    knots, mults = TColStd_Array1OfReal(1, 3), TColStd_Array1OfInteger(1, 3)
    for i, (k, m) in enumerate(((0, 4), (1, 1), (2, 4)), 1):
        knots.SetValue(i, k)
        mults.SetValue(i, m)
    curve = Geom_BSplineCurve(poles, knots, mults, 3)
    spline = BRepBuilderAPI_MakeEdge(curve).Edge()
    wire = BRepBuilderAPI_MakeWire(spline)
    for a, b in (((20, 0), (20, 10)), ((20, 10), (0, 10)), ((0, 10), (0, 0))):
        wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(*a, 0), gp_Pnt(*b, 0)).Edge())
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    return BRepPrimAPI_MakePrism(face, gp_Vec(0, 0, height)).Shape()


def cases():
    """(name, format, operand a, operand b, modes)."""
    every = ("section", "cut", "add", "intersect")
    base = lambda: box(0, 0, 0, 20, 16, 10)
    return [
        ("box_box", "step", base(), box(8, 6, 4, 20, 16, 10), every),
        ("box_drill", "step", base(), cylinder((10, 8, -2), 3, 14), every),
        ("box_boss", "step", base(), cylinder((10, 8, 6), 4, 9), every),
        ("cyl_cyl", "step", cylinder((0, 0, -10), 5, 20), cylinder((-10, 0, 0), 3, 20, (1, 0, 0)),
         every),
        ("cyl_parallel", "step", cylinder((0, 0, 0), 5, 10), cylinder((6, 0, 2), 3, 12), every),
        ("box_sphere", "step", base(), sphere((20, 16, 10), 6), every),
        ("box_cone", "step", base(), cone((10, 8, 4), 6, 2, 12), every),
        ("box_torus", "step", box(-15, -15, -1, 30, 30, 6), torus((0, 0, 3), 8, 3), every),
        ("turned_boxes", "step", base(), turned(box(5, 3, 2, 12, 9, 14), 27, (1, 1, 1), (10, 8, 5)),
         every),
        ("multi_one", "step", compound(box(0, 0, 0, 10, 10, 6), box(20, 0, 0, 10, 10, 6)),
         cylinder((-5, 5, 3), 2, 40, (1, 0, 0)), every),
        ("multi_multi", "step", compound(box(0, 0, 0, 10, 10, 6), box(20, 0, 0, 10, 10, 6)),
         compound(cylinder((5, 5, -2), 3, 10), cylinder((25, 5, 3), 2, 8)), every),
        ("fillet_drill", "step", filleted(base(), 2), cylinder((10, 8, -2), 3, 14), every),
        ("nurbs_box", "step", nurbs(base()), box(8, 6, 4, 20, 16, 10), every),
        ("nurbs_cyl", "step", nurbs(cylinder((0, 0, 0), 5, 12)), box(-8, -8, 3, 16, 16, 4), every),
        ("spline_prism", "step", spline_prism(), cylinder((8, 3, -3), 2.5, 20), every),
        ("sphere_sphere", "step", sphere((0, 0, 0), 6), sphere((5, 2, 1), 4), every),
        ("iges_drill", "iges", base(), cylinder((10, 8, -2), 3, 14), every),
        ("iges_multi", "iges", compound(box(0, 0, 0, 10, 10, 6), box(20, 0, 0, 10, 10, 6)),
         box(5, 2, 2, 20, 4, 8), every),
        ("steinmetz", "step", cylinder((0, 0, -8), 4, 16), cylinder((-8, 0, 0), 4, 16, (1, 0, 0)),
         every),
        ("contained", "step", base(), box(4, 4, 3, 6, 6, 4), every),
        ("face_touch", "step", base(), box(20, 0, 0, 8, 16, 10), ("section", "add")),
        ("coplanar", "step", base(), box(8, 6, 0, 20, 16, 10), every),
        ("disjoint", "step", base(), box(40, 0, 0, 5, 5, 5), ("add", "cut")),
        ("loft_drill", "step", loft(), cylinder((0, 0, -3), 2, 20), every),
        ("loft_box", "step", loft(), box(-20, -1, 2, 40, 20, 3), every),
        ("torus_cyl", "step", torus((0, 0, 0), 8, 3), cylinder((8, 0, -6), 2, 12), every),
        ("revolved_box", "step", revolved(), box(-20, -20, 3, 40, 40, 4), every),
        ("iges_spheres", "iges", sphere((0, 0, 0), 6), sphere((5, 2, 1), 4), every),
        ("iges_nurbs", "iges", nurbs(cylinder((0, 0, 0), 5, 12)), box(-8, -8, 3, 16, 16, 4),
         every),
        ("brep_drill", "brep", base(), cylinder((10, 8, -2), 3, 14), every),
        ("brep_cyl_cyl", "brep", cylinder((0, 0, -10), 5, 20),
         cylinder((-10, 0, 0), 3, 20, (1, 0, 0)), every),
        ("brep_multi", "brep", compound(box(0, 0, 0, 10, 10, 6), box(20, 0, 0, 10, 10, 6)),
         compound(cylinder((5, 5, -2), 3, 10), cylinder((25, 5, 3), 2, 8)), every),
        ("brep_fillet", "brep", filleted(base(), 2), cylinder((10, 8, -2), 3, 14), every),
        ("brep_sphere", "brep", base(), sphere((20, 16, 10), 6), every),
        ("brep_nurbs", "brep", nurbs(cylinder((0, 0, 0), 5, 12)), box(-8, -8, 3, 16, 16, 4),
         every),
        ("brep_spline", "brep", spline_prism(), cylinder((8, 3, -3), 2.5, 20), every),
    ]


def loft():
    """A solid lofted through three circles of different radii (B-spline side)."""
    op = BRepOffsetAPI_ThruSections(True, False, 1e-7)
    for z, r in ((0, 5), (5, 7), (10, 4)):
        circle = gp_Circ(axis((0, 0, z)), r)
        op.AddWire(BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(circle).Edge()).Wire())
    op.Build()
    return op.Shape()


def revolved():
    """A B-spline profile revolved about the z axis."""
    points = [(6, 0), (9, 3), (5, 6), (7, 10)]
    poles = TColgp_Array1OfPnt(1, 4)
    for i, (x, z) in enumerate(points, 1):
        poles.SetValue(i, gp_Pnt(x, 0, z))
    knots, mults = TColStd_Array1OfReal(1, 2), TColStd_Array1OfInteger(1, 2)
    for i, k in enumerate((0, 1), 1):
        knots.SetValue(i, k)
        mults.SetValue(i, 4)
    wire = BRepBuilderAPI_MakeWire(
        BRepBuilderAPI_MakeEdge(Geom_BSplineCurve(poles, knots, mults, 3)).Edge())
    for a, b in (((7, 10), (0, 10)), ((0, 10), (0, 0)), ((0, 0), (6, 0))):
        wire.Add(BRepBuilderAPI_MakeEdge(gp_Pnt(a[0], 0, a[1]), gp_Pnt(b[0], 0, b[1])).Edge())
    face = BRepBuilderAPI_MakeFace(wire.Wire(), True).Face()
    return BRepPrimAPI_MakeRevol(face, gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))).Shape()


def write_assembly(path):
    """An XCAF assembly: one box placed twice and a cylinder, with names."""
    doc = TDocStd_Document(TCollection_ExtendedString("doc"))
    tool = XCAFDoc_DocumentTool.ShapeTool_s(doc.Main())
    root = tool.NewShape()
    part = tool.AddShape(box(0, 0, 0, 4, 3, 2), False)
    pin = tool.AddShape(cylinder((0, 0, 0), 1, 5), False)
    for label, name in ((part, "plate"), (pin, "pin")):
        TDataStd_Name.Set_s(label, TCollection_ExtendedString(name))
    for label, offset in ((part, (0, 0, 0)), (part, (10, 0, 0)), (pin, (0, 10, 0))):
        tr = gp_Trsf()
        tr.SetTranslation(gp_Vec(*offset))
        tool.AddComponent(root, label, TopLoc_Location(tr))
    tool.UpdateAssemblies()
    writer = STEPCAFControl_Writer()
    assert writer.Transfer(doc, STEPControl_AsIs)
    assert writer.Write(str(path)) == IFSelect_RetDone


SUFFIX = {"step": ".step", "iges": ".igs", "brep": ".brep"}


def write(shape, path, kind):
    if kind == "brep":
        assert BRepTools.Write_s(shape, str(path))
    elif kind == "step":
        writer = STEPControl_Writer()
        assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
        assert writer.Write(str(path)) == IFSelect_RetDone
    else:
        Interface_Static.SetIVal_s("write.iges.brep.mode", 1)
        writer = IGESControl_Writer("MM", 1)
        assert writer.AddShape(shape)
        assert writer.Write(str(path))


def write_faces(shape, path):
    """Loose faces as trimmed surfaces, the form Forma's export uses."""
    Interface_Static.SetIVal_s("write.iges.brep.mode", 0)
    writer = IGESControl_Writer("MM", 0)
    assert writer.AddShape(shape)
    assert writer.Write(str(path))


def read(path):
    if path.suffix == ".brep":
        shape = TopoDS_Shape()
        assert BRepTools.Read_s(shape, str(path), BRep_Builder()), f"OCCT cannot read {path}"
        return shape
    reader = STEPControl_Reader() if path.suffix == ".step" else IGESControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, f"OCCT cannot read {path}"
    reader.TransferRoots()
    return reader.OneShape()


def measure(shape, mode):
    extruded = any(BRepAdaptor_Surface(TopoDS.Face_s(f)).GetType() ==
                   GeomAbs_SurfaceType.GeomAbs_SurfaceOfExtrusion
                   for f in children(shape, TopAbs_FACE))
    if mode != "section" and extruded:
        # OCCT's quadrature on surfaces of extrusion is only good to about
        # 1e-4; the same surface as a NURBS integrates to full precision.
        shape = BRepBuilderAPI_NurbsConvert(shape, True).Shape()
    count = lambda kind: sum(1 for _ in children(shape, kind))
    out = {"valid": not shape.IsNull() and BRepCheck_Analyzer(shape).IsValid()}
    if mode == "section":
        length = 0.0
        for edge in children(shape, TopAbs_EDGE):
            props = GProp_GProps()
            BRepGProp.LinearProperties_s(edge, props)
            length += props.Mass()
        out["length"] = length
    else:
        volume, area = 0.0, 0.0
        for solid in children(shape, TopAbs_SOLID):
            props = GProp_GProps()
            BRepGProp.VolumePropertiesGK_s(solid, props, 1e-10, True)
            volume += abs(props.Mass())
        props = GProp_GProps()
        BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
        area = props.Mass()
        out.update(solids=count(TopAbs_SOLID), volume=volume, area=area)
    return out


def occt_result(a, b, mode):
    if mode == "section":
        op = BRepAlgoAPI_Section(a, b, False)
        op.Approximation(True)
        op.Build()
    else:
        kind = {"cut": BRepAlgoAPI_Cut, "add": BRepAlgoAPI_Fuse, "intersect": BRepAlgoAPI_Common}
        op = kind[mode](a, b)
    assert op.IsDone()
    return op.Shape()


def relative(ours, theirs):
    return abs(ours - theirs) / max(abs(theirs), 1.0)


def run_cli(exe, *args):
    run = subprocess.run([exe, *map(str, args)], capture_output=True, text=True,
                         encoding="utf-8", timeout=120)
    try:
        return run.returncode, json.loads(run.stdout)
    except ValueError:
        return run.returncode, {"error": {"message": run.stderr.strip()[:200]}}


def bounds(shape):
    box_ = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box_, False, False)
    return [*box_.CornerMin().Coord(), *box_.CornerMax().Coord()]


def check_info_and_convert(exe, path, work, rows):
    """`info` and `convert` on one input file."""
    shape = read(path)
    expected = measure(shape, "info")
    faces = sum(1 for _ in children(shape, TopAbs_FACE))
    code, got = run_cli(exe, "info", path)
    if code:
        rows.append((path.name, "info", "MISMATCH " + got["error"]["message"][:120], "", 1.0))
        return 1
    size = max(1.0, max(map(abs, bounds(shape))))
    ours_box = got["bbox"]["min"] + got["bbox"]["max"]
    box_error = max(abs(a - b) for a, b in zip(ours_box, bounds(shape))) / size
    error = max(relative(got["volume"], expected["volume"]),
                relative(got["area"], expected["area"]))
    ok = (got["valid"] and got["solids"] == expected["solids"] and got["faces"] == faces
          and error <= 1e-5 and box_error <= 1e-5)
    rows.append((path.name, "info", f"{'' if ok else 'MISMATCH '}n={got['solids']} "
                 f"f={got['faces']} V={got['volume']:.8g} box={box_error:.1e}",
                 f"n={expected['solids']} f={faces} V={expected['volume']:.8g}", error))
    failures = 0 if ok else 1
    for target, suffix, extra in (("ap242", ".step", ("--protocol", "ap242")),
                                  ("ap203", ".step", ("--protocol", "ap203")),
                                  ("iges", ".igs", ()), ("brep", ".brep", ())):
        out = work / f"{path.stem}_{path.suffix[1:]}_{target}{suffix}"
        out.unlink(missing_ok=True)
        code, got = run_cli(exe, "convert", path, out, *extra)
        label = "to " + target
        if code:
            refused = got["error"].get("kind") == "unsupported"
            rows.append((path.name, label, ("ERROR " if refused else "MISMATCH ")
                         + got["error"]["message"][:120], "", 1.0))
            failures += 0 if refused else 1
            continue
        back = measure(read(out), "info")
        # A sphere goes to IGES as trimmed surfaces: faces, no solid.
        surfaces = suffix == ".igs" and back["solids"] == 0
        error = relative(back["area"], expected["area"])
        if not surfaces:
            error = max(error, relative(back["volume"], expected["volume"]))
        ok = back["valid"] and error <= 1e-5 and (surfaces or
                                                  back["solids"] == expected["solids"])
        failures += 0 if ok else 1
        rows.append((path.name, label, f"{'' if ok else 'MISMATCH '}n={back['solids']} "
                     f"V={back['volume']:.8g}", f"V={expected['volume']:.8g}", error))
    return failures


def check_sew(exe, work, rows):
    """Six loose faces of a box and of a capped cylinder, sewn into solids."""
    failures = 0
    solids = (("sew_box", box(0, 0, 0, 7, 5, 3)), ("sew_cyl", cylinder((1, 2, 3), 4, 6)))
    for (name, shape), kind in [(s, k) for s in solids for k in ("iges", "brep")]:
        name = f"{name}_{kind}"
        inputs = []
        for i, face in enumerate(children(shape, TopAbs_FACE)):
            path = work / f"{name}_{i}{SUFFIX[kind]}"
            if kind == "iges":
                write_faces(face, path)
            else:
                write(face, path, kind)
            inputs.append(path)
        out = work / f"{name}.step"
        out.unlink(missing_ok=True)
        code, got = run_cli(exe, "sew", out, *inputs, "--tolerance", "1e-6")
        expected = measure(shape, "info")
        if code:
            rows.append((name, "sew", "MISMATCH " + got["error"]["message"][:120], "", 1.0))
            failures += 1
            continue
        back = measure(read(out), "info")
        error = relative(back["volume"], expected["volume"])
        ok = back["valid"] and back["solids"] == 1 and error <= 1e-5
        failures += 0 if ok else 1
        rows.append((name, "sew", f"{'' if ok else 'MISMATCH '}V={back['volume']:.8g}",
                     f"V={expected['volume']:.8g}", error))
    return failures


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gen")
    parser.add_argument("--exe", default=str(ROOT / "target/release/occt-exchange.exe"))
    parser.add_argument("--work", default=str(ROOT / "target/forma-oracle"))
    parser.add_argument("--only")
    args = parser.parse_args()
    work = Path(args.gen or args.work)
    work.mkdir(parents=True, exist_ok=True)
    rows, failures, unsupported = [], 0, 0
    for name, kind, shape_a, shape_b, modes in cases():
        if args.only and name not in args.only.split(","):
            continue
        suffix = SUFFIX[kind]
        pa, pb = work / f"{name}_a{suffix}", work / f"{name}_b{suffix}"
        write(shape_a, pa, kind)
        write(shape_b, pb, kind)
        if args.gen:
            continue
        a, b = read(pa), read(pb)
        for path in (pa, pb):
            failures += check_info_and_convert(args.exe, path, work, rows)
        for mode in modes:
            out = work / f"{name}_{mode}.step"
            out.unlink(missing_ok=True)
            run = subprocess.run([args.exe, mode, str(pa), str(pb), str(out)],
                                 capture_output=True, text=True, encoding="utf-8", timeout=120)
            expected = measure(occt_result(a, b, mode), mode)
            if run.returncode != 0:
                try:
                    message = json.loads(run.stdout)["error"]["message"]
                except (ValueError, KeyError):
                    message = run.stderr.strip()[:200]
                empty = expected.get("solids") == 0 or expected.get("length") == 0.0
                if empty and "empty" in message:
                    rows.append((name, mode, "empty", "empty", 0.0))
                    continue
                unsupported += 1
                rows.append((name, mode, "ERROR " + message[:150], "", float("nan")))
                continue
            got = measure(read(out), mode)
            if mode == "section":
                error = relative(got["length"], expected["length"])
                ok = error <= 1e-5
                rows.append((name, mode, f"L={got['length']:.8g}",
                             f"L={expected['length']:.8g}", error))
            else:
                error = max(relative(got["volume"], expected["volume"]),
                            relative(got["area"], expected["area"]))
                ok = got["valid"] and got["solids"] == expected["solids"] and error <= 1e-5
                text = lambda r: (f"n={r['solids']} V={r['volume']:.8g} A={r['area']:.8g}"
                                  f"{'' if r['valid'] else ' INVALID'}")
                rows.append((name, mode, text(got), text(expected), error))
            if not ok:
                failures += 1
                rows[-1] = rows[-1][:2] + ("MISMATCH " + rows[-1][2],) + rows[-1][3:]
    if not args.gen and not args.only:
        failures += check_sew(args.exe, work, rows)
        assembly = work / "assembly.step"
        write_assembly(assembly)
        failures += check_info_and_convert(args.exe, assembly, work, rows)
    unsupported = sum(row[2].startswith("ERROR") for row in rows)
    for row in rows:
        print(f"{row[0]:14} {row[1]:9} ours {row[2]:48} occt {row[3]:48} {row[4]:.2e}")
    print(f"{len(rows)} operations, {failures} mismatches, {unsupported} unsupported")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
