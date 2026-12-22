#!/usr/bin/env python3
"""Cross-check occt-rs BREP import/export against Open CASCADE (OCP).

Usage: <python with OCP> scripts/verify_brep_oracle.py [--keep]
OCP is a test oracle only; occt-rs never depends on it.
"""
import math
import os
import shutil
import subprocess
import sys
from pathlib import Path

from OCP.Bnd import Bnd_Box
from OCP.BRep import BRep_Builder
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_NurbsConvert,
                                BRepBuilderAPI_Transform)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.BRepTools import BRepTools
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.Geom import Geom_BezierCurve
from OCP.GeomAPI import GeomAPI_PointsToBSpline
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Elips, gp_Pnt, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.Message import Message_ProgressRange
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shape
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TopTools import TopTools_FormatVersion

ROOT = Path(__file__).resolve().parent.parent
# Limits on the relative error of volume and area against Open CASCADE.
EXACT_LIMIT = 1e-6  # ours, integrated over the B-Rep
BACK_LIMIT = 1e-5   # Open CASCADE reading what we wrote
MESH_LIMIT = 2e-3   # ours, from a tessellation
VERSIONS = [TopTools_FormatVersion.TopTools_FormatVersion_VERSION_1,
            TopTools_FormatVersion.TopTools_FormatVersion_VERSION_2,
            TopTools_FormatVersion.TopTools_FormatVersion_VERSION_3]


def box(x=10, y=8, z=6):
    return BRepPrimAPI_MakeBox(x, y, z).Shape()


def cylinder(x, y, z, r, h, direction=(0, 0, 1)):
    axis = gp_Ax2(gp_Pnt(x, y, z), gp_Dir(*direction))
    return BRepPrimAPI_MakeCylinder(axis, r, h).Shape()


def filleted():
    shape = box()
    maker = BRepFilletAPI_MakeFillet(shape)
    explorer = TopExp_Explorer(shape, TopAbs_EDGE)
    while explorer.More():
        maker.Add(1.0, TopoDS.Edge_s(explorer.Current()))
        explorer.Next()
    return maker.Shape()


def translation(x, y, z):
    t = gp_Trsf()
    t.SetTranslation(gp_Vec(x, y, z))
    return TopLoc_Location(t)


def rotation(angle, direction=(1, 1, 0)):
    t = gp_Trsf()
    t.SetRotation(gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(*direction)), angle)
    return TopLoc_Location(t)


def compound(*shapes):
    result, builder = TopoDS_Compound(), BRep_Builder()
    builder.MakeCompound(result)
    for shape in shapes:
        builder.Add(result, shape)
    return result


def nested():
    inner = compound(box(1, 2, 3).Moved(rotation(0.7)),
                     cylinder(5, 0, 0, 1, 2).Moved(rotation(1.1, (0, 1, 1))))
    step = translation(20, 0, 0)
    return compound(inner, inner.Moved(step.Multiplied(step)),
                    inner.Moved(rotation(0.5, (0, 0, 1))).Moved(translation(0, 30, 0)))


def profile_face(bezier=False):
    """A planar region in XZ bounded by a spline or Bezier curve and three lines."""
    curve = [(3, 0, 0), (4, 0, 1.5), (2.5, 0, 3), (3.5, 0, 5)]
    array = TColgp_Array1OfPnt(1, len(curve))
    for index, point in enumerate(curve, 1):
        array.SetValue(index, gp_Pnt(*point))
    geometry = Geom_BezierCurve(array) if bezier else GeomAPI_PointsToBSpline(array).Curve()
    edges = [BRepBuilderAPI_MakeEdge(geometry).Edge()]
    corners = [curve[-1], (1, 0, 5), (1, 0, 0), curve[0]]
    for start, end in zip(corners, corners[1:]):
        edges.append(BRepBuilderAPI_MakeEdge(gp_Pnt(*start), gp_Pnt(*end)).Edge())
    wire = BRepBuilderAPI_MakeWire()
    for edge in edges:
        wire.Add(edge)
    return BRepBuilderAPI_MakeFace(wire.Wire()).Face()


def revolved(shape, angle=2 * math.pi):
    axis = gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1))
    return BRepPrimAPI_MakeRevol(shape, axis, angle).Shape()


def elliptic_ring():
    frame = gp_Ax2(gp_Pnt(6, 0, 0), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0))
    edge = BRepBuilderAPI_MakeEdge(gp_Elips(frame, 2, 1)).Edge()
    face = BRepBuilderAPI_MakeFace(BRepBuilderAPI_MakeWire(edge).Wire()).Face()
    return revolved(face)


def mirrored(shape):
    t = gp_Trsf()
    t.SetMirror(gp_Ax2(gp_Pnt(12, 0, 0), gp_Dir(1, 0.3, 0.2)))
    return BRepBuilderAPI_Transform(shape, t, True).Shape()


def extrusion_area():
    """Caps plus perimeter times depth: BRepGProp misses the spline wall by 3e-4."""
    face, caps, length = profile_face(), GProp_GProps(), 0.0
    BRepGProp.SurfaceProperties_s(face, caps, 1e-12)
    explorer = TopExp_Explorer(face, TopAbs_EDGE)
    while explorer.More():
        curve = BRepAdaptor_Curve(TopoDS.Edge_s(explorer.Current()))
        length += GCPnts_AbscissaPoint.Length_s(curve, 1e-12)
        explorer.Next()
    return 2 * caps.Mass() + 4 * length


def trimmed_cases():
    """Faces whose trim is no parameter rectangle, swept surfaces and mirrors."""
    prism = BRepPrimAPI_MakePrism(profile_face(), gp_Vec(0, 4, 0)).Shape()
    bezier = BRepPrimAPI_MakePrism(profile_face(bezier=True), gp_Vec(0, 4, 0)).Shape()
    bore = cylinder(2.2, 2, -1, 0.7, 8)
    tool = BRepPrimAPI_MakeBox(gp_Pnt(-4, -20, -4), 30, 40, 8).Shape()
    tilted = tool.Moved(rotation(0.25, (0, 1, 0)))
    ball = BRepPrimAPI_MakeSphere(5).Shape()
    sphere_bore = BRepAlgoAPI_Cut(ball, cylinder(1, 0.5, -8, 2, 16)).Shape()
    cone = BRepPrimAPI_MakeCone(4, 1, 6).Shape()
    side_bore = cylinder(-6, 0.3, 2.5, 1, 12, (1, 0, 0))
    cross = BRepAlgoAPI_Cut(cylinder(0, 0, -6, 4, 12),
                            cylinder(-6, 0, 0, 2, 12, (1, 0, 0))).Shape()
    return {
        "extrusion": prism,
        "drilled_extrusion": BRepAlgoAPI_Cut(bezier, bore).Shape(),
        "revolution": revolved(profile_face()),
        "partial_revolution": revolved(profile_face(), 1.9),
        "elliptic_ring": elliptic_ring(),
        "drilled_sphere": sphere_bore,
        "cut_torus": BRepAlgoAPI_Cut(BRepPrimAPI_MakeTorus(10, 2).Shape(), tilted).Shape(),
        "drilled_cone": BRepAlgoAPI_Cut(cone, side_bore).Shape(),
        "nurbs_cross_drill": BRepBuilderAPI_NurbsConvert(cross).Shape(),
        # Converted surfaces keep collapsed poles but lose the analytic normal there.
        "nurbs_sphere": BRepBuilderAPI_NurbsConvert(ball).Shape(),
        "nurbs_torus": BRepBuilderAPI_NurbsConvert(BRepPrimAPI_MakeTorus(10, 2).Shape()).Shape(),
        "nurbs_fillet": BRepBuilderAPI_NurbsConvert(filleted()).Shape(),
        "nurbs_cone": BRepBuilderAPI_NurbsConvert(BRepPrimAPI_MakeCone(3, 0, 7).Shape()).Shape(),
        "mirrored_cylinder": mirrored(cylinder(1, 2, 3, 3, 7)),
        "mirrored_fillet": mirrored(filleted()),
        "mirrored_cross": mirrored(cross),
        "mirrored_ball": mirrored(sphere_bore),
    }


def cases():
    holed = BRepAlgoAPI_Cut(box(20, 12, 4), cylinder(5, 6, -1, 2, 6)).Shape()
    holed = BRepAlgoAPI_Cut(holed, cylinder(14, 6, -1, 3, 6)).Shape()
    cross = BRepAlgoAPI_Cut(cylinder(0, 0, -6, 4, 12),
                            cylinder(-6, 0, 0, 2, 12, (1, 0, 0))).Shape()
    oblique = BRepAlgoAPI_Cut(cylinder(0, 0, 0, 3, 8),
                              BRepPrimAPI_MakeBox(gp_Pnt(-8, -8, 5), 16, 16, 8).Shape()
                              .Moved(rotation(0.3, (0, 1, 0)))).Shape()
    return {
        "box": box(),
        "cylinder": cylinder(1, 2, 3, 3, 7),
        "cone": BRepPrimAPI_MakeCone(3, 0, 7).Shape(),
        "frustum": BRepPrimAPI_MakeCone(4, 2, 5).Shape(),
        "sphere": BRepPrimAPI_MakeSphere(5).Shape(),
        "torus": BRepPrimAPI_MakeTorus(10, 2).Shape(),
        "fillet": filleted(),
        "holed_plate": holed,
        "boss": BRepAlgoAPI_Fuse(box(10, 10, 2), cylinder(5, 5, 2, 2, 3)).Shape(),
        "cross_drill": cross,
        "oblique_cut": oblique,
        "nurbs_box": BRepBuilderAPI_NurbsConvert(box()).Shape(),
        "nurbs_cylinder": BRepBuilderAPI_NurbsConvert(cylinder(0, 0, 0, 3, 7)).Shape(),
        "moved": box().Moved(rotation(0.7)).Moved(translation(10, -3, 2)),
        "compound": nested(),
        **trimmed_cases(),
    }


def measure(shape):
    solids, explorer = 0, TopExp_Explorer(shape, TopAbs_SOLID)
    while explorer.More():
        solids += 1
        explorer.Next()
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumeProperties_s(shape, volume, 1e-10, True)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-10)
    return solids, volume.Mass(), area.Mass()


def relative(ours, theirs):
    return abs(ours - theirs) / max(abs(theirs), 1e-12)


def read(path):
    shape, builder = TopoDS_Shape(), BRep_Builder()
    if not BRepTools.Read_s(shape, str(path), builder, Message_ProgressRange()):
        return None
    return shape


def cargo_test(cargo, env, name):
    subprocess.run([cargo, "test", "-q", "--release", "-p", "occt-rs", "--test", name,
                    "--", "--ignored"], cwd=ROOT, env=env, check=True,
                   stdout=subprocess.DEVNULL)


def compare(key, expected, row, work, problems):
    """One table line; returns the number of failed checks (0 or 1)."""
    count, volume, area = expected
    n, exact_v, exact_a, mesh_v, mesh_a, valid, watertight, errors = row
    ev, ea = relative(float(exact_v), volume), relative(float(exact_a), area)
    mv, ma = relative(float(mesh_v), volume), relative(float(mesh_a), area)
    bad = int(n) != count or valid != "true" or watertight != "true" or bool(errors)
    bad = bad or max(ev, ea) > EXACT_LIMIT or max(mv, ma) > MESH_LIMIT
    line = (f"{key:22} {count:2} {volume:13.5f} {float(exact_v):13.5f} {ev:9.1e} "
            f"{ea:9.1e} {float(mesh_v):13.5f} {mv:9.1e} {watertight:>5}")
    if errors:
        problems.setdefault(key, []).append(errors)
    path = work / f"{key}.ours.brep"
    shape = read(path) if path.exists() else None
    if shape is None:
        line += "  no readable export"
        bad = True
    else:
        n, v, a = measure(shape)
        ok = BRepCheck_Analyzer(shape).IsValid()
        dv, da = relative(v, volume), relative(a, area)
        line += f" {dv:9.1e} {da:9.1e} {ok}"
        bad = bad or n != count or not ok or max(dv, da) > BACK_LIMIT
    print(line + ("  FAIL" if bad else ""))
    for problem in problems.get(key, []):
        print(f"    {problem}")
    return int(bad)


def main():
    work = ROOT / "target" / "brep_oracle"
    shutil.rmtree(work, ignore_errors=True)
    work.mkdir(parents=True)
    expected = {}
    for name, shape in cases().items():
        for number, version in enumerate(VERSIONS, 1):
            if number > 1 and name not in ("cylinder", "fillet", "compound"):
                continue
            key = f"{name}_v{number}"
            meshed = number == 3
            if meshed:
                BRepMesh_IncrementalMesh(shape, 0.5)
            BRepTools.Write_s(shape, str(work / f"{key}.brep"), meshed, False, version,
                              Message_ProgressRange())
            expected[key] = measure(shape)
    solids, volume, _ = expected["extrusion_v1"]
    expected["extrusion_v1"] = (solids, volume, extrusion_area())
    env = dict(os.environ, OCCT_BREP_ORACLE=work.as_posix())
    cargo = shutil.which("cargo") or str(Path.home() / ".cargo" / "bin" / "cargo")

    # Solids built by occt-rs: what Open CASCADE makes of our file is the reference.
    cargo_test(cargo, env, "r06_brep_oracle_kernel")
    problems, failures = {}, 0
    for line in (work / "kernel.tsv").read_text().splitlines():
        fields = line.split("\t")
        key = f"kernel_{fields[0]}"
        if fields[1] != "ok":
            print(f"{key:22} {fields[1]}: {fields[2]}")
            failures += 1
            continue
        shape = read(work / f"{key}.brep")
        if shape is None or not BRepCheck_Analyzer(shape).IsValid():
            print(f"{key:22} Open CASCADE rejects the file")
            failures += 1
            continue
        expected[key] = measure(shape)

    cargo_test(cargo, env, "r06_brep_oracle")
    rows = {}
    for line in (work / "report.tsv").read_text().splitlines():
        fields = line.split("\t")
        key = fields[0][:-5]
        if fields[1] == "ok":
            rows[key] = fields[2:]
        else:
            problems.setdefault(key, []).append(f"{fields[1]}: {fields[2]}")
    print(f"{'case':22} {'n':>2} {'OCCT volume':>13} {'exact volume':>13} {'dV':>9} "
          f"{'dA':>9} {'mesh volume':>13} {'mesh dV':>9} {'tight':>5} {'back dV':>9} "
          f"{'back dA':>9} valid")
    for key, reference in expected.items():
        if key in rows:
            failures += compare(key, reference, rows[key], work, problems)
        else:
            print(f"{key:22} not read: {problems.get(key)}")
            failures += 1
    print(f"failures: {failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
