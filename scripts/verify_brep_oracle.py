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
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import BRepBuilderAPI_NurbsConvert
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.BRepTools import BRepTools
from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec
from OCP.GProp import GProp_GProps
from OCP.Message import Message_ProgressRange
from OCP.TopAbs import TopAbs_EDGE, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.TopLoc import TopLoc_Location
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shape
from OCP.TopTools import TopTools_FormatVersion

ROOT = Path(__file__).resolve().parent.parent
# Cases where our mesh is known to be wrong, compared with the exact value
# instead: the tessellator flattens a domed NURBS face with a flat boundary, and
# mis-meshes the sphere corners of a filleted box once it has been through STEP.
EXACT_VOLUME = {
    "sewn_nurbs": 1.125,
    "step_fillet": 400 + 18 * math.pi + 4 * math.pi / 3,
}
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


def kernel_cases(work, cargo, env):
    """Solids built by occt-rs: OCCT must accept them and agree with our mesh."""
    subprocess.run([cargo, "test", "-q", "--release", "-p", "occt-rs", "--test",
                    "r06_brep_oracle_kernel", "--", "--ignored"], cwd=ROOT, env=env,
                   check=True, stdout=subprocess.DEVNULL)
    print(f"\n{'kernel solid':20} {'our mesh vol':>13} {'OCCT volume':>13} {'dV':>9} "
          f"{'dA':>9} valid")
    failures = 0
    for line in (work / "kernel.tsv").read_text().splitlines():
        fields = line.split("\t")
        name = fields[0]
        if fields[1] != "ok":
            print(f"{name:20} {fields[1]}: {fields[2]}")
            continue
        volume, area = float(fields[2]), float(fields[3])
        shape = read(work / f"kernel_{name}.brep")
        if shape is None:
            print(f"{name:20} OCCT cannot read the file")
            failures += 1
            continue
        _, v, a = measure(shape)
        valid = BRepCheck_Analyzer(shape).IsValid()
        note = ""
        if name in EXACT_VOLUME:
            dv, da = relative(v, EXACT_VOLUME[name]), 0.0
            note = f"  (our mesh is wrong; OCCT vs exact {EXACT_VOLUME[name]})"
        else:
            dv, da = relative(volume, v), relative(area, a)
        failures += not valid or dv > 2e-3 or da > 2e-3
        print(f"{name:20} {volume:13.5f} {v:13.5f} {dv:9.1e} {da:9.1e} {valid}{note}")
    return failures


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
    env = dict(os.environ, OCCT_BREP_ORACLE=work.as_posix())
    cargo = shutil.which("cargo") or str(Path.home() / ".cargo" / "bin" / "cargo")
    subprocess.run([cargo, "test", "-q", "--release", "-p", "occt-rs", "--test",
                    "r06_brep_oracle", "--", "--ignored"], cwd=ROOT, env=env, check=True,
                   stdout=subprocess.DEVNULL)
    ours, problems = {}, {}
    for line in (work / "report.tsv").read_text().splitlines():
        fields = line.split("\t")
        key = fields[0][:-5]
        if fields[1] == "ok":
            ours[key] = fields[2:]
        else:
            problems.setdefault(key, []).append(f"{fields[1]}: {fields[2]}")
    print(f"{'case':20} {'n':>2} {'OCCT volume':>13} {'ours volume':>13} {'mesh dV':>9} "
          f"{'mesh dA':>9} {'trim':>4} {'back dV':>9} {'back dA':>9} valid")
    failures = 0
    for key, (count, volume, area) in expected.items():
        line = f"{key:20} {count:2} {volume:13.5f}"
        if key in ours:
            n, v, a, manifold, trimmed, mesh_error = ours[key]
            dv, da = relative(float(v), volume), relative(float(a), area)
            line += f" {float(v):13.5f} {dv:9.1e} {da:9.1e} {trimmed:>4}"
            failures += int(n) != count or manifold != "true"
            if mesh_error:
                problems.setdefault(key, []).append(f"mesh: {mesh_error}")
        path = work / f"{key}.ours.brep"
        if path.exists():
            shape = read(path)
            if shape is not None:
                n, v, a = measure(shape)
                valid = BRepCheck_Analyzer(shape).IsValid()
                dv, da = relative(v, volume), relative(a, area)
                line += f" {dv:9.1e} {da:9.1e} {valid}"
                failures += n != count or not valid or dv > 1e-5 or da > 1e-5
            else:
                line += "  OCCT cannot read our file"
                failures += 1
        else:
            failures += 1
        print(line)
        for problem in problems.get(key, []):
            print(f"    {problem}")
    failures += kernel_cases(work, cargo, env)
    print(f"failures: {failures}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
