#!/usr/bin/env python3
"""STEP interchange with Open CASCADE in both directions, AP203/AP214/AP242.

For every case and protocol: OCP writes the shape, `occt-exchange info` reads
it, `occt-exchange convert` writes it again, and OCP reads that file with empty
load and transfer check lists. Volume (of the solids), area and the number of
solids and loose shells are compared both ways. Run with cadquery-ocp:

    cargo build --release -p occt-rs --bin occt-exchange
    python scripts/oracle_step_exchange.py
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
from pathlib import Path

from OCP.BRep import BRep_Builder
from OCP.BRepAlgoAPI import BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepBuilderAPI import (BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeFace,
                                BRepBuilderAPI_MakeWire, BRepBuilderAPI_Transform)
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepFilletAPI import BRepFilletAPI_MakeFillet
from OCP.BRepGProp import BRepGProp
from OCP.BRepMesh import BRepMesh_IncrementalMesh
from OCP.BRepOffsetAPI import BRepOffsetAPI_ThruSections
from OCP.BRepPrimAPI import (BRepPrimAPI_MakeBox, BRepPrimAPI_MakeCone,
                             BRepPrimAPI_MakeCylinder, BRepPrimAPI_MakePrism,
                             BRepPrimAPI_MakeRevol, BRepPrimAPI_MakeSphere,
                             BRepPrimAPI_MakeTorus)
from OCP.GProp import GProp_GProps
from OCP.Geom import Geom_BezierCurve
from OCP.IFSelect import IFSelect_RetDone
from OCP.Interface import Interface_Static
from OCP.STEPControl import STEPControl_AsIs, STEPControl_Reader, STEPControl_Writer
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TopAbs import (TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID)
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound, TopoDS_Shell
from OCP.gp import gp_Ax1, gp_Ax2, gp_Circ, gp_Dir, gp_Pnt, gp_Trsf, gp_Vec

ROOT = Path(__file__).resolve().parents[1]
PROTOCOLS = {"ap203": "AP203", "ap214": "AP214IS", "ap242": "AP242DIS"}
# OCCT's quadrature on p-curve trimmed faces is good to about 1e-7.
TOLERANCE = 1e-6


def explore(shape, kind, avoid=None):
    it = TopExp_Explorer(shape, kind) if avoid is None else TopExp_Explorer(shape, kind, avoid)
    while it.More():
        yield it.Current()
        it.Next()


def compound(*shapes):
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for shape in shapes:
        builder.Add(out, shape)
    return out


def measure(shape):
    volume = 0.0
    for solid in explore(shape, TopAbs_SOLID):
        props = GProp_GProps()
        BRepGProp.VolumeProperties_s(solid, props, 1e-9)
        volume += props.Mass()
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
    loose = sum(1 for _ in explore(shape, TopAbs_SHELL, TopAbs_SOLID))
    loose += sum(1 for _ in explore(shape, TopAbs_FACE, TopAbs_SHELL))
    return {"volume": volume, "area": props.Mass(),
            "solids": sum(1 for _ in explore(shape, TopAbs_SOLID)), "shells": loose}


def moved(shape, x=0.0, y=0.0, z=0.0, angle=0.0):
    trsf = gp_Trsf()
    trsf.SetRotation(gp_Ax1(gp_Pnt(), gp_Dir(1, 1, 1)), angle)
    trsf.SetTranslationPart(gp_Vec(x, y, z))
    return BRepBuilderAPI_Transform(shape, trsf, True).Shape()


def open_shell():
    builder, shell = BRep_Builder(), TopoDS_Shell()
    builder.MakeShell(shell)
    faces = list(explore(BRepPrimAPI_MakeBox(gp_Pnt(20, 0, 0), 4, 5, 6).Shape(), TopAbs_FACE))
    for face in (faces[0], faces[2], faces[4]):
        builder.Add(shell, face)
    return shell


def profile():
    poles = TColgp_Array1OfPnt(1, 4)
    for i, p in enumerate([(10, 0, 0), (8, 6, 0), (3, 3, 0), (0, 5, 0)], 1):
        poles.SetValue(i, gp_Pnt(*p))
    wire = BRepBuilderAPI_MakeWire(
        BRepBuilderAPI_MakeEdge(Geom_BezierCurve(poles)).Edge(),
        BRepBuilderAPI_MakeEdge(gp_Pnt(0, 5, 0), gp_Pnt(0, 0, 0)).Edge(),
        BRepBuilderAPI_MakeEdge(gp_Pnt(0, 0, 0), gp_Pnt(10, 0, 0)).Edge(),
    ).Wire()
    return BRepBuilderAPI_MakeFace(wire).Face()


def circle(z, radius):
    ring = gp_Circ(gp_Ax2(gp_Pnt(0, 0, z), gp_Dir(0, 0, 1)), radius)
    return BRepBuilderAPI_MakeWire(BRepBuilderAPI_MakeEdge(ring).Edge()).Wire()


def filleted():
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    fillet = BRepFilletAPI_MakeFillet(box)
    edge = next(explore(box, TopAbs_EDGE))
    fillet.Add(1.0, TopoDS.Edge_s(edge))
    return fillet.Shape()


def loft():
    loft = BRepOffsetAPI_ThruSections(True, False)
    for z, radius in ((0, 4), (3, 6), (7, 2), (10, 3)):
        loft.AddWire(circle(z, radius))
    loft.Build()
    return loft.Shape()


def shapes():
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    axis = gp_Ax2(gp_Pnt(5, 4, -1), gp_Dir(0, 0, 1))
    drill = BRepPrimAPI_MakeCylinder(axis, 2, 8).Shape()
    cylinder = BRepPrimAPI_MakeCylinder(3, 4).Shape()
    triangle = BRepBuilderAPI_MakeWire()
    points = [gp_Pnt(3, 0, 0), gp_Pnt(6, 0, 0), gp_Pnt(3, 0, 4)]
    for a, b in zip(points, points[1:] + points[:1]):
        triangle.Add(BRepBuilderAPI_MakeEdge(a, b).Edge())
    revolved = BRepPrimAPI_MakeRevol(
        BRepBuilderAPI_MakeFace(triangle.Wire()).Face(),
        gp_Ax1(gp_Pnt(), gp_Dir(0, 0, 1))).Shape()
    return {
        "box": box,
        "cylinder_tilted": moved(cylinder, 1, 2, 3, 0.7),
        "cone_frustum": BRepPrimAPI_MakeCone(5, 2, 4).Shape(),
        "sphere": BRepPrimAPI_MakeSphere(gp_Pnt(1, 2, 3), 4).Shape(),
        "torus": BRepPrimAPI_MakeTorus(6, 2).Shape(),
        "drilled_box": BRepAlgoAPI_Cut(box, drill).Shape(),
        "box_cavity": BRepAlgoAPI_Cut(
            box, BRepPrimAPI_MakeBox(gp_Pnt(2, 2, 2), 3, 3, 2).Shape()).Shape(),
        "cylinder_cavity": BRepAlgoAPI_Cut(
            BRepPrimAPI_MakeCylinder(5, 10).Shape(),
            BRepPrimAPI_MakeSphere(gp_Pnt(0, 0, 5), 3).Shape()).Shape(),
        "fused_l": BRepAlgoAPI_Fuse(
            box, BRepPrimAPI_MakeBox(gp_Pnt(7, 0, 0), 3, 8, 12).Shape()).Shape(),
        "filleted_box": filleted(),
        "bezier_prism": BRepPrimAPI_MakePrism(profile(), gp_Vec(0, 0, 7)).Shape(),
        "revolved_triangle": revolved,
        "loft": loft(),
        "solid_and_shell": compound(box, open_shell()),
        "lone_cylinder_face": next(explore(cylinder, TopAbs_FACE)),
        "two_solids": compound(box, moved(cylinder, 30, 0, 0, 0.3)),
    }


def write_occt(shape, path, schema, unit="MM", tessellated=0):
    Interface_Static.SetCVal_s("write.step.schema", schema)
    Interface_Static.SetCVal_s("write.step.unit", unit)
    if tessellated:
        BRepMesh_IncrementalMesh(shape, 0.1)
    Interface_Static.SetIVal_s("write.step.tessellated", tessellated)
    writer = STEPControl_Writer()
    # The first writer of a process resets the schema.
    Interface_Static.SetCVal_s("write.step.schema", schema)
    Interface_Static.SetCVal_s("write.step.unit", unit)
    assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
    assert writer.Write(str(path)) == IFSelect_RetDone


def messages(checks):
    out = []
    checks.Start()
    while checks.More():
        check = checks.Value()
        for i in range(1, check.NbFails() + 1):
            out.append(f"fail #{checks.Number()}: {check.Fail(i).ToCString()}")
        for i in range(1, check.NbWarnings() + 1):
            out.append(f"warning #{checks.Number()}: {check.Warning(i).ToCString()}")
        checks.Next()
    return out


def read_occt(path):
    reader = STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, f"OCCT cannot read {path}"
    problems = messages(reader.WS().ModelCheckList())
    roots = reader.NbRootsForTransfer()
    assert roots > 0 and reader.TransferRoots() == roots, f"incomplete transfer of {path}"
    problems += messages(reader.WS().TransferReader().TransientProcess().CheckList(False))
    return reader.OneShape(), problems


class Ours:
    def __init__(self, binary):
        self.binary = binary

    def run(self, *args):
        done = subprocess.run([self.binary, *map(str, args)], capture_output=True)
        out = json.loads(done.stdout.decode("utf-8"))
        if not out.get("ok"):
            raise RuntimeError(out.get("error", {}).get("message", "failed"))
        return out


def error(found, expected):
    worst = 0.0
    for key in ("volume", "area"):
        a, b = found.get(key) or 0.0, expected[key]
        worst = max(worst, abs(a - b) / max(abs(b), 1.0))
    return worst


def check(label, found, expected):
    worst = error(found, expected)
    assert worst <= TOLERANCE, f"{label}: {found} against {expected}"
    for key in ("solids", "shells"):
        assert found[key] == expected[key], f"{label}: {key} {found[key]} != {expected[key]}"
    return worst


def ours_measure(info):
    solids = [b for b in info["bodies"] if b["type"] == "solid"]
    return {"volume": sum(b["volume"] for b in solids),
            "area": sum(b["area"] for b in info["bodies"]),
            "solids": len(solids), "shells": len(info["bodies"]) - len(solids)}


def bezier_prism_area():
    """2 caps of area 36.4 and 7 times the perimeter, the arc by Simpson.

    OCCT's surface area of the prism it builds is 6e-6 too large; its reading
    of our file agrees with this value.
    """
    poles = [(10, 0), (8, 6), (3, 3), (0, 5)]

    def speed(t):
        u = 1 - t
        d = [3 * u * u * (poles[1][i] - poles[0][i]) + 6 * u * t * (poles[2][i] - poles[1][i])
             + 3 * t * t * (poles[3][i] - poles[2][i]) for i in (0, 1)]
        return math.hypot(*d)

    n = 20000
    arc = sum((1 if i in (0, n) else 4 if i % 2 else 2) * speed(i / n) for i in range(n + 1)) / (3 * n)
    return 2 * 36.4 + 7 * (5 + 10 + arc)


def kinds(problems):
    """Check messages without the entity numbers."""
    return {p.split(" ")[0] + p.split(":", 1)[1] for p in problems}


def round_trip(ours, source, truth, protocol, out, allowed):
    """Reads `source`, writes it as `protocol`, lets OCCT read that.

    `allowed` are the check messages OCCT raises about its own file of the same
    shape.
    """
    info = ours.run("info", source)
    assert info["valid"], [b["issues"] for b in info["bodies"] if b["issues"]]
    read = check("our read", ours_measure(info), truth)
    out.unlink(missing_ok=True)
    ours.run("convert", source, out, "--protocol", protocol)
    shape, problems = read_occt(out)
    extra = kinds(problems) - allowed
    assert not extra, f"check list of our file: {sorted(extra)[:5]}"
    for message in sorted(kinds(problems)):
        print(f"    note: OCCT says of its own file too: {message}")
    assert BRepCheck_Analyzer(shape).IsValid(), "OCCT finds our file invalid"
    found = measure(shape)
    written = check("OCCT read of our file", found, truth)
    return info, found, max(read, written)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    suffix = ".exe" if (ROOT / "target/release/occt-exchange.exe").exists() else ""
    parser.add_argument("--binary", default=str(ROOT / f"target/release/occt-exchange{suffix}"))
    args = parser.parse_args()
    ours = Ours(args.binary)
    work = ROOT / "target" / "oracle_step_exchange"
    work.mkdir(parents=True, exist_ok=True)

    cases = [(name, shape, p, {}) for name, shape in shapes().items() for p in PROTOCOLS]
    box = BRepPrimAPI_MakeBox(10, 8, 6).Shape()
    cases += [("inch_box", box, p, {"unit": "INCH"}) for p in PROTOCOLS]
    cases.append(("tessellated_cylinder", BRepPrimAPI_MakeCylinder(3, 4).Shape(),
                  "ap242", {"tessellated": 1}))
    for path in sorted((ROOT / "crates/occt-rs/tests/r12_data").glob("synthetic_*.step")):
        cases.append((path.stem, path, "ap214", {}))

    failures = []
    print(f"{'case':32} {'proto':6} {'OCCT volume':>16} {'OCCT area':>16} {'worst rel err':>13}")
    for name, shape, protocol, options in cases:
        try:
            allowed = set()
            if isinstance(shape, Path):
                source = shape
                reference, _ = read_occt(shape)
                expected = measure(reference)
            else:
                source = work / f"{name}_{protocol}_occt.step"
                write_occt(shape, source, PROTOCOLS[protocol], **options)
                expected = measure(shape)
                allowed = kinds(read_occt(source)[1])
            if name == "bezier_prism":
                expected["area"] = bezier_prism_area()
            info, found, worst = round_trip(
                ours, source, expected, protocol,
                work / f"{name}_{protocol}_ours.step", allowed)
            if options.get("tessellated"):
                assert len(info["meshes"]) == 1 and info["meshes"][0]["triangles"] > 0
            print(f"{name:32} {protocol:6} {found['volume']:16.9f} {found['area']:16.9f} {worst:13.2e}")
        except (AssertionError, RuntimeError) as problem:
            failures.append((name, protocol, str(problem)))
            print(f"{name:32} {protocol:6} FAILED {str(problem)[:300]}")
    print(f"{len(cases) - len(failures)}/{len(cases)} passed")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
