#!/usr/bin/env python3
"""Curve-only STEP and IGES exchange with Open CASCADE.

Open CASCADE writes wires as STEP (geometric curve sets, AP203/AP214/AP242)
and IGES, `occt-exchange convert` rewrites each as STEP and as IGES, and Open
CASCADE reads the results. The number of edges, their total length, the set of
their end points and the bounding box must match what Open CASCADE reads from
its own file. Run with cadquery-ocp:

    cargo build --release -p occt-rs --bin occt-exchange
    python scripts/oracle_wires.py
"""
from __future__ import annotations

import argparse
import json
import math
import subprocess
from pathlib import Path

from OCP.BRep import BRep_Builder, BRep_Tool
from OCP.BRepAdaptor import BRepAdaptor_Curve
from OCP.BRepBndLib import BRepBndLib
from OCP.BRepBuilderAPI import BRepBuilderAPI_MakeEdge, BRepBuilderAPI_MakeWire
from OCP.Bnd import Bnd_Box
from OCP.GCPnts import GCPnts_AbscissaPoint
from OCP.Geom import Geom_BezierCurve, Geom_BSplineCurve
from OCP.IFSelect import IFSelect_RetDone
from OCP.IGESControl import IGESControl_Reader, IGESControl_Writer
from OCP.Interface import Interface_Static
from OCP.STEPControl import (STEPControl_AsIs, STEPControl_GeometricCurveSet,
                             STEPControl_Reader, STEPControl_Writer)
from OCP.TColStd import TColStd_Array1OfInteger, TColStd_Array1OfReal
from OCP.TColgp import TColgp_Array1OfPnt
from OCP.TopAbs import TopAbs_EDGE, TopAbs_VERTEX, TopAbs_WIRE
from OCP.TopExp import TopExp_Explorer
from OCP.TopoDS import TopoDS, TopoDS_Compound
from OCP.gp import gp_Ax2, gp_Circ, gp_Dir, gp_Elips, gp_Pnt

ROOT = Path(__file__).resolve().parents[1]


def explore(shape, kind):
    it = TopExp_Explorer(shape, kind)
    while it.More():
        yield it.Current()
        it.Next()


def edge(*args):
    return BRepBuilderAPI_MakeEdge(*args).Edge()


def wire(*edges):
    builder = BRepBuilderAPI_MakeWire()
    for e in edges:
        builder.Add(e)
    return builder.Wire()


def points(values):
    out = TColgp_Array1OfPnt(1, len(values))
    for i, p in enumerate(values, 1):
        out.SetValue(i, gp_Pnt(*p))
    return out


def bspline():
    knots, mults = TColStd_Array1OfReal(1, 3), TColStd_Array1OfInteger(1, 3)
    for i, (k, m) in enumerate([(0, 3), (1, 1), (2, 3)], 1):
        knots.SetValue(i, k)
        mults.SetValue(i, m)
    weights = TColStd_Array1OfReal(1, 4)
    for i, w in enumerate([1, 0.7, 1.4, 1], 1):
        weights.SetValue(i, w)
    poles = points([(0, -10, 0), (2, -7, 3), (6, -13, -1), (9, -10, 2)])
    return Geom_BSplineCurve(poles, weights, knots, mults, 2)


def cases():
    corners = [gp_Pnt(*p) for p in ((0, 0, 0), (4, 0, 0), (4, 2, 0), (0, 2, 1))]
    outline = [edge(a, b) for a, b in zip(corners, corners[1:] + corners[:1])]
    tilted = gp_Circ(gp_Ax2(gp_Pnt(10, 0, 1), gp_Dir(1, 1, 1)), 2)
    flat = gp_Circ(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 3)
    bezier = Geom_BezierCurve(points([(0, 10, 0), (2, 13, 1), (5, 7, 2), (8, 10, 0)]))
    ellipse = gp_Elips(gp_Ax2(gp_Pnt(0, 0, 20), gp_Dir(0, 0, 1)), 5, 2)
    slot = [edge(gp_Pnt(-3, 0, 0), gp_Pnt(3, 0, 0)), edge(flat, 0.0, math.pi)]
    return {
        "lines": [wire(*outline)],
        "circles": [wire(edge(tilted)), wire(edge(tilted, 0.4, 2.1))],
        "arc_and_line": [wire(slot[1], slot[0])],
        "splines": [wire(edge(bezier)), wire(edge(bspline())), wire(edge(bspline(), 0.3, 1.6))],
        "ellipses": [wire(edge(ellipse)), wire(edge(ellipse, 0.3, 4.0))],
        "mixed": [wire(*outline), wire(edge(tilted)), wire(edge(bezier)),
                  wire(edge(ellipse, 0.3, 4.0))],
    }


def compound(shapes):
    builder, out = BRep_Builder(), TopoDS_Compound()
    builder.MakeCompound(out)
    for shape in shapes:
        builder.Add(out, shape)
    return out


def write(shape, path, kind):
    if kind == "iges":
        writer = IGESControl_Writer("MM", 0)
        assert writer.AddShape(shape)
        writer.ComputeModel()
        assert writer.Write(str(path))
        return
    schema = {"ap203": "AP203", "ap214": "AP214IS", "ap242": "AP242DIS"}[kind]
    Interface_Static.SetCVal_s("write.step.schema", schema)
    writer = STEPControl_Writer()
    Interface_Static.SetCVal_s("write.step.schema", schema)
    mode = STEPControl_GeometricCurveSet if kind == "ap214" else STEPControl_AsIs
    assert writer.Transfer(shape, mode) == IFSelect_RetDone
    assert writer.Write(str(path)) == IFSelect_RetDone


def measure(path):
    reader = IGESControl_Reader() if path.suffix == ".igs" else STEPControl_Reader()
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, f"cannot read {path.name}"
    reader.TransferRoots()
    shape = reader.OneShape()
    edges, seen, length, ends = [], [], 0.0, []
    for found in explore(shape, TopAbs_EDGE):
        if any(found.IsSame(s) for s in seen):
            continue
        seen.append(found)
        item = TopoDS.Edge_s(found)
        if BRep_Tool.Degenerated_s(item):
            continue
        curve = BRepAdaptor_Curve(item)
        a, b = curve.FirstParameter(), curve.LastParameter()
        edges.append(item)
        length += GCPnts_AbscissaPoint.Length_s(curve, a, b, 1e-10)
        ends.extend([curve.Value(a).Coord(), curve.Value(b).Coord()])
    box = Bnd_Box()
    BRepBndLib.AddOptimal_s(shape, box, False, False)
    return {"edges": len(edges), "length": length, "ends": sorted(ends),
            "box": list(box.Get()), "wires": sum(1 for _ in explore(shape, TopAbs_WIRE))}


def check(label, truth, found):
    assert found["edges"] == truth["edges"], f"{label}: {found['edges']} edges, not {truth['edges']}"
    error = abs(found["length"] - truth["length"]) / truth["length"]
    assert error < 1e-7, f"{label}: length {found['length']} != {truth['length']}"
    # Every end point of one file is one of the other: direction may differ.
    for a, b in ((truth, found), (found, truth)):
        for point in a["ends"]:
            assert any(math.dist(point, other) < 1e-6 for other in b["ends"]), \
                f"{label}: end {point} is missing"
    assert all(abs(a - b) < 1e-5 for a, b in zip(truth["box"], found["box"])), \
        f"{label}: box {found['box']} != {truth['box']}"
    return error


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    suffix = ".exe" if (ROOT / "target/release/occt-exchange.exe").exists() else ""
    parser.add_argument("--binary", default=str(ROOT / f"target/release/occt-exchange{suffix}"))
    parser.add_argument("--only", default="", help="run the cases whose name contains this")
    args = parser.parse_args()
    work = ROOT / "target" / "oracle_wires"
    work.mkdir(parents=True, exist_ok=True)

    def run(*words):
        done = subprocess.run([args.binary, *map(str, words)], capture_output=True)
        out = json.loads(done.stdout.decode("utf-8"))
        assert out.get("ok"), out.get("error")
        return out

    total, failures = 0, 0
    for name, wires in cases().items():
        for kind in ("ap203", "ap214", "ap242", "iges"):
            if args.only not in f"{name}_{kind}":
                continue
            total += 1
            source = work / f"{name}_{kind}{'.igs' if kind == 'iges' else '.step'}"
            try:
                write(compound(wires), source, kind)
                truth = measure(source)
                assert run("info", source)["wires"] > 0
                worst = 0.0
                for suffix_out in (".step", ".igs"):
                    ours = work / f"{name}_{kind}_ours{suffix_out}"
                    ours.unlink(missing_ok=True)
                    run("convert", source, ours)
                    worst = max(worst, check(f"OCCT reads {ours.name}", truth, measure(ours)))
                    back = work / f"{name}_{kind}_back{suffix_out}"
                    back.unlink(missing_ok=True)
                    run("convert", ours, back)
                    worst = max(worst, check(f"OCCT reads {back.name}", truth, measure(back)))
                print(f"{name:14} {kind:6} edges {truth['edges']:2} length "
                      f"{truth['length']:14.9f}  worst {worst:.2e}")
            except (AssertionError, RuntimeError) as problem:
                failures += 1
                print(f"{name:14} {kind:6} FAILED {str(problem)[:300]}")
    print(f"{total - failures}/{total} passed")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
