"""Cross-check ellipse extrusion/revolution booleans against Open CASCADE.

Open CASCADE writes the lateral faces of an ellipse prism / revolution as
SURFACE_OF_LINEAR_EXTRUSION / SURFACE_OF_REVOLUTION. This script generates
both solids plus a transversal box with OCP, computes the three booleans
with BRepAlgoAPI, runs the same operations through the release
`occt-exchange` binary, and compares volumes (tolerance 1e-3: the general
engine fits the intersection curves as B-splines). Run with a Python that
has OCP (cadquery-ocp 7.9) installed.
"""
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
BIN = REPO / "target" / "release" / "occt-exchange.exe"


def cargo_env():
    env = dict(os.environ)
    if shutil.which("cargo") is None:
        env["PATH"] = str(Path.home() / ".cargo" / "bin") + os.pathsep + env.get("PATH", "")
    return env


def build():
    if BIN.exists():
        return
    subprocess.run(
        ["cargo", "build", "--release", "-p", "occt-rs", "--bin", "occt-exchange"],
        cwd=REPO, check=True, env=cargo_env(), capture_output=True, text=True,
    )


def exchange(op, a, b, out):
    proc = subprocess.run(
        [str(BIN), op, str(a), str(b), str(out)],
        cwd=REPO, capture_output=True, text=True, timeout=300,
    )
    payload = json.loads(proc.stdout.strip().splitlines()[-1])
    if not payload.get("ok"):
        raise RuntimeError(f"occt-exchange {op} failed: {payload}")
    return payload["volume"]


def main():
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCP.BRepBuilderAPI import (
        BRepBuilderAPI_MakeEdge,
        BRepBuilderAPI_MakeFace,
        BRepBuilderAPI_MakeWire,
    )
    from OCP.BRepGProp import BRepGProp
    from OCP.BRepPrimAPI import BRepPrimAPI_MakeBox, BRepPrimAPI_MakePrism, BRepPrimAPI_MakeRevol
    from OCP.GProp import GProp_GProps
    from OCP.IFSelect import IFSelect_RetDone
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer
    from OCP.gp import gp_Ax1, gp_Ax2, gp_Dir, gp_Elips, gp_Pnt, gp_Vec

    build()

    def volume(shape):
        props = GProp_GProps()
        BRepGProp.VolumeProperties_s(shape, props, 1e-9)
        return props.Mass()

    def write(shape, path):
        writer = STEPControl_Writer()
        assert writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone
        assert writer.Write(str(path)) == IFSelect_RetDone

    def ellipse_face(frame, major, minor):
        edge = BRepBuilderAPI_MakeEdge(gp_Elips(frame, major, minor)).Edge()
        wire = BRepBuilderAPI_MakeWire(edge).Wire()
        return BRepBuilderAPI_MakeFace(wire, True).Face()

    prism = BRepPrimAPI_MakePrism(
        ellipse_face(gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)), 6.0, 3.0),
        gp_Vec(0, 0, 10),
    ).Shape()
    prism_box = BRepPrimAPI_MakeBox(gp_Pnt(-2, -8, 4), 7, 9, 10).Shape()
    rev = BRepPrimAPI_MakeRevol(
        ellipse_face(gp_Ax2(gp_Pnt(8, 0, 0), gp_Dir(0, 1, 0), gp_Dir(1, 0, 0)), 2.0, 1.0),
        gp_Ax1(gp_Pnt(0, 0, 0), gp_Dir(0, 0, 1)),
        2 * math.pi,
    ).Shape()
    rev_box = BRepPrimAPI_MakeBox(gp_Pnt(6.5, -3, -2), 5.5, 6, 6).Shape()

    ops = {"cut": BRepAlgoAPI_Cut, "intersect": BRepAlgoAPI_Common, "add": BRepAlgoAPI_Fuse}
    failures = 0
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        cases = []
        for label, solid, box in [
            ("ellipse_prism", prism, prism_box),
            ("ellipse_revolution", rev, rev_box),
        ]:
            write(solid, tmp / f"{label}.step")
            write(box, tmp / f"{label}_box.step")
            for verb, occt_op in ops.items():
                reference = occt_op(solid, box)
                assert reference.IsDone(), f"{label} {verb}"
                expected = volume(reference.Shape())
                found = exchange(
                    verb,
                    tmp / f"{label}.step",
                    tmp / f"{label}_box.step",
                    tmp / f"{label}_{verb}.step",
                )
                ok = abs(found - expected) <= 1e-3
                print(f"{'PASS' if ok else 'FAIL'} {label} {verb}: {found:.6f} vs OCCT {expected:.6f}")
                failures += 0 if ok else 1
    if failures:
        sys.exit(1)
    print("all ellipse boolean cases match Open CASCADE")


if __name__ == "__main__":
    main()
