#!/usr/bin/env python3
"""Product structure of the faceted and NURBS-only STEP writers, read by OCCT.

    python scripts/oracle_step_products.py

It first has the ignored test of `r15_products` write its files, then reads
each through XCAF and checks the product name, the shape and its measures.
Run with cadquery-ocp.
"""
from __future__ import annotations

import math
import subprocess
from pathlib import Path

from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPCAFControl import STEPCAFControl_Reader
from OCP.TCollection import TCollection_ExtendedString
from OCP.TDF import TDF_LabelSequence
from OCP.TDataStd import TDataStd_Name
from OCP.TDocStd import TDocStd_Document
from OCP.TopAbs import TopAbs_EDGE, TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.XCAFDoc import XCAFDoc_DocumentTool

ROOT = Path(__file__).resolve().parents[1]


def count(shape, kind):
    it, total = TopExp_Explorer(shape, kind), 0
    while it.More():
        total += 1
        it.Next()
    return total


def read(path):
    """The one free shape of the file and its name."""
    document = TDocStd_Document(TCollection_ExtendedString("doc"))
    reader = STEPCAFControl_Reader()
    reader.SetNameMode(True)
    assert reader.ReadFile(str(path)) == IFSelect_RetDone, "not read"
    assert reader.Transfer(document), "not transferred"
    tool = XCAFDoc_DocumentTool.ShapeTool_s(document.Main())
    labels = TDF_LabelSequence()
    tool.GetFreeShapes(labels)
    assert labels.Length() == 1, f"{labels.Length()} free shapes"
    label = labels.Value(1)
    name = TDataStd_Name()
    assert label.FindAttribute(TDataStd_Name.GetID_s(), name), "no name"
    return tool.GetShape_s(label), name.Get().ToExtString()


def measures(shape):
    out = []
    for properties in (BRepGProp.LinearProperties_s, BRepGProp.SurfaceProperties_s,
                       BRepGProp.VolumeProperties_s):
        props = GProp_GProps()
        properties(shape, props)
        out.append(props.Mass())
    return out


def close(label, found, expected, tolerance=1e-9):
    assert abs(found - expected) <= tolerance * abs(expected), f"{label} {found} != {expected}"


def saddle_area():
    """z = (x/2 - 1)(y/3 - 1) over 0..4 by 0..6, by Simpson's rule."""
    def height(x, y):
        return math.hypot(1.0, math.hypot((y / 3 - 1) / 2, (x / 2 - 1) / 3))

    n = 200
    weight = [1 if i in (0, n) else 4 if i % 2 else 2 for i in range(n + 1)]
    total = sum(weight[i] * weight[j] * height(4 * i / n, 6 * j / n)
                for i in range(n + 1) for j in range(n + 1))
    return total * (4 / n / 3) * (6 / n / 3)


def main():
    subprocess.run(["cargo", "test", "-q", "-p", "occt-rs", "--test", "r15_products", "--",
                    "--ignored"], cwd=ROOT, check=True, capture_output=True)
    work = ROOT / "target" / "oracle_step_products"
    total, failures = 0, 0
    for protocol in ("ap203", "ap214", "ap242"):
        for kind in ("faceted", "curve", "surface"):
            total += 1
            try:
                shape, name = read(work / f"{kind}_{protocol}.step")
                assert name == "it's a part", name
                length, area, volume = measures(shape)
                if kind == "faceted":
                    assert count(shape, TopAbs_SOLID) == 1 and count(shape, TopAbs_SHELL) == 1
                    assert count(shape, TopAbs_FACE) == 4
                    assert BRepCheck_Analyzer(shape).IsValid(), "invalid solid"
                    close("volume", volume, 4.0)
                    close("area", area, 3 + 4 + 6 + 0.5 * math.sqrt(244))
                    value = f"volume {volume:.12f}"
                elif kind == "curve":
                    assert count(shape, TopAbs_EDGE) == 1 and count(shape, TopAbs_FACE) == 0
                    close("length", length, 2 * math.pi)
                    value = f"length {length:.12f}"
                else:
                    assert count(shape, TopAbs_FACE) == 1
                    close("area", area, saddle_area(), 1e-7)
                    value = f"area {area:.12f}"
                print(f"{kind:8} {protocol}  {value}")
            except (AssertionError, RuntimeError) as problem:
                failures += 1
                print(f"{kind:8} {protocol}  FAILED {str(problem)[:200]}")
    print(f"{total - failures}/{total} passed")
    raise SystemExit(1 if failures else 0)


if __name__ == "__main__":
    main()
