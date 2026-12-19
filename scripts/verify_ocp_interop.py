#!/usr/bin/env python3
"""Optional OCP (Open CASCADE Python) interoperability checker for occt-rs.

Keeps the Rust workspace strictly zero-dependency. Invoke manually when OCP is
installed in a Python environment:

    python scripts/verify_ocp_interop.py [--optional]

With `--optional`, exits 0 and prints a skip notice when OCP is unavailable.
"""
from __future__ import annotations

import subprocess
import sys
import tempfile
from pathlib import Path


def try_import_ocp():
    try:
        from OCP.BRepCheck import BRepCheck_Analyzer
        from OCP.BRepGProp import BRepGProp
        from OCP.GProp import GProp_GProps
        from OCP.IFSelect import IFSelect_RetDone
        from OCP.STEPCAFControl import STEPCAFControl_Reader
        from OCP.STEPControl import STEPControl_Reader
        from OCP.TCollection import TCollection_ExtendedString
        from OCP.TDocStd import TDocStd_Document
        from OCP.XCAFDoc import XCAFDoc_DocumentTool
        return {
            "BRepCheck_Analyzer": BRepCheck_Analyzer,
            "BRepGProp": BRepGProp,
            "GProp_GProps": GProp_GProps,
            "IFSelect_RetDone": IFSelect_RetDone,
            "STEPCAFControl_Reader": STEPCAFControl_Reader,
            "STEPControl_Reader": STEPControl_Reader,
            "TCollection_ExtendedString": TCollection_ExtendedString,
            "TDocStd_Document": TDocStd_Document,
            "XCAFDoc_DocumentTool": XCAFDoc_DocumentTool,
        }
    except ImportError:
        return None


def measure_step(ocp, path: Path) -> tuple[bool, float, float]:
    reader = ocp["STEPControl_Reader"]()
    status = reader.ReadFile(str(path))
    if status != ocp["IFSelect_RetDone"]:
        raise RuntimeError(f"OCP failed to read {path}: status={status}")
    reader.TransferRoots()
    shape = reader.OneShape()
    valid = ocp["BRepCheck_Analyzer"](shape).IsValid()
    vprops = ocp["GProp_GProps"]()
    sprops = ocp["GProp_GProps"]()
    ocp["BRepGProp"].VolumeProperties_s(shape, vprops)
    ocp["BRepGProp"].SurfaceProperties_s(shape, sprops)
    return bool(valid), float(vprops.Mass()), float(sprops.Mass())


def check_xcaf_assembly(ocp, path: Path) -> int:
    doc = ocp["TDocStd_Document"](ocp["TCollection_ExtendedString"]("MDTV-XCAF"))
    reader = ocp["STEPCAFControl_Reader"]()
    reader.SetColorMode(True)
    reader.SetNameMode(True)
    reader.SetLayerMode(True)
    if reader.ReadFile(str(path)) != ocp["IFSelect_RetDone"]:
        raise RuntimeError(f"STEPCAFControl_Reader failed on {path}")
    if not reader.Transfer(doc):
        raise RuntimeError(f"STEPCAFControl_Reader transfer failed on {path}")
    shape_tool = ocp["XCAFDoc_DocumentTool"].ShapeTool_s(doc.Main())
    from OCP.TDF import TDF_LabelSequence
    roots = TDF_LabelSequence()
    shape_tool.GetFreeShapes(roots)
    return roots.Length()


def run_cli(repo: Path, *args: str) -> None:
    subprocess.run(["cargo", "run", "--release", "--", *args], cwd=repo, check=True)


def main() -> int:
    optional = "--optional" in sys.argv[1:]
    ocp = try_import_ocp()
    if ocp is None:
        print("OCP is not installed in this Python environment; skipping live OCP checks.")
        return 0 if optional else 1

    repo = Path(__file__).resolve().parent.parent
    with tempfile.TemporaryDirectory() as tmp:
        tmp_dir = Path(tmp)
        box_a = tmp_dir / "box_a.step"
        box_b = tmp_dir / "box_b.step"
        cyl_through = tmp_dir / "cyl_through.step"
        cut_box = tmp_dir / "cut_box.step"
        cut_cyl = tmp_dir / "cut_cyl.step"
        run_cli(repo, "box", "10", "10", "10", str(box_a))
        run_cli(repo, "box", "10", "6", "12", str(box_b))
        run_cli(repo, "cylinder", "2", "12", str(cyl_through))
        run_cli(repo, "boolean", "cut", str(box_a), str(box_b), str(cut_box))
        run_cli(repo, "boolean", "cut", str(box_a), str(cyl_through), str(cut_cyl))
        for path in [cut_box, cut_cyl]:
            valid, vol, area = measure_step(ocp, path)
            roots = check_xcaf_assembly(ocp, path)
            print(f"{path.name}: valid={valid} roots={roots} vol={vol:.6f} area={area:.6f}")
            if not valid:
                return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
