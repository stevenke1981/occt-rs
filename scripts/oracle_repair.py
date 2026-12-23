"""Compare `occt-exchange repair` with Open CASCADE sewing and ShapeFix.

Test oracle only (needs the OCP package).

    cargo build --release -p occt-rs --bin occt-exchange
    python scripts/oracle_repair.py [CASE...]

Every case of `repair_cases.py` is written to target/oracle_repair, repaired by
both, and our output is read back and checked by Open CASCADE.
"""
import json
import math
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from OCP.BRepBuilderAPI import BRepBuilderAPI_Sewing
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps
from OCP.IGESControl import IGESControl_Reader
from OCP.ShapeFix import ShapeFix_Shape, ShapeFix_Solid
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_FACE, TopAbs_SHELL, TopAbs_SOLID
from OCP.TopoDS import TopoDS

from repair_cases import CASES, explore

ROOT = Path(__file__).resolve().parents[1]
FOLDER = ROOT / "target" / "oracle_repair"
SUFFIX = ".exe" if sys.platform == "win32" else ""
PROGRAM = ROOT / "target" / "release" / f"occt-exchange{SUFFIX}"
# Volumes and areas may differ by the tolerance times the size of the part.
SPAN = 40.0


def read(path):
    reader = IGESControl_Reader() if path.suffix == ".igs" else STEPControl_Reader()
    assert reader.ReadFile(str(path)) == 1, f"Open CASCADE cannot read {path}"
    reader.TransferRoots()
    return reader.OneShape()


def volume(shape):
    props = GProp_GProps()
    BRepGProp.VolumePropertiesGK_s(shape, props, 1e-9)
    return abs(props.Mass())


def area(shape):
    props = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, props, 1e-9)
    return props.Mass()


def reference(path, tolerance):
    """Free edges after sewing, and the volume and area when closed."""
    fixer = ShapeFix_Shape(read(path))
    fixer.Perform()
    sewing = BRepBuilderAPI_Sewing(tolerance)
    for face in explore(fixer.Shape(), TopAbs_FACE):
        sewing.Add(face)
    sewing.Perform()
    shape, free = sewing.SewedShape(), sewing.NbFreeEdges()
    shells = list(explore(shape, TopAbs_SHELL))
    solids = [ShapeFix_Solid().SolidFromShell(TopoDS.Shell_s(s)) for s in shells]
    return free, sum(map(volume, solids)), sum(map(area, solids))


def ours(path, tolerance):
    out = FOLDER / f"{path.stem}_out.step"
    out.unlink(missing_ok=True)
    done = subprocess.run([str(PROGRAM), "repair", str(path), str(out), "--tolerance",
                           repr(tolerance)], capture_output=True, text=True, timeout=120)
    text = done.stdout.strip() or done.stderr.strip()
    try:
        report = json.loads(text.splitlines()[-1]) if text else {}
    except json.JSONDecodeError:
        report = {"error": text}
    return done.returncode, report, out


def judge(name, answer, path):
    _, tolerance, expected = CASES[name]
    code, report, out = answer
    if expected == "error":
        good = code != 0 and not out.exists() and bool(report)
        return good, f"refused: {report}" if good else f"exit {code}: {report}"
    if code != 0:
        return False, f"exit {code}: {report}"
    if report["maxMovement"] > tolerance * 1.001:
        return False, f"moved {report['maxMovement']}"
    free, their_volume, their_area = reference(path, tolerance)
    shape = read(out)
    if expected == "open":
        found = sum(b["edges"] for b in report["freeBoundaries"])
        return (not report["closed"] and found == free), f"free edges ours {found} OCCT {free}"
    solids = list(explore(shape, TopAbs_SOLID))
    v, a = sum(map(volume, solids)), sum(map(area, solids))
    slack = tolerance * their_area + 1e-6 * their_volume
    # A band without its seam is not something the reference always repairs.
    known = free == 0 and their_volume > 0
    good = (report["closed"] and len(solids) == 1 and BRepCheck_Analyzer(shape).IsValid()
            and (not known or (abs(v - their_volume) <= slack
                               and abs(a - their_area) <= tolerance * SPAN + 1e-6 * their_area)))
    detail = (f"volume {v:.6f}/{their_volume:.6f} area {a:.6f}/{their_area:.6f} "
              f"moved {report['maxMovement']:.1e}")
    if not known:
        detail += f"  OCCT leaves {free} free edges"
    if not good:
        detail += f"  solids {len(solids)} valid {BRepCheck_Analyzer(shape).IsValid()}"
    return good and math.isfinite(v), detail


def main():
    FOLDER.mkdir(parents=True, exist_ok=True)
    names = sys.argv[1:] or list(CASES)
    paths = {name: CASES[name][0](FOLDER, name) for name in names}
    with ThreadPoolExecutor(6) as pool:
        answers = dict(zip(names, pool.map(lambda n: ours(paths[n], CASES[n][1]), names)))
    failed = 0
    for name in names:
        good, detail = judge(name, answers[name], paths[name])
        failed += not good
        print(f"{'PASS' if good else 'FAIL'} {name:24} {detail}", flush=True)
    print(f"{len(names) - failed}/{len(names)} cases agree")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
