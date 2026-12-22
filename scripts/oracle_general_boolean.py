"""Compare the general exact Boolean with Open CASCADE.

Test oracle only (needs the OCP package). First export our results:

    R02_EXPORT=<dir> cargo test --release -p occt-rs \
        --test r02_general_boolean -- --nocapture --test-threads=1 > <dir>/rows.txt
    python scripts/oracle_general_boolean.py <dir>
"""
import math
import pathlib
import sys

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer
from OCP.BRepGProp import BRepGProp
from OCP.BRepPrimAPI import (
    BRepPrimAPI_MakeBox,
    BRepPrimAPI_MakeCone,
    BRepPrimAPI_MakeCylinder,
    BRepPrimAPI_MakeSphere,
    BRepPrimAPI_MakeTorus,
)
from OCP.GProp import GProp_GProps
from OCP.IFSelect import IFSelect_RetDone
from OCP.STEPControl import STEPControl_Reader
from OCP.TopAbs import TopAbs_SOLID
from OCP.TopExp import TopExp_Explorer
from OCP.gp import gp_Ax2, gp_Dir, gp_Pnt


def ax(x, y, z):
    return gp_Ax2(gp_Pnt(x, y, z), gp_Dir(0, 0, 1), gp_Dir(1, 0, 0))


def x_ax(x, y, z):
    return gp_Ax2(gp_Pnt(x, y, z), gp_Dir(1, 0, 0), gp_Dir(0, 1, 0))


def box():
    return BRepPrimAPI_MakeBox(10.0, 10.0, 10.0).Shape()


def ball(x, y, z, r):
    return BRepPrimAPI_MakeSphere(gp_Pnt(x, y, z), r).Shape()


def cylinder(frame, r, h):
    return BRepPrimAPI_MakeCylinder(frame, r, h).Shape()


def chained():
    holed = BRepAlgoAPI_Cut(box(), cylinder(ax(5, 5, -1), 2.0, 12.0)).Shape()
    return holed, ball(6.5, 5.2, 10, 2.5)


CASES = {
    "box_sphere_face": lambda: (box(), ball(10, 5, 5, 3)),
    "box_sphere_edge": lambda: (box(), ball(10, 9, 5, 3)),
    "box_sphere_corner": lambda: (box(), ball(9, 9.5, 9, 3)),
    "box_cone": lambda: (box(), BRepPrimAPI_MakeCone(ax(5, 4, 7), 3.0, 1.0, 6.0).Shape()),
    "box_torus": lambda: (box(), BRepPrimAPI_MakeTorus(ax(10, 5, 5), 3.0, 1.0).Shape()),
    "cylinder_sphere": lambda: (cylinder(ax(0, 0, 0), 3.0, 10.0), ball(2, 1, 5, 2.5)),
    "sphere_sphere": lambda: (ball(0, 0, 0, 3), ball(3, 1, 1, 2.5)),
    "skew_cylinders": lambda: (
        cylinder(ax(0, 0, -5), 3.0, 10.0),
        cylinder(x_ax(-6, 0.8, 0), 1.5, 12.0),
    ),
    "cap_cylinders": lambda: (
        cylinder(ax(0, 0, 0), 3.0, 10.0),
        cylinder(x_ax(-5.5, 0.3, 5), 2.0, 8.0),
    ),
    "chained": chained,
}


def measure(shape):
    volume, area = GProp_GProps(), GProp_GProps()
    BRepGProp.VolumePropertiesGK_s(shape, volume, 1e-9)
    BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    count = 0
    explorer = TopExp_Explorer(shape, TopAbs_SOLID)
    while explorer.More():
        count += 1
        explorer.Next()
    return volume.Mass(), area.Mass(), count


def read_step(path):
    reader = STEPControl_Reader()
    if reader.ReadFile(str(path)) != IFSelect_RetDone:
        raise RuntimeError(f"cannot read {path}")
    reader.TransferRoots()
    return reader.OneShape()


def relative(a, b):
    return abs(a - b) / max(abs(b), 1e-12)


def main():
    directory = pathlib.Path(sys.argv[1])
    ours = {}
    for line in (directory / "rows.txt").read_text(errors="replace").splitlines():
        parts = line[line.find("ROW ") :].split()
        if len(parts) == 6 and parts[0] == "ROW":
            ours[parts[1], parts[2]] = float(parts[3]), float(parts[4]), int(float(parts[5]))
    failed = 0
    print("case op ours_volume occt_volume rel_volume rel_area solids step_valid step_rel_volume")
    for name, make in CASES.items():
        a, b = make()
        for op, result in (
            ("fuse", BRepAlgoAPI_Fuse(a, b)),
            ("cut_ab", BRepAlgoAPI_Cut(a, b)),
            ("cut_ba", BRepAlgoAPI_Cut(b, a)),
            ("common", BRepAlgoAPI_Common(a, b)),
        ):
            volume, area, count = measure(result.Shape())
            if (name, op) not in ours:
                print(name, op, "MISSING")
                failed += 1
                continue
            v, s, n = ours[name, op]
            imported = read_step(directory / f"{name}-{op}.step")
            valid = BRepCheck_Analyzer(imported).IsValid()
            step_volume, _, step_count = measure(imported)
            errors = relative(v, volume), relative(s, area), relative(step_volume, volume)
            ok = errors[0] < 1e-5 and errors[1] < 1e-5 and n == count == step_count
            # The STEP file has no pcurves on quadrics, so OCCT rebuilds them
            # approximately: its own result exported that way (surfacecurve.mode
            # 0) deviates by up to 7e-5 in volume for sphere_sphere.
            ok = ok and valid and errors[2] < 1e-4
            failed += not ok
            print(
                f"{name} {op} {v:.9f} {volume:.9f} {errors[0]:.1e} {errors[1]:.1e} "
                f"{n}/{count}/{step_count} {valid} {errors[2]:.1e} {'' if ok else 'MISMATCH'}"
            )
    print("mismatches", failed)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
