"""Compare the general exact Boolean with Open CASCADE.

The same script checks the tangent cases of r05_tangent_boolean (R05_EXPORT).

Both operands are exported by this kernel as STEP, so Open CASCADE works on the
same geometry. Test oracle only (needs the OCP package):

    R04_EXPORT=<dir> cargo test --release -p occt-rs \
        --test r04_nurbs_boolean -- --include-ignored --nocapture \\
        --test-threads=1 > <dir>/rows.txt
    python scripts/oracle_nurbs_boolean.py <dir>
"""
import pathlib
import sys

from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
from OCP.BRepCheck import BRepCheck_Analyzer

from oracle_general_boolean import ball, measure, read_step, relative

# Open CASCADE 7.9 returns an empty common for these NURBS spheres (its own
# results break vol(A) + vol(B) = vol(A|B) + vol(A&B)), so the reference uses
# its analytic sphere, which is the same point set.
ANALYTIC = {
    "nsphere_sphere": ("a", (0, 0, 0, 3)),
    "wavy_nsphere": ("b", (5.4, 4.3, 8.3, 2.4)),
}


def main():
    directory = pathlib.Path(sys.argv[1])
    rows, operands, failures = {}, {}, []
    for line in (directory / "rows.txt").read_text(errors="replace").splitlines():
        tag = "ROW " if "ROW " in line else "OPERAND "
        parts = line[line.find(tag) :].split() if tag in line else line.split()
        if len(parts) == 6 and parts[0] == "ROW":
            rows[parts[1], parts[2]] = float(parts[3]), float(parts[4]), int(parts[5])
        elif len(parts) == 5 and parts[0] == "OPERAND":
            operands.setdefault(parts[1], {})[parts[2]] = float(parts[3])
        elif parts and parts[0] == "FAIL":
            failures.append(line)
    bad = len(failures)
    for line in failures:
        print(line)
    print("case op ours_volume occt_volume rel_volume rel_area solids valid step_rel_volume")
    for name in operands:
        a = read_step(directory / f"{name}-a.step")
        b = read_step(directory / f"{name}-b.step")
        for tag, shape in (("a", a), ("b", b)):
            volume = measure(shape)[0]
            if relative(operands[name][tag], volume) > 1e-4:
                print("OPERAND MISMATCH", name, tag, operands[name][tag], volume)
                bad += 1
        if name in ANALYTIC:
            tag, sphere = ANALYTIC[name]
            a, b = (ball(*sphere), b) if tag == "a" else (a, ball(*sphere))
        for op, result in (
            ("fuse", BRepAlgoAPI_Fuse(a, b)),
            ("cut_ab", BRepAlgoAPI_Cut(a, b)),
            ("cut_ba", BRepAlgoAPI_Cut(b, a)),
            ("common", BRepAlgoAPI_Common(a, b)),
        ):
            if (name, op) not in rows:
                continue
            volume, area, count = measure(result.Shape())
            v, s, n = rows[name, op]
            if n == 0:
                bad += count != 0
                print(f"{name} {op} empty, OCCT solids {count}")
                continue
            imported = read_step(directory / f"{name}-{op}.step")
            valid = BRepCheck_Analyzer(imported).IsValid()
            step_volume, _, step_count = measure(imported)
            errors = relative(v, volume), relative(s, area), relative(step_volume, volume)
            # OCCT rebuilds p-curves on import, hence the looser STEP bound.
            ok = errors[0] < 1e-5 and errors[1] < 1e-4 and errors[2] < 1e-4
            ok = ok and valid and n == count == step_count
            bad += not ok
            print(
                f"{name} {op} {v:.9f} {volume:.9f} {errors[0]:.1e} {errors[1]:.1e} "
                f"{n}/{count}/{step_count} {valid} {errors[2]:.1e} {'' if ok else 'MISMATCH'}"
            )
    print("mismatches", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
