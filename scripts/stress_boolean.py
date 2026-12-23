"""Seeded random chains of exact Booleans, compared with Open CASCADE.

Test oracle only (needs the OCP package).

    python scripts/stress_boolean.py                 # 160 chains, about a minute
    python scripts/stress_boolean.py --seeds 0:600   # longer run
    python scripts/stress_boolean.py --seeds 17:18   # one chain, verbose

Each chain applies 3 to 6 Booleans to random primitives and to solids Open
CASCADE wrote, optionally re-exporting and re-importing the result through STEP
or IGES between steps. Every step is classified as a match, an explicit error
or WRONG. The exit code is 1 if anything is WRONG or panicked.
"""
import argparse
import collections
import concurrent.futures
import math
import multiprocessing
import os
import pathlib
import random
import shutil
import re
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "scripts"))

# Fixtures: builder name in step_reader_oracle and rough centre.
FIXTURES = {
    "filleted_box": (10, 7.5, 5),
    "filleted_cyl": (0, 0, 4.5),
    "chamfer_cyl": (0, 0, 4.5),
    "loft": (0, 0, 12),
    "loft_ruled": (0, 0, 12),
    "revolved_spline": (0, 0, 7),
    "extruded_spline": (6, 4, 3.5),
    "ellipse_prism": (0, 0, 3),
    "polygon_prism": (5, 6, 2.5),
    "plate_holes": (15, 10, 2),
    "hollow_box": (10, 10, 10),
    "periodic_prism": (2, 0, 2.5),
    "revolved_ellipse": (0, 0, 0),
    "revolved_partial": (0, 1, 4),
    "parabola_prism": (1.5, -0.5, 1.5),
    "nurbs_cyl": (0, 0, 4.5),
    "nurbs_box": (5, 4, 3),
}


def unit(v):
    n = math.sqrt(sum(c * c for c in v))
    return tuple(c / n for c in v)


def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def frame(rng, aligned):
    """A right-handed (z, x) direction pair."""
    if aligned:
        axes = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
        z = rng.choice(axes)
        x = rng.choice([a for a in axes if sum(p * q for p, q in zip(a, z)) == 0])
        return z, x
    z = unit([rng.gauss(0, 1) for _ in range(3)])
    x = unit(cross(z, unit([rng.gauss(0, 1) for _ in range(3)])))
    return z, x


def operand(rng, aligned, first):
    """(kind, origin, z, x, parameters) near the origin."""

    def value(lo, hi):
        v = rng.uniform(lo, hi)
        return max(0.5, round(v * 2) / 2) if aligned else round(v, 3)

    def coordinate(spread):
        v = rng.uniform(-spread, spread)
        return round(v) if aligned else round(v, 3)

    kinds = ["box", "cyl", "cone", "ball", "torus", "file"]
    weights = [30, 25, 10, 12, 8, 15]
    if first:
        weights = [30, 15, 5, 5, 5, 40]
    kind = rng.choices(kinds, weights)[0]
    z, x = frame(rng, aligned)
    centre = [coordinate(4) for _ in range(3)]
    y = cross(z, x)

    def place(local):
        return tuple(centre[i] - (x[i] * local[0] + y[i] * local[1] + z[i] * local[2]) for i in range(3))

    if kind == "box":
        p = [value(3, 10) for _ in range(3)]
        return "box", place([c / 2 for c in p]), z, x, p
    if kind == "cyl":
        r, h = value(1, 4), value(3, 12)
        return "cyl", place((0, 0, h / 2)), z, x, [r, h]
    if kind == "cone":
        r1, h = value(2, 4), value(3, 8)
        r2 = value(0.5, r1 - 0.5) if rng.random() < 0.8 else 0.0
        return "cone", place((0, 0, h / 2)), z, x, [r1, r2, h]
    if kind == "ball":
        return "ball", tuple(centre), z, x, [value(1.5, 5)]
    if kind == "torus":
        major = value(2.5, 5)
        return "torus", tuple(centre), z, x, [major, value(0.5, min(2.0, major - 0.5))]
    name = rng.choice(sorted(FIXTURES))
    suffix = ".brep" if rng.random() < 0.3 else ".stp"
    return name + suffix, place(FIXTURES[name]), z, x, []


def make_case(seed):
    rng = random.Random(seed)
    aligned = rng.random() < 0.35
    exchange = rng.choices(["none", "step", "iges", "brep"], [45, 25, 15, 15])[0]
    steps = [(None, operand(rng, aligned, True))]
    for _ in range(rng.randint(3, 6)):
        op = rng.choices(["fuse", "cut", "common"], [40, 45, 15])[0]
        steps.append((op, operand(rng, aligned, False)))
    return seed, exchange, steps


def case_line(case):
    seed, exchange, steps = case
    parts = [f"{seed} {exchange}"]
    for op, (kind, o, z, x, p) in steps:
        words = [] if op is None else [op]
        words.append(kind)
        words += [repr(float(v)) for v in (*o, *z, *x, *p)]
        parts.append(" ".join(words))
    return " | ".join(parts)


# --- Open CASCADE side -------------------------------------------------------


def write_fixtures(directory):
    import step_reader_oracle as oracle
    from OCP.BRepTools import BRepTools
    from OCP.STEPControl import STEPControl_AsIs, STEPControl_Writer

    renamed = {
        "filleted_cyl": oracle.filleted_cylinder,
        "chamfer_cyl": oracle.chamfer_cylinder,
        "loft_ruled": lambda: oracle.loft(True),
        "plate_holes": oracle.plate_with_holes,
        "nurbs_cyl": lambda: oracle.nurbs(oracle.cylinder(4, 9)),
        "nurbs_box": lambda: oracle.nurbs(oracle.box(10, 8, 6)),
    }
    for name in FIXTURES:
        step, brep = directory / f"{name}.stp", directory / f"{name}.brep"
        if step.exists() and brep.exists():
            continue
        maker = renamed.get(name) or getattr(oracle, name)
        shape = maker()
        writer = STEPControl_Writer()
        writer.Transfer(shape, STEPControl_AsIs)
        writer.Write(str(step))
        BRepTools.Write_s(shape, str(brep))


def shape_of(spec, fixtures, cache):
    from OCP.BRepBuilderAPI import BRepBuilderAPI_Transform
    from OCP.BRepPrimAPI import (
        BRepPrimAPI_MakeBox,
        BRepPrimAPI_MakeCone,
        BRepPrimAPI_MakeCylinder,
        BRepPrimAPI_MakeSphere,
        BRepPrimAPI_MakeTorus,
    )
    from OCP.gp import gp_Ax2, gp_Ax3, gp_Dir, gp_Pnt, gp_Trsf
    from oracle_general_boolean import read_step

    kind, o, z, x, p = spec
    ax = gp_Ax2(gp_Pnt(*o), gp_Dir(*z), gp_Dir(*x))
    if kind == "box":
        return BRepPrimAPI_MakeBox(ax, *p).Shape()
    if kind == "cyl":
        return BRepPrimAPI_MakeCylinder(ax, *p).Shape()
    if kind == "cone":
        return BRepPrimAPI_MakeCone(ax, *p).Shape()
    if kind == "ball":
        return BRepPrimAPI_MakeSphere(gp_Pnt(*o), p[0]).Shape()
    if kind == "torus":
        return BRepPrimAPI_MakeTorus(ax, *p).Shape()
    if kind not in cache:
        # Both files hold the same shape; the STEP one is the reference.
        cache[kind] = read_step((fixtures / kind).with_suffix(".stp"))
    move = gp_Trsf()
    move.SetDisplacement(gp_Ax3(), gp_Ax3(gp_Pnt(*o), gp_Dir(*z), gp_Dir(*x)))
    return BRepBuilderAPI_Transform(cache[kind], move, True).Shape()


def area_of(shape):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps

    area = GProp_GProps()
    BRepGProp.SurfaceProperties_s(shape, area, 1e-9)
    return area.Mass()


def areas(shape):
    """OCCT's quadrature misses up to 2% of the area of a trimmed extrusion or
    spline face. It usually converges once the faces are cut into small pieces,
    but not at every piece size, so ours is held to the closest of several."""
    from OCP.ShapeUpgrade import ShapeUpgrade_ShapeDivideArea

    out = [area_of(shape)]
    for size in (20.0, 4.0, 1.0):
        divide = ShapeUpgrade_ShapeDivideArea(shape)
        divide.MaxArea = size
        divide.Perform()
        out.append(area_of(divide.Result()))
    return out


def measure(shape):
    from OCP.BRepGProp import BRepGProp
    from OCP.GProp import GProp_GProps
    from OCP.TopAbs import TopAbs_SOLID
    from OCP.TopExp import TopExp_Explorer

    volume = GProp_GProps()
    BRepGProp.VolumePropertiesGK_s(shape, volume, 1e-9)
    count = 0
    explorer = TopExp_Explorer(shape, TopAbs_SOLID)
    while explorer.More():
        count += 1
        explorer.Next()
    return volume.Mass(), area_of(shape), count


def references(job):
    """OCCT volume, area and solid count after each step of one case."""
    case, steps_wanted, fixtures = job
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from OCP.BRepCheck import BRepCheck_Analyzer

    kinds = {"fuse": BRepAlgoAPI_Fuse, "cut": BRepAlgoAPI_Cut, "common": BRepAlgoAPI_Common}
    seed, _, steps = case
    cache, out = {}, {}
    try:
        current = shape_of(steps[0][1], fixtures, cache)
        for k, (op, spec) in enumerate(steps[1:], 1):
            if k > steps_wanted:
                break
            operation = kinds[op](current, shape_of(spec, fixtures, cache))
            current = operation.Shape()
            valid = BRepCheck_Analyzer(current).IsValid()
            volume, _, count = measure(current)
            out[k] = (volume, areas(current), count, valid)
    except Exception as error:  # noqa: BLE001 - OCCT raises its own types
        out["error"] = str(error)
    return seed, out


# --- deciding who is wrong ---------------------------------------------------


def classifier_of(shape):
    """A point-in-solid test against one operand."""
    from OCP.Bnd import Bnd_Box
    from OCP.BRepBndLib import BRepBndLib
    from OCP.BRepClass3d import BRepClass3d_SolidClassifier
    from OCP.gp import gp_Pnt
    from OCP.TopAbs import TopAbs_IN

    box = Bnd_Box()
    BRepBndLib.Add_s(shape, box)
    bounds = box.Get()
    test = BRepClass3d_SolidClassifier(shape)

    def inside(p):
        if any(p[i] < bounds[i] or p[i] > bounds[i + 3] for i in range(3)):
            return False
        test.Perform(gp_Pnt(*p), 1e-9)
        return test.State() == TopAbs_IN

    return inside, bounds


def stray_faces(shape, truth):
    """How many faces of `shape` have points that are not on the boundary of
    the set the operands define."""
    from OCP.BRepAdaptor import BRepAdaptor_Surface
    from OCP.BRepTopAdaptor import BRepTopAdaptor_FClass2d
    from OCP.gp import gp_Pnt, gp_Pnt2d, gp_Vec
    from OCP.TopAbs import TopAbs_FACE, TopAbs_IN
    from OCP.TopExp import TopExp_Explorer
    from OCP.TopoDS import TopoDS

    explorer, stray = TopExp_Explorer(shape, TopAbs_FACE), 0
    while explorer.More():
        face = TopoDS.Face_s(explorer.Current())
        explorer.Next()
        surface = BRepAdaptor_Surface(face)
        trim = BRepTopAdaptor_FClass2d(face, 1e-9)
        u0, u1 = surface.FirstUParameter(), surface.LastUParameter()
        v0, v1 = surface.FirstVParameter(), surface.LastVParameter()
        bad = 0
        for i in range(7):
            for j in range(7):
                u, v = u0 + (u1 - u0) * (i + 0.43) / 7, v0 + (v1 - v0) * (j + 0.57) / 7
                if trim.Perform(gp_Pnt2d(u, v)) != TopAbs_IN:
                    continue
                q, du, dv = gp_Pnt(), gp_Vec(), gp_Vec()
                surface.D1(u, v, q, du, dv)
                n = du.Crossed(dv)
                if n.Magnitude() < 1e-9:
                    continue
                n.Normalize()
                sides = [truth((q.X() + h * n.X(), q.Y() + h * n.Y(), q.Z() + h * n.Z()))
                         for h in (1e-4, -1e-4)]
                bad += sides[0] == sides[1]
        stray += bad > 1
    return stray


# Disagreements settled by scripts/oracle_rays.py, which computes volume and
# area from the operands alone and shares no code with either engine: the
# (seed, step) and its independent volume and area. Ours matches these to a few
# parts per million and Open CASCADE does not.
PROVEN = {
    # OCCT drops a real 0.03 solid (all its points are inside the set).
    (237, 2): (473.169450, 485.967783),
    # OCCT's area of a trimmed extrusion face is 4e-5 low.
    (246, 2): (305.806921, 336.814422),
    (246, 3): (448.707016, 491.892211),
    # OCCT's volume of a cylinder, ball and box result is off.
    (519, 3): (93.685352, 162.877885),
    (519, 5): (6.543817, 28.588800),
    (519, 6): (6.344115, 27.463934),
}


def proven(seed, step, volume, area, problems):
    """True if the only dispute is with Open CASCADE's numbers and ours agrees
    with the independent ones."""
    if (seed, step) not in PROVEN:
        return False
    if not all(p.startswith(("volume", "solids")) for p in problems.split("; ")):
        return False
    v, a = PROVEN[seed, step]
    return abs(volume - v) < 2e-5 * v and abs(area - a) < 3e-5 * a


def adjudicate(job):
    """True if the disagreement at one step is Open CASCADE's error: every face
    of ours is on the true boundary, and either a face of theirs is not or point
    sampling sides with our volume."""
    case, step, fixtures, path, volume, reference = job
    from OCP.BRepAlgoAPI import BRepAlgoAPI_Common, BRepAlgoAPI_Cut, BRepAlgoAPI_Fuse
    from oracle_general_boolean import read_step

    kinds = {"fuse": BRepAlgoAPI_Fuse, "cut": BRepAlgoAPI_Cut, "common": BRepAlgoAPI_Common}
    _, _, steps = case
    cache = {}
    operands = [classifier_of(shape_of(spec, fixtures, cache)) for _, spec in steps[:step + 1]]

    def truth(p):
        state = operands[0][0](p)
        for (op, _), (inside, _) in zip(steps[1:step + 1], operands[1:]):
            if op == "fuse":
                state = state or inside(p)
            elif op == "cut":
                state = state and not inside(p)
            else:
                state = state and inside(p)
        return state

    if stray_faces(read_step(path), truth):
        return False
    theirs = shape_of(steps[0][1], fixtures, cache)
    for op, spec in steps[1:step + 1]:
        theirs = kinds[op](theirs, shape_of(spec, fixtures, cache)).Shape()
    if stray_faces(theirs, truth):
        return True
    low = [min(o[1][i] for o in operands) for i in range(3)]
    size = [max(o[1][i + 3] for o in operands) - low[i] for i in range(3)]
    rng = random.Random(1)
    samples = 100000
    hits = sum(truth([low[i] + rng.random() * size[i] for i in range(3)]) for _ in range(samples))
    total = size[0] * size[1] * size[2]
    estimate = total * hits / samples
    sigma = total * math.sqrt(max(hits, 1) * (samples - hits)) / samples ** 1.5
    return abs(estimate - volume) < 3 * sigma and abs(estimate - reference) > 5 * sigma


def check_step(path):
    from OCP.BRepCheck import BRepCheck_Analyzer
    from oracle_general_boolean import read_step

    try:
        shape = read_step(path)
    except Exception as error:  # noqa: BLE001
        return str(error)
    volume, _, _ = measure(shape)
    return volume, BRepCheck_Analyzer(shape).IsValid()


# --- running our side --------------------------------------------------------


def build_harness():
    env = dict(os.environ)
    cargo = pathlib.Path(env.get("USERPROFILE", env.get("HOME", ""))) / ".cargo" / "bin"
    env["PATH"] = f"{cargo}{os.pathsep}{env['PATH']}"
    command = ["cargo", "test", "--release", "-p", "occt-rs", "--test", "r09_stress", "--no-run"]
    result = subprocess.run(command, cwd=ROOT, env=env, capture_output=True, text=True)
    found = re.search(r"\((.*r09_stress-[^)]*)\)", result.stderr)
    if result.returncode != 0 or not found:
        sys.exit(result.stderr)
    return ROOT / found.group(1)


def run_batch(binary, cases, work, index, limit):
    """Rows of one batch; a case that hangs or crashes is skipped and noted."""
    pending = list(cases)
    rows = []
    round_ = 0
    while pending:
        listing = work / f"batch{index}-{round_}.txt"
        listing.write_text("".join(case_line(c) + "\n" for c in pending))
        env = dict(os.environ, R09_CASES=str(listing), R09_OUT=str(work / "out"),
                   R09_FIXTURES=str(work / "fixtures"))
        log = work / f"batch{index}-{round_}.log"
        round_ += 1
        with open(log, "w") as sink:
            process = subprocess.Popen(
                [str(binary), "--ignored", "--nocapture", "--exact", "stress_batch"],
                env=env, stdout=sink, stderr=subprocess.STDOUT)
            status = None
            quiet, size = 0.0, -1
            while status is None:
                try:
                    status = process.wait(timeout=1)
                except subprocess.TimeoutExpired:
                    now = log.stat().st_size
                    quiet = quiet + 1 if now == size else 0.0
                    size = now
                    if quiet >= limit:
                        process.kill()
                        status = "HANG"
        lines = [line for line in log.read_text(errors="replace").splitlines()
                 if line.split(" ")[0] in ("BEGIN", "ROW", "BACK", "ERR", "PANIC", "END")]
        rows += lines
        begun = [line.split()[1] for line in lines if line.startswith("BEGIN ")]
        ended = {line.split()[1] for line in lines if line.startswith("END ")}
        if status == 0 and len(ended) == len(pending):
            break
        stuck = next((s for s in begun if s not in ended), None)
        if stuck is None:
            sys.exit(f"harness failed, see {log}")
        kind = "HANG" if status == "HANG" else "CRASH"
        rows.append(f"{kind} {stuck}")
        done = ended | {stuck}
        pending = [c for c in pending if str(c[0]) not in done]
    return rows


def gather(function, jobs, workers, limit):
    """Runs `function` over `jobs` in processes; one that takes longer than
    `limit` seconds is given up on and yields None."""
    pool = multiprocessing.Pool(workers, maxtasksperchild=20)
    pending = [pool.apply_async(function, (job,)) for job in jobs]
    results = []
    for task in pending:
        try:
            results.append(task.get(timeout=limit))
        except Exception:  # noqa: BLE001 - a timeout or an OCCT exception
            results.append(None)
    pool.terminate()
    return results


def relative(a, b):
    return abs(a - b) / max(abs(b), 1e-9)


def reason(message):
    """An error message without the numbers and ids, for counting."""
    message = re.sub(r"Id\(\d+:g\d+\)", "Id", message)
    message = re.sub(r"-?\d+(\.\d+)?(e-?\d+)?", "N", message)
    message = message.replace("unsupported operation: ", "")
    return message.split("general boolean: ")[-1][:150]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seeds", default="0:160")
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--timeout", type=float, default=90, help="seconds without progress")
    parser.add_argument("--compare-only", action="store_true",
                        help="reuse the rows of the last run in --work")
    parser.add_argument("--work", default=str(ROOT / "target" / "r09" / "stress"))
    args = parser.parse_args()
    if ":" in args.seeds:
        seeds = range(*(int(v) for v in args.seeds.split(":")))
    else:
        seeds = [int(v) for v in args.seeds.split(",")]
    work = pathlib.Path(args.work)
    for sub in ("out", "fixtures"):
        (work / sub).mkdir(parents=True, exist_ok=True)
    cases = [make_case(seed) for seed in seeds]
    cases_by_seed = {case[0]: case for case in cases}
    write_fixtures(work / "fixtures")
    if not args.compare_only:
        for old in list(work.glob("batch*")) + list((work / "out").glob("*.stp")):
            old.unlink()
        # A copy, so that rebuilding during a long run is harmless.
        binary = work / f"harness{os.getpid()}.exe"
        shutil.copyfile(build_harness(), binary)
        binary.chmod(0o755)
    if not args.compare_only:
        # Many small batches, so that one slow batch does not leave workers idle.
        size = max(1, min(8, len(cases) // (args.jobs * 4)))
        batches = [cases[i:i + size] for i in range(0, len(cases), size)]
        with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
            rows = [row for result in pool.map(
                lambda b: run_batch(binary, b[1], work, b[0], args.timeout), enumerate(batches))
                for row in result]
        (work / "rows.txt").write_text("\n".join(rows))
    rows = (work / "rows.txt").read_text(errors="replace").splitlines()

    ours, back, errors = collections.defaultdict(dict), {}, {}
    for row in rows:
        kind, seed, *rest = row.split(" ", 8)
        seed = int(seed)
        if kind == "ROW":
            step = int(rest[0])
            note = rest[6] if len(rest) > 6 else ""
            ours[seed][step] = (float(rest[1]), float(rest[2]), int(rest[3]), float(rest[4]),
                                float(rest[5]), note)
        elif kind == "BACK":
            step = int(rest[0])
            back[seed, step] = (float(rest[1]), float(rest[2]), int(rest[3]))
        elif kind in ("ERR", "PANIC"):
            full = row.split(" ", 3)
            errors[seed] = (kind, int(full[2]), full[3])
        elif kind in ("HANG", "CRASH"):
            errors[seed] = (kind, len(ours[seed]) + 1, "")

    jobs = [(c, max(ours[c[0]], default=0), work / "fixtures") for c in cases if ours[c[0]]]
    theirs = dict(r for r in gather(references, jobs, args.jobs, 120) if r is not None)
    files = sorted((work / "out").glob("*.stp"))
    checked = dict(zip((f.stem for f in files), gather(check_step, files, args.jobs, 60)))

    counts = collections.Counter()
    reasons = collections.Counter()
    examples = {}
    wrong, mesh_off, oracle_bad, disputed, theirs_wrong = [], [], [], [], []
    for seed, exchange, steps in cases:
        for step in sorted(ours[seed]):
            volume, area, count, mesh, seconds, note = ours[seed][step]
            reference = theirs.get(seed, {}).get(step)
            if reference is None or not reference[3]:
                counts["oracle unavailable"] += 1
                oracle_bad.append((seed, step, "invalid or failed in OCCT"))
                continue
            v, a, n, _ = reference
            scale = max(abs(v), 1.0)
            candidates, a = a, min(a, key=lambda x: abs(x - area))
            problems = []
            if abs(volume - v) > 1e-5 * scale or relative(area, a) > 1e-5 and abs(area - a) > 1e-6:
                problems.append(f"volume {volume:.9f}/{v:.9f} area {area:.9f}/"
                                + "/".join(f"{x:.9f}" for x in candidates))
            if count != n:
                problems.append(f"solids {count}/{n}")
            if (seed, step) in back:
                bv, ba, bn = back[seed, step]
                if abs(bv - volume) > 1e-6 * scale or relative(ba, area) > 1e-6 or bn != count:
                    problems.append(f"re-read {bv:.9f}/{volume:.9f} solids {bn}/{count}")
            file = checked.get(f"{seed}-{step}")
            if count and f"{seed}-{step}" not in checked and errors.get(seed, (0, 0))[1] != step:
                problems.append("no STEP output")
            elif isinstance(file, str):
                problems.append(f"STEP unreadable {file}")
            elif file and (abs(file[0] - volume) > 2e-4 * scale or not file[1]):
                problems.append(f"STEP in OCCT {file[0]:.9f} valid {file[1]}")
            if count and file is None and f"{seed}-{step}" in checked:
                oracle_bad.append((seed, step, "OCCT timed out reading our STEP"))
            if problems:
                joined = "; ".join(problems)
                if proven(seed, step, volume, area, joined):
                    counts["OCCT wrong"] += 1
                    theirs_wrong.append((seed, step, joined))
                else:
                    disputed.append((seed, step, exchange, joined, volume, v))
            else:
                counts["match"] += 1
            if count and mesh < 0:
                counts["mesh refused"] += 1
                reasons["mesh " + reason(note)] += 1
                examples.setdefault("mesh " + reason(note), (seed, step))
            elif count and relative(mesh, volume) > 0.05 and abs(mesh - volume) > 0.05:
                mesh_off.append((seed, step, mesh, volume))
        if seed in errors:
            kind, step, message = errors[seed]
            counts["error" if kind == "ERR" else kind] += 1
            key = f"{kind} {reason(message)}"
            reasons[key] += 1
            examples.setdefault(key, (seed, step))

    verdicts = gather(adjudicate, [
        (cases_by_seed[seed], step, work / "fixtures", work / "out" / f"{seed}-{step}.stp", mine, ref)
        for seed, step, _, _, mine, ref in disputed], args.jobs, 240)
    for (seed, step, exchange, problems, _, _), verdict in zip(disputed, verdicts):
        if verdict:
            counts["OCCT wrong"] += 1
            theirs_wrong.append((seed, step, problems))
        else:
            counts["WRONG"] += 1
            wrong.append((seed, step, exchange, problems))

    print(f"chains {len(cases)}", dict(counts))
    print("\nexplicit errors and refusals by frequency (first seed, step):")
    for key, number in reasons.most_common():
        print(f"  {number:4d} {examples[key]} {key}")
    print("\nWRONG:")
    for item in wrong[:40]:
        print(" ", *item)
    print("OCCT wrong, ours on the true boundary:", [(s, k) for s, k, _ in theirs_wrong])
    print("mesh volume off by more than 5%:", [(s, k, round(m, 3), round(v, 3)) for s, k, m, v in mesh_off[:12]], len(mesh_off))
    print("OCCT gave no valid reference:", oracle_bad[:12], len(oracle_bad))
    slow = sorted(((r[4], s, k) for s in ours for k, r in ours[s].items()), reverse=True)[:5]
    print("slowest steps (s, seed, step):", slow)
    bad = counts["WRONG"] + counts["PANIC"] + counts["CRASH"]
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
