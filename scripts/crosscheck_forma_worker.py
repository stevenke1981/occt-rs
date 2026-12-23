"""Cross-check `occt-forma` against Forma 3D's own Open CASCADE workers.

Every case is one request (`job.json` or `model.json` plus input files). Both
programs answer it the way Forma starts them; the answers are read back with
Open CASCADE and compared: response fields, exact volume, area, bounding box,
solid and face counts, validity and mesh volume. Invalid requests must be
refused by both. Test oracle only (needs the OCP package).

    python scripts/crosscheck_forma_worker.py --forma-src <Forma checkout>
    python scripts/crosscheck_forma_worker.py --only precision/ --verbose

The Forma sources are only read: they are copied to target/forma_crosscheck and
run from there.
"""
import argparse
import json
import shutil
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from forma_cases.common import Outcome, compare  # noqa: E402
from forma_cases import exchange_cases, gap_cases, model_cases, precision_cases, shell_cases  # noqa: E402

WORKERS = {
    "cad.py": "src/cad.py",
    "cad_enclosure.py": "src/cad_enclosure.py",
    "cad_intersection.py": "src/cad_intersection.py",
    "worker.py": "img2cad/crates/ipm-codegen/src/worker.py",
}
MODULES = (exchange_cases, precision_cases, gap_cases, shell_cases, model_cases)


def run_worker(program, case, directory, timeout):
    shutil.rmtree(directory, ignore_errors=True)
    directory.mkdir(parents=True)
    for name, data in case.files.items():
        (directory / name).write_bytes(data)
    if case.model:
        (directory / "model.json").write_text(json.dumps(case.job), encoding="utf8")
        script, args = "worker.py", ["worker.py", case.model]
    else:
        (directory / "job.json").write_text(json.dumps(case.job), encoding="utf8")
        script, args = "cad.py", ["cad.py"]
    if program[0].endswith(("python.exe", "python")):
        workers = directory.parent.parent.parent / "worker"
        for name in {script, "cad_enclosure.py", "cad_intersection.py"}:
            shutil.copy(workers / name, directory / name)
    flags = ["-I"] if case.model else ["-I", "-B"]
    if program[0].endswith(("python.exe", "python")):
        args = [str(ROOT / "scripts" / "forma_cases" / "bootstrap.py"), *args]
    start = time.perf_counter()
    try:
        done = subprocess.run([*program, *flags, *args], cwd=directory, timeout=timeout,
                              stdout=subprocess.DEVNULL, stderr=subprocess.PIPE)
        code, stderr = done.returncode, done.stderr.decode("utf8", "replace")
    except subprocess.TimeoutExpired:
        code, stderr = None, "timeout"
    seconds = time.perf_counter() - start
    error = None
    if (directory / "error.txt").exists():
        error = (directory / "error.txt").read_text(encoding="utf8")
    elif code != 0:
        lines = [line for line in stderr.splitlines() if line.strip()]
        error = lines[-1] if lines else f"exit {code}"
    return Outcome(directory, code, error, seconds)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--forma-src", help="Forma checkout holding src/cad.py")
    parser.add_argument("--forma-bin", help="occt-forma executable")
    parser.add_argument("--only", default="", help="case name prefix")
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--jobs", type=int, default=6, help="cases run at the same time")
    parser.add_argument("--verbose", action="store_true")
    parser.add_argument("--report", help="write a JSON summary here")
    options = parser.parse_args()

    base = ROOT / "target" / "forma_crosscheck"
    workers = base / "worker"
    workers.mkdir(parents=True, exist_ok=True)
    if options.forma_src:
        for name, source in WORKERS.items():
            shutil.copy(Path(options.forma_src) / source, workers / name)
    if not (workers / "cad.py").exists():
        sys.exit("pass --forma-src once to copy the Forma workers")
    binary = options.forma_bin
    if not binary:
        name = "occt-forma.exe" if sys.platform == "win32" else "occt-forma"
        binary = str(ROOT / "target" / "release" / name)
        subprocess.run(["cargo", "build", "--release", "-p", "occt-rs", "--bin", "occt-forma"],
                       cwd=ROOT, check=True)

    cases = [case for module in MODULES for case in module.cases()
             if case.name.startswith(options.only)]
    rows, failed = [], []

    def answers(case):
        directory = base / "cases" / case.name.replace("/", "_")
        return (run_worker([sys.executable], case, directory / "ocp", options.timeout),
                run_worker([binary], case, directory / "ours", options.timeout))

    # The workers are separate processes; the comparison stays on this thread.
    with ThreadPoolExecutor(options.jobs) as pool:
        answered = list(pool.map(answers, cases))
    for case, (ocp, ours) in zip(cases, answered):
        status, notes = compare(case, ocp, ours)
        rows.append({"case": case.name, "status": status, "notes": notes,
                     "ocp_s": round(ocp.seconds, 3), "ours_s": round(ours.seconds, 3)})
        if status == "FAIL":
            failed.append(case.name)
        print(f"{status:8} {case.name:44} OCP {ocp.seconds:6.2f}s ours {ours.seconds:6.2f}s")
        if options.verbose or status != "same":
            for note in notes:
                print(f"           {note}")
    counts = {}
    for row in rows:
        counts[row["status"]] = counts.get(row["status"], 0) + 1
    print(f"{len(rows)} cases: " + ", ".join(f"{v} {k}" for k, v in sorted(counts.items())))
    if options.report:
        Path(options.report).write_text(json.dumps(rows, indent=1, ensure_ascii=False), encoding="utf8")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
