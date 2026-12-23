#!/usr/bin/env python3
"""Run analyses offline, optionally rebuilding the figures."""
import argparse
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from pathlib import Path
from time import monotonic

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ENV = dict(
    os.environ,
    PYTHONUTF8="1",
    PYTHONIOENCODING="utf-8",
    PYTHONDONTWRITEBYTECODE="1",
    MPLBACKEND="Agg",
    PYTHONHASHSEED="0",
    OPENBLAS_NUM_THREADS="1",
    OMP_NUM_THREADS="1",
    MKL_NUM_THREADS="1",
)
# Each entry lists the analyses that must finish first.
DEPS = {
    4: {1, 3},
    12: {2},
    13: {1, 3, 4, 9},
    16: {13},
    22: {4},
    28: {9},
    29: {4},
    32: {31},
    35: {27},
    39: {13},
    40: {13},
    41: {13},
    42: {13},
    43: {13},
    45: {14},
    46: {36},
    48: {27, 35},
    53: {4},
    58: {19, 34, 44},
    60: {56},
    64: {13, 43},
    65: {57, 58, 60, 62, 63},
    66: {13, 27, 55},
    67: {4},
}


def run(path):
    start = monotonic()
    p = subprocess.run(
        [sys.executable, path.name],
        cwd=path.parent,
        env=ENV,
        capture_output=True,
        encoding="utf-8",
        errors="replace",
    )
    status = "FAIL" if p.returncode else "OK"
    print(f"{status:4}  {path.name:44}  {monotonic() - start:6.1f} s", file=sys.stderr, flush=True)
    if p.returncode:
        raise RuntimeError(f"{path.name} (exit {p.returncode})\n{(p.stdout + p.stderr)[-2400:]}")
    if p.stderr:
        print(p.stderr.rstrip(), file=sys.stderr)


def analyse(jobs):
    paths = sorted(HERE.glob("[0-9][0-9]_*.py"))
    pending = {int(p.name[:2]): p for p in paths}
    if len(pending) != len(paths):
        raise ValueError("Duplicate analysis number")
    final = pending.pop(99)
    done, running = set(), {}
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        while pending or running:
            ready = [i for i in pending if DEPS.get(i, set()) <= done]
            for i in ready[: jobs - len(running)]:
                running[pool.submit(run, pending.pop(i))] = i
            if not running:
                raise ValueError(f"Unresolved dependencies: {sorted(pending)}")
            for task in wait(running, return_when=FIRST_COMPLETED).done:
                task.result()
                done.add(running.pop(task))
    run(final)
    return len(paths)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="parallel processes")
    parser.add_argument("--figures", action="store_true", help="regenerate figures")
    options = parser.parse_args()
    if options.jobs < 1:
        parser.error("--jobs must be positive")
    (ROOT / "results").mkdir(exist_ok=True)
    start = monotonic()
    n_analyses = analyse(options.jobs)
    n_plots = 0
    if options.figures:
        for path in sorted((ROOT / "figures").glob("*.py")):
            if path.name != "figure_tools.py":
                run(path)
                n_plots += 1
    print(f"analyses={n_analyses}  figure_scripts={n_plots}  elapsed_s={monotonic() - start:.1f}")
