"""Run H and P on the selected graphs. Each method gets eight complete runs."""

# Run file (F5). Command-line arguments take precedence.
CASES = ["4601_goc", "A2"]    # Use "all" for all 83 graphs.
METHODS = ["H", "P"]          # Or ["H"] or ["P"].
OUTPUT_DIR = "work/example"   # Relative to the folder containing README.md.
N_JOBS = 1                    # Number of worker processes.

import argparse
import json
import sys
from functools import lru_cache
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
for folder in (HERE.parent, HERE):
    if str(folder) not in sys.path:
        sys.path.insert(0, str(folder))
from inputs.graphs import case_options, catalog, prepare, read, select

PROTOCOL = "id-sl-restart-v1"
BATCHES = tuple(range(8))


@lru_cache(maxsize=2)
def base_input(case):
    """Read the same labeled base graph for either method and all eight batches."""
    import numpy as np

    item = catalog()[case]
    body = read(item).split(b"\n", 1)[1]
    edges = np.fromstring(body, dtype=np.int32, sep=" ").reshape(-1, 2)
    return item["base_vertices"], edges, item["m"]


def method(arm):
    """Load the coloring routines only when an experiment starts."""
    from H import run_H
    from P import run_P

    return {"H": run_H, "P": run_P}[arm]


def run_one(task):
    import numpy as np

    case, arm, b, out = task
    n, edges, m = base_input(case)
    color = method(arm)
    start, finish, attempts = color(n, edges, m, b)
    counts = [len(np.unique(v)) for v in (start, finish)]
    path = out / f"{case}_{b}_{arm}"
    record = {
        "case": case,
        "batch": b,
        "arm": arm,
        "m": m,
        "initial": counts[0],
        "final": counts[1],
        "attempts": attempts,
    }
    np.savez_compressed(path.with_suffix(".npz"), initial=start, final=finish)
    path.with_suffix(".json").write_text(json.dumps(record), encoding="utf-8")
    return case, arm, b


def execute(items, arms, out, jobs):
    import numpy as np

    if out.exists() or out.is_symlink():
        raise ValueError(f"Choose a fresh output directory: {out}")
    out.mkdir(parents=True)
    # The manifest is a completion marker. An interrupted run cannot be extracted.
    cases = {item["case"]: item["graph_id"] for item in items}
    manifest = {"protocol": PROTOCOL, "cases": cases, "arms": arms, "batches": BATCHES}
    # Distribute expensive cases early. All random priorities depend on IDs and
    # the batch seed, never on the worker, processing order, or other results.
    rows = sorted(items, key=lambda x: x["base_edges"] * x["m"] ** 2, reverse=True)
    tasks = [(r["case"], a, b, out) for r in rows for a in arms for b in BATCHES]
    print(
        f"Running {len(tasks)} trials. The first call compiles the coloring routines.",
        flush=True,
    )
    if jobs == 1:
        for i, task in enumerate(tasks, 1):
            report(i, len(tasks), run_one(task))
    else:
        # Populate the compiled cache once before workers start.
        warmup = method(arms[0])
        warmup(2, np.array([[0, 1]], dtype=np.int32), 2, 0)
        with get_context("spawn").Pool(min(jobs, len(tasks))) as pool:
            for i, result in enumerate(pool.imap_unordered(run_one, tasks), 1):
                report(i, len(tasks), result)
    (out / "batches.json").write_text(
        json.dumps(manifest, indent=2) + "\n", encoding="utf-8"
    )
    print(f"Complete: {len(tasks)} runs saved in {out}")


def report(i, total, result):
    if i % 16 == 0 or i == total:
        print(
            f"{i}/{total} completed. Latest: {result[0]} {result[1]} batch {result[2]}",
            flush=True,
        )


def main(
    arms="PH", description=__doc__, *, cases=CASES, output_dir=OUTPUT_DIR, jobs=N_JOBS
):
    parser = argparse.ArgumentParser(description=description)
    sel = parser.add_mutually_exclusive_group(required=True)
    sel.add_argument(
        "--case", nargs="+", metavar="ID", help="One or more IDs, e.g. 4601_goc A2"
    )
    sel.add_argument("--all", action="store_true", help="All 83 graphs")
    sel.add_argument(
        "--collection", choices=["pglib", "tatva"], help="One entire collection"
    )
    parser.add_argument(
        "--jobs", type=int, default=1, help="Independent worker processes (default 1)"
    )
    parser.add_argument(
        "--out",
        type=Path,
        required=True,
        help="A new directory for run logs and color vectors",
    )
    parser.add_argument(
        "--source",
        type=Path,
        help="Local upstream ZIP if a PGLib graph needs rebuilding",
    )
    options = sys.argv[1:]
    direct = not options
    if direct:
        from summarize import fresh_output, main as summarize_runs

        try:
            options = case_options(cases)
            folder = fresh_output(output_dir)
        except ValueError as e:
            parser.error(str(e))
        if arms == "PH":
            if METHODS not in (["H"], ["P"], ["H", "P"], ["P", "H"]):
                parser.error('Set METHODS to ["H"], ["P"] or ["H", "P"].')
            arms = "".join(a for a in "PH" if a in METHODS)
        options += ["--out", str(folder / "raw"), "--jobs", str(jobs)]
    args = parser.parse_args(options)
    if not __debug__:
        parser.error("Run without -O, -OO or PYTHONOPTIMIZE.")
    if args.jobs < 1 or args.out.exists() or args.out.is_symlink():
        parser.error("Use a positive worker count and a new output directory.")
    try:
        rows = select(args.case, args.collection)
        prepare(rows, source=args.source)
        execute(rows, arms, args.out, args.jobs)
        if direct:
            status = summarize_runs(
                ["--raw", str(args.out), "--out", str(folder / "summary")],
                compact=True,
            )
            if status:
                raise SystemExit(status)
    except (OSError, RuntimeError, ValueError, ImportError) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
