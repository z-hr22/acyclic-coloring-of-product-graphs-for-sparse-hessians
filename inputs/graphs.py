"""Shared input format. Store G once. The coloring routines construct G o K_m in memory."""

import csv
import gzip
from hashlib import sha256
import os
from pathlib import Path
import tempfile

ROOT = Path(__file__).resolve().parents[1]
COLLECTIONS = ("pglib", "tatva")


def catalog():
    cases = {}
    for collection in COLLECTIONS:
        with (ROOT / "inputs" / collection / "cases.csv").open(
            encoding="utf-8", newline=""
        ) as f:
            for item in csv.DictReader(f):
                case = item["case"]
                if case in cases or not case.replace("_", "").isalnum():
                    raise ValueError(f"Invalid or duplicate case: {case}")
                item.update(collection=collection)
                for key in ("m", "base_vertices", "base_edges"):
                    item[key] = int(item[key])
                cases[case] = item
    if (
        sum(d["collection"] == "pglib" for d in cases.values()) != 66
        or len(cases) != 83
    ):
        raise ValueError("Incomplete input catalogs")
    return cases


def select(items=None, collection=None):
    entries = {
        k: r
        for k, r in catalog().items()
        if not collection or r["collection"] == collection
    }
    if not items:
        return list(entries.values())
    names = [s if s in entries else "case" + s for s in items]
    if len(set(names)) != len(names):
        raise ValueError("A case was selected twice")
    for s, k in zip(items, names):
        if k not in entries:
            raise ValueError(f"Unknown case {s}. Check the input catalogs.")
    return [entries[s] for s in names]


def filename(item):
    return ROOT / "inputs" / item["collection"] / "graphs" / (item["case"] + ".txt.gz")


def header(item):
    return f"{item['case']} {item['base_vertices']} {item['base_edges']} {item['m']}\n".encode(
        "ascii"
    )


def verify(item, raw):
    if not raw.startswith(header(item)) or sha256(raw).hexdigest() != item["graph_id"]:
        raise ValueError(
            f"{item['case']}: different graph or vertex numbering. "
            "Use the supplied graph or rebuild with the documented versions."
        )


def read(item):
    p = filename(item)
    try:
        raw = gzip.decompress(p.read_bytes())
        verify(item, raw)
    except (ValueError, OSError, EOFError) as e:
        raise ValueError(
            f"Invalid graph {p}. Run inputs/{item['collection']}/prepare.py "
            f"--case {item['case']} --rebuild. {e}"
        ) from e
    return raw


def store(item, edges):
    """Check the exact labeled graph before replacing any pre-existing file."""
    raw = header(item) + "".join(f"{u} {v}\n" for u, v in edges).encode("ascii")
    verify(item, raw)
    p = filename(item)
    p.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=p.parent, delete=False) as f:
        tmp = Path(f.name)
    try:
        tmp.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
        os.replace(tmp, p)
    finally:
        tmp.unlink(missing_ok=True)


def prepare(items, rebuild=False, source=None):
    missing = {"pglib": [], "tatva": []}
    for item in items:
        if not rebuild and filename(item).exists():
            read(item)
        else:
            missing[item["collection"]].append(item)
    if missing["pglib"]:
        from .pglib.prepare import generate

        generate(missing["pglib"], source)
    if missing["tatva"]:
        from .tatva.prepare import generate

        generate(missing["tatva"])
    generated = sum(len(rows) for rows in missing.values())
    print(
        f"Graphs ready: {len(items)} ({len(items) - generated} verified and reused, {generated} built).",
        flush=True,
    )


def case_options(cases):
    """Use the same case selection in the editor and at the command line."""
    if cases == "all":
        return ["--all"]
    if isinstance(cases, str):
        cases = [cases]
    if not isinstance(cases, (list, tuple)) or not cases or not all(
        isinstance(s, str) and s and not s.startswith("-") for s in cases
    ):
        raise ValueError('Set CASES to "all" or a list of case IDs.')
    return ["--case", *cases]


def prepare_cli(collection, cases, rebuild, source=None):
    import argparse
    import sys

    p = argparse.ArgumentParser(
        description=f"Check or reconstruct {collection} base graphs."
    )
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--case", nargs="+", metavar="ID")
    group.add_argument("--all", action="store_true")
    p.add_argument(
        "--rebuild",
        action="store_true",
        help="Reconstruct even when cached. Replace only after validation.",
    )
    if collection == "pglib":
        p.add_argument(
            "--source",
            type=Path,
            help="Pinned upstream ZIP for missing graphs or --rebuild",
        )
    try:
        args = sys.argv[1:]
        if not args:
            args = case_options(cases)
            if rebuild:
                args.append("--rebuild")
            if source is not None:
                args.extend(["--source", str(ROOT / source)])
        opts = p.parse_args(args)
        rows = select(opts.case, collection)
        prepare(rows, opts.rebuild, getattr(opts, "source", None))
        print(filename(rows[0]).parent)
    except (ImportError, OSError, RuntimeError, ValueError) as e:
        p.error(str(e))
