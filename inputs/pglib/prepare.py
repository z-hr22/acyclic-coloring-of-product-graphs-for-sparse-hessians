"""Regenerate the 66 power-grid graphs from one pinned PGLib-OPF release."""

# Run file (F5). Command-line arguments take precedence.
CASES = "all"       # Or a list, e.g. ["4601_goc"]
REBUILD = False     # Reuse verified files and build only missing graphs.
SOURCE = None       # Optional path to the pinned PGLib-OPF ZIP.

import os
from pathlib import Path
import re
import shutil
import sys
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
from zipfile import BadZipFile, ZipFile

if __name__ == "__main__":
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from inputs.graphs import ROOT, prepare_cli, store

COMMIT = "dc6be4b2f85ca0e776952ec22cbd4c22396ea5a3"
URL = "https://codeload.github.com/power-grid-lib/pglib-opf/zip/" + COMMIT
PREFIX = "pglib-opf-" + COMMIT + "/"
CACHE = ROOT / "work" / "sources" / "pglib-v23.07.zip"


def check_archive(archive, items):
    try:
        with ZipFile(archive) as z:
            if z.comment != COMMIT.encode():
                raise ValueError(f"Expected the GitHub archive for {COMMIT}.")
            for item in items:
                name = "pglib_opf_" + item["case"] + ".m"
                if item["input"] != name or PREFIX + name not in z.namelist():
                    raise ValueError(f"Missing top-level case: {name}.")
    except BadZipFile as e:
        raise ValueError(f"Invalid ZIP {archive}. See inputs/pglib/README.md.") from e


def archive_path(items, source):
    if source is not None or CACHE.exists():
        archive = source if source is not None else CACHE
        check_archive(archive, items)
        return archive
    CACHE.parent.mkdir(exist_ok=True, parents=True)
    print(f"Downloading PGLib-OPF v23.07 from {URL}", flush=True)
    with NamedTemporaryFile(dir=CACHE.parent, delete=False) as f:
        tmp = Path(f.name)
    try:
        with urlopen(URL, timeout=120) as response, tmp.open("wb") as out:
            shutil.copyfileobj(response, out)
        check_archive(tmp, items)
        os.replace(tmp, CACHE)
    except OSError as e:
        raise RuntimeError(f"{e}. Download {URL} and pass --source PATH_TO_ZIP.") from e
    finally:
        tmp.unlink(missing_ok=True)
    return CACHE


def matrix(text, name):
    match = re.search(r"mpc\." + name + r"\s*=\s*\[(.*?)\];", text, re.S)
    if not match:
        raise ValueError("Missing MATPOWER matrix " + name)
    return [r.split() for r in match[1].split(";") if r.strip()]


def generate(items, source):
    with ZipFile(archive_path(items, source)) as z:
        for item in items:
            text = re.sub(
                r"%[^\n]*",
                "",
                z.read(PREFIX + item["input"]).decode("utf-8", errors="replace"),
            )
            buses = [int(row[0]) for row in matrix(text, "bus")]
            index = {bus: i for i, bus in enumerate(buses)}
            if len(index) != len(buses) or len(buses) != item["base_vertices"]:
                raise ValueError("Unexpected bus IDs for " + item["case"])
            edges = set()
            for row in matrix(text, "branch"):
                u, v = index[int(row[0])], index[int(row[1])]
                if int(row[10]) and u != v:
                    edges.add((min(u, v), max(u, v)))
            store(item, sorted(edges))
            print("Built", item["case"], flush=True)


if __name__ == "__main__":
    prepare_cli("pglib", CASES, REBUILD, SOURCE)
