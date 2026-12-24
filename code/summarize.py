"""Compute Tables 5.1–5.3 from the archived counts or from new runs.

By default, read results/runs.csv with the standard library. Use --raw to
validate new colorings and count their colors, or --runs for existing CSVs.
"""

# Run file (F5). Command-line arguments take precedence.
RAW_DIRS = []   # [] uses the archive. For new runs use e.g. ["work/H/raw", "work/P/raw"].
OUTPUT_DIR = "work/recalculated"

import argparse
import csv
import json
import sys
from fractions import Fraction
from pathlib import Path
from textwrap import fill
from zipfile import BadZipFile

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))
ARCHIVE = HERE.parent / "results" / "runs.csv"
RUN_FIELDS = ("dataset", "case", "arm", "batch", "initial_q", "final_q", "m")
COLUMNS = ("P-1", "H-1", "P-2", "H-2")
STAGES = ("Initialization", "Initialization and color reduction")
METRICS = ("mean_reduction_pct", "P_fewer", "equal", "P_more")
HEADERS = {
    1: ("dataset", "cases", "stage") + METRICS,
    2: ("case",) + COLUMNS,
    3: ("graph", "description", "m") + COLUMNS,
}
BATCHES = tuple(range(8))
PER_CASE = 2 * len(BATCHES)
COLLECTIONS = {"PGLib": (2, 66), "Tatva": (3, 17)}


def unique(pairs):
    d = {}
    for k, v in pairs:
        if k in d:
            raise ValueError(f"Duplicate JSON key {k}")
        d[k] = v
    return d


def read_json(path):
    result = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    if not isinstance(result, dict):
        raise ValueError(f"{path}: expected object")
    return result


def inventory(folders, entries):
    """Accept exactly the runs promised by each manifest, with no overlaps."""
    from run import PROTOCOL

    inventory = {}
    for folder in folders:
        manifest = read_json(folder / "batches.json")
        if (
            manifest.get("protocol") != PROTOCOL
            or manifest.get("batches") != list(BATCHES)
            or manifest.get("arms") not in ("P", "H", "PH")
            or not isinstance(manifest.get("cases"), dict)
            or not manifest["cases"]
        ):
            raise ValueError(f"{folder}: invalid run manifest")
        expected = {"batches.json"}
        for case, fingerprint in manifest["cases"].items():
            if case not in entries or entries[case]["graph_id"] != fingerprint:
                raise ValueError(f"{folder}: unknown input for {case}")
            for arm in manifest["arms"]:
                key = case, arm
                if key in inventory:
                    raise ValueError(f"Duplicate batches for {case}, {arm}")
                inventory[key] = folder
                for b in BATCHES:
                    for suffix in ("json", "npz"):
                        expected.add(f"{case}_{b}_{arm}.{suffix}")
        found = {
            p.name for p in folder.iterdir() if p.suffix.lower() in (".json", ".npz")
        }
        if found != expected:
            raise ValueError(
                f"{folder}: missing or unexpected run files: {sorted(found ^ expected)[:3]}"
            )
    return inventory


def extract(folders):
    """Validate complete run directories and return one row per graph, method and batch."""
    import numpy as np

    sys.path.insert(0, str(HERE.parent))
    from inputs.graphs import catalog
    from validation import count, trace, variable_edges

    entries = catalog()
    inputs = inventory(folders, entries)
    rows = []

    def sort_key(case):
        if case.startswith("case"):
            return (
                0,
                int("".join(d for d in case[4:].split("_")[0] if d.isdigit())),
                case,
            )
        return (1, 0, case)

    for case in sorted({k[0] for k in inputs}, key=sort_key):
        meta = entries[case]
        collection = {"pglib": "PGLib", "tatva": "Tatva"}[meta["collection"]]
        m = meta["m"]
        n = meta["base_vertices"] * m
        edges = variable_edges(meta)
        for arm in "PH":
            if (case, arm) not in inputs:
                continue
            for b in BATCHES:
                path = inputs[case, arm] / f"{case}_{b}_{arm}"
                try:
                    row = read_json(path.with_suffix(".json"))
                    if (row["case"], row["arm"], row["batch"], row["m"]) != (
                        case,
                        arm,
                        b,
                        m,
                    ) or any(
                        type(row[k]) is not int
                        for k in ("m", "batch", "initial", "final")
                    ):
                        raise ValueError("Mismatched run ID, batch or data type")
                    trace(row, row["attempts"], n, m, arm)
                    values = []
                    with np.load(
                        path.with_suffix(".npz"), allow_pickle=False
                    ) as vectors:
                        if sorted(vectors.files) != ["final", "initial"]:
                            raise ValueError("Expected two endpoint vectors")
                        for stage in ("initial", "final"):
                            if not 0 < row[stage] <= n:
                                raise ValueError("Invalid color count")
                            actual = count(vectors[stage], n, m, arm, edges)
                            if actual != row[stage]:
                                raise ValueError(
                                    f"{stage} count disagrees with saved labels"
                                )
                            values.append(actual)
                    rows.append([collection, case, arm, b, *values, m])
                except (
                    ValueError,
                    KeyError,
                    OSError,
                    TypeError,
                    IndexError,
                    EOFError,
                    BadZipFile,
                ) as e:
                    raise ValueError(f"{path}: {e}") from e
    return rows


def rows(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if not reader.fieldnames or sorted(reader.fieldnames) != sorted(fields):
            raise ValueError(f"{path}: expected columns {', '.join(fields)}")
        for row in reader:
            if None in row or not all(row.values()):
                raise ValueError(f"{path}:{reader.line_num}: malformed or empty field")
            yield row


def references():
    """The paper drops the 'case' prefix from PGLib identifiers."""
    folder = HERE.parent / "results"
    graphs = {name: {} for name in COLLECTIONS}
    for name, (number, size) in COLLECTIONS.items():
        for row in rows(folder / f"table_5_{number}.csv", HEADERS[number]):
            case = "case" + row["case"] if number == 2 else row["graph"]
            m = 2 if number == 2 else int(row["m"])
            if case in graphs[name] or m not in (2, 3):
                raise ValueError(f"Table 5.{number}: invalid or duplicate case {case}")
            graphs[name][case] = (
                m,
                row.get("description"),
                tuple(Fraction(row[c]) for c in COLUMNS),
            )
        if len(graphs[name]) != size:
            raise ValueError(f"Table 5.{number}: expected {size} cases")

    summary = {}
    for row in rows(folder / "table_5_1.csv", HEADERS[1]):
        name, stage = row["dataset"], row["stage"]
        if (
            name not in graphs
            or int(row["cases"]) != len(graphs[name])
            or stage not in STAGES
            or (name, stage) in summary
        ):
            raise ValueError(f"Table 5.1: invalid or duplicate row for {name}, {stage}")
        summary[name, stage] = tuple(Fraction(row[c]) for c in METRICS)
    if len(summary) != len(COLLECTIONS) * len(STAGES):
        raise ValueError("Table 5.1: incomplete reference")
    return graphs, summary


def csv_records(paths):
    for path in paths:
        count = 0
        for row in rows(path, RUN_FIELDS):
            count += 1
            yield row
        if not count:
            raise ValueError(f"{path}: no run records")


def group_runs(observations, graphs):
    """Check the same eight-batch rule for new vectors and archived counts."""
    runs = {name: {} for name in graphs}
    for row in observations:
        name, case, arm = row["dataset"], row["case"], row["arm"]
        batch, initial, final, m = (int(row[c]) for c in RUN_FIELDS[3:])
        label = f"{name}/{case}, {arm}, batch {batch}"
        if case not in graphs.get(name, {}) or m != graphs[name][case][0]:
            raise ValueError(f"{label}: unknown graph or wrong block size")
        if arm not in ("P", "H") or batch not in BATCHES:
            raise ValueError(f"{label}: expected P or H and batch 0–7")
        if not 0 < final <= initial or (arm == "P" and (initial % m or final % m)):
            raise ValueError(f"{label}: invalid color counts {initial}, {final}")
        group = runs[name].setdefault(case, {"P": {}, "H": {}})[arm]
        if batch in group:
            raise ValueError(f"{label}: duplicate run")
        group[batch] = initial, final
    for name, groups in runs.items():
        for case, group in groups.items():
            for arm, records in group.items():
                if records and len(records) != len(BATCHES):
                    missing = ", ".join(str(i) for i in BATCHES if i not in records)
                    raise ValueError(f"{name}/{case}, {arm}: missing batches {missing}")
    return runs


def compare(label, fields, actual, expected, differences):
    for field, observed, printed in zip(fields, actual, expected):
        if observed is not None and observed != printed:
            differences.append(
                f"{label} {field}: calculated {float(observed):g}, "
                f"paper {float(printed):g}"
            )


def case_means(group):
    # A column is comparable only after all eight runs of its method.
    return tuple(
        Fraction(sum(pair[stage] for pair in method.values()), len(BATCHES))
        if len(method) == len(BATCHES)
        else None
        for stage in (0, 1)
        for method in (group["P"], group["H"])
    )


def summarize(means, offset):
    # Give every graph equal weight, retaining ties and negative reductions.
    rates = [100 * (1 - row[offset] / row[offset + 1]) for row in means]
    return (
        round(sum(rates) / len(rates), 2),
        sum(r > 0 for r in rates),
        rates.count(0),
        sum(r < 0 for r in rates),
    )


def report(name, cases, groups, summary, differences, tables, compact=False):
    number, size = COLLECTIONS[name]
    count = sum(len(arm) for group in groups.values() for arm in group.values())
    if compact:
        if not groups:
            return 0
        print(f"\n{name}: {count} runs")
    else:
        print(f"\n{name}: {count}/{size * PER_CASE} runs")
    if not groups:
        print(
            f"No runs supplied. Skipping Table 5.{number} and the {name} rows of Table 5.1."
        )
        return 0
    print(f"Table 5.{number}    Mean color counts over eight runs per method")
    print(
        f"{'Case' if number == 2 else 'Graph':<20}{'m' if number == 3 else '':>3}"
        + "".join(f"{c:>10}" for c in COLUMNS)
    )
    complete = []
    compared = 0
    for case, (m, description, expected) in cases.items():
        if case not in groups:
            continue
        group = groups[case]
        means = case_means(group)
        label = case.removeprefix("case")
        cells = [
            "--" if v is None else f"{float(v):.3f}".rstrip("0").rstrip(".")
            for v in means
        ]
        print(
            f"{label:<20}{m if number == 3 else '':>3}"
            + "".join(f"{c:>10}" for c in cells)
        )
        compare(f"Table 5.{number} {label}", COLUMNS, means, expected, differences)
        compared += sum(v is not None for v in means)
        if None not in means:
            complete.append(means)
            # Only the case label, description and m come from the paper.
            fields = [label] if number == 2 else [label, description, m]
            tables[number].append(fields + cells)
        elif not compact:
            for arm, records in group.items():
                if not records:
                    print(f"  {arm}: no runs supplied. Skipping the paired row.")

    absent = [case for case in cases if case not in groups]
    if absent and not compact:
        print(
            fill(
                "Missing cases: " + ", ".join(absent), width=88, subsequent_indent="  "
            )
        )
    if not compact:
        print(f"Table 5.{number}: compared {compared}/{size * 4} color counts.")
    if len(complete) != size:
        if not compact:
            print(f"Table 5.1 skipped for {name}: {len(complete)}/{size} complete cases.")
    else:
        print(f"Table 5.1    {name}    Mean relative reduction in color count")
        print(f"{'Stage':<38}{'Mean (%)':>10}{'P fewer':>10}{'Equal':>8}{'P more':>9}")
        for i, stage in enumerate(STAGES):
            values = summarize(complete, 2 * i)
            mean, fewer, equal, more = values
            print(f"{stage:<38}{float(mean):>10.2f}{fewer:>10}{equal:>8}{more:>9}")
            tables[1].append(
                [name, size, stage, f"{float(mean):.2f}", fewer, equal, more]
            )
            compare(
                f"Table 5.1 {name} {stage}",
                METRICS,
                values,
                summary[name, stage],
                differences,
            )
    return count


def write_output(directory, source, tables, counts, extracted):
    """Create only the tables with complete rows and describe their coverage."""
    directory.mkdir(parents=True, exist_ok=False)

    def save(filename, header, data):
        with (directory / filename).open("x", encoding="utf-8", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(data)
        print(f"  {filename}: {len(data)} data rows")

    print(f"\nOutput: {directory}")
    if extracted is not None:
        save("runs.csv", RUN_FIELDS, extracted)
    for number, data in tables.items():
        if data:
            save(f"table_5_{number}.csv", HEADERS[number], data)

    coverage = []
    for name, (number, size) in COLLECTIONS.items():
        complete = len(tables[number])
        summary_rows = sum(row[0] == name for row in tables[1])
        coverage.append(
            [
                source,
                name,
                counts[name],
                size * PER_CASE,
                complete,
                size,
                summary_rows,
                complete if number == 2 else 0,
                complete if number == 3 else 0,
            ]
        )
    save(
        "coverage.csv",
        [
            "source",
            "dataset",
            "runs",
            "required_runs",
            "complete_cases",
            "required_cases",
            "table_5_1_rows",
            "table_5_2_rows",
            "table_5_3_rows",
        ],
        coverage,
    )


def fresh_output(name):
    """Keep earlier runs when the same file is run again from an editor."""
    if not name or Path(name).name in ("", ".."):
        raise ValueError("Set OUTPUT_DIR to a folder name.")
    base = HERE.parent / name
    if base.resolve().is_relative_to(ARCHIVE.parent.resolve()):
        raise ValueError("Choose an OUTPUT_DIR outside the archived results folder.")
    candidate = base
    number = 1
    while candidate.exists() or candidate.is_symlink():
        number += 1
        candidate = base.with_name(f"{base.name}_{number}")
    return candidate


def main(argv=None, *, compact=False):
    parser = argparse.ArgumentParser(description=__doc__)
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument(
        "--raw",
        type=Path,
        nargs="+",
        action="extend",
        metavar="DIR",
        help="read completed run directories and check the color vectors and logs",
    )
    inputs.add_argument(
        "--runs",
        type=Path,
        nargs="+",
        action="extend",
        metavar="FILE",
        help="use only these run CSVs instead of results/runs.csv",
    )
    parser.add_argument(
        "--out",
        type=Path,
        metavar="DIR",
        help="save tables, coverage.csv and (with --raw) runs.csv in a new directory",
    )
    if argv is None:
        argv = sys.argv[1:]
        if not argv:
            compact = True
            argv = ["--out", str(fresh_output(OUTPUT_DIR))]
            if RAW_DIRS:
                folders = [RAW_DIRS] if isinstance(RAW_DIRS, str) else RAW_DIRS
                argv.extend(["--raw", *(str(HERE.parent / d) for d in folders)])
    args = parser.parse_args(argv)
    if args.out is not None and (args.out.exists() or args.out.is_symlink()):
        parser.error(f"{args.out} already exists. Choose a new output directory.")
    graphs, summary = references()
    extracted = None
    if args.raw:
        source = "new colorings (--raw)"
        extracted = extract(args.raw)
        print(f"Checked {2 * len(extracted)} colorings from {len(extracted)} runs.")
        observations = (dict(zip(RUN_FIELDS, row, strict=True)) for row in extracted)
        runs = group_runs(observations, graphs)
    else:
        paths = args.runs or [ARCHIVE]
        use_archive = any(p.resolve() == ARCHIVE.resolve() for p in paths)
        if len(paths) > 1 and use_archive:
            parser.error("Do not combine results/runs.csv with other run files.")
        source = "archived results/runs.csv" if use_archive else "explicit --runs"
        runs = group_runs(csv_records(paths), graphs)
        if use_archive:
            for name, cases in graphs.items():
                for case in cases:
                    for arm in ("P", "H"):
                        if not runs[name].get(case, {}).get(arm):
                            raise ValueError(
                                f"Incomplete archive: missing {name}/{case}, {arm}"
                            )
    print("Input:", source)
    differences = []
    tables = {number: [] for number in HEADERS}
    counts = {
        name: report(name, graphs[name], runs[name], summary, differences, tables, compact)
        for name in COLLECTIONS
    }
    if differences:
        print("\nDifferences from the paper. No CSV files written.", file=sys.stderr)
        print(*differences, sep="\n", file=sys.stderr)
        return 1
    if sum(counts.values()) < sum(len(cases) for cases in graphs.values()) * PER_CASE:
        if compact:
            print("\nOnly the selected cases and methods are shown.")
        else:
            print("\nPartial coverage. Only supplied graph-method pairs were used.")
    if args.out is not None:
        write_output(args.out, source, tables, counts, extracted)
    print("\nAll comparable values match the paper.")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (
        ImportError,
        OSError,
        ValueError,
        EOFError,
        csv.Error,
        ZeroDivisionError,
    ) as error:
        print(f"Error: {error}", file=sys.stderr)
        sys.exit(2)
