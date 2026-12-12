"""Reproduce the tables with a single offline command."""
import argparse
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MODULES = ("poisk", "abground", "probes", "traces")


def read(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def overview(base):
    """Link each plotted point to a named data slice and a replicate definition."""
    rows = []

    def add(panel, model, family, metric, value, sd, unit):
        rows.append([panel, model, family, metric, value, sd, unit if sd else ""])

    for row in read(base / "poisk/metrics.csv"):
        for panel, key, group in [("B", "top1_pct", "seed"), ("C", "rho", "prompt")]:
            add(panel, row["model"], row["family"], key, row[key], row[key + "_sd"], group)

    families = {r[1]: r[2] for r in rows}
    for row in read(base / "abground/metrics.csv"):
        panel = {"selection_top1_pct": "D", "il7ra_pr_auc_pct": "E"}.get(row["metric"])
        if panel:
            add(panel, row["model"], families.get(row["model"], "PFM"),
                row["metric"], row["mean"], row["sd"], "prompt")

    for row in read(base / "probes/metrics.csv"):
        add(row["panel"], row["model"], "LLM", row["metric"], row["mean"], row["sd"], "prompt")

    llms = {name for name, family in families.items() if family == "LLM"}
    if len(llms) != 12:
        raise ValueError("Expected the twelve language models from the paper")
    for panel in "BCDEFGHI":
        present = [r[1] for r in rows if r[0] == panel and r[2] == "LLM"]
        if set(present) != llms or len(present) != len(llms):
            raise ValueError(f"Check Figure 1{panel} model labels: {sorted(llms ^ set(present))}")

    # Panel A gives equal weight to eight task ranks. Undefined rho ties for last.
    names = sorted(llms)
    tasks = {name: [] for name in names}
    for panel in "BCDEFGHI":
        values = {r[1]: round(float(r[4]), 10) if r[4] else -math.inf
                  for r in rows if r[0] == panel and r[2] == "LLM"}
        for name, value in values.items():
            better = sum(v > value for v in values.values())
            tied = sum(v == value for v in values.values())
            tasks[name].append(1 + better + (tied - 1) / 2)
    with (base / "rank.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["model", *"BCDEFGHI", "mean_rank"])
        for name in sorted(names, key=lambda x: sum(tasks[x])):
            writer.writerow([name, *tasks[name], sum(tasks[name]) / 8])

    with (base / "overview.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["panel", "model", "family", "metric", "estimate", "sd", "variation_across"])
        writer.writerows(sorted(rows))
    return rows


def equivalent(a, b):
    if a == b:
        return True
    try:
        return math.isclose(float(a), float(b), abs_tol=1e-7, rel_tol=1e-9)
    except ValueError:
        return False


def compare(path, ref):
    if path.read_bytes() == ref.read_bytes():
        return
    if path.suffix != ".csv":
        raise ValueError(f"Content mismatch in {ref.name}")
    with path.open(newline="", encoding="utf-8") as a, ref.open(newline="", encoding="utf-8") as b:
        for index, (x, y) in enumerate(zip(csv.reader(a), csv.reader(b), strict=True), 1):
            if len(x) != len(y) or not all(equivalent(i, j) for i, j in zip(x, y)):
                raise ValueError(f"{ref.name}, row {index} differs from the reference")


def reproduce(base):
    for name in MODULES:
        subprocess.run([sys.executable, "-m", "baground." + name, "--out", str(base / name)],
                       cwd=ROOT, check=True)
    rows = overview(base)
    expected = ROOT / "results"
    files = lambda p: {f.relative_to(p) for f in p.rglob("*") if f.is_file()}
    diff = files(expected) ^ files(base)
    if diff:
        raise ValueError(f"Unexpected or missing result files: {sorted(diff)}")
    for file in sorted(files(expected)):
        compare(base / file, expected / file)
    print(f"Verified {len(files(expected))} result files and {len(rows)} model-task estimates.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="Keep a new copy of the computed results.")
    args = parser.parse_args()
    if args.out:
        path = args.out.resolve()
        if path.exists():
            parser.error("Choose a new directory so no existing results are overwritten.")
        path.mkdir(parents=True)
        reproduce(path)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            reproduce(Path(tmp))


if __name__ == "__main__":
    main()
