"""Recompute the paper's POISK results using only the Python standard library."""
import argparse
import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations, groupby
from math import dist, log10, sqrt
from pathlib import Path
from statistics import mean, median, stdev

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "poisk"
PROMPTS = ("P1", "P2", "P3")


def read(filename):
    path = DATA / filename
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    def fmt(x):
        return f"{x:.10g}" if isinstance(x, float) else x

    with path.open("w", encoding="utf8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: fmt(v) for k, v in row.items()})


def ranks(values):
    """Assign tied observations the mean rank of their block."""
    result = [None] * len(values)
    pos = 1
    for _, block in groupby(sorted(range(len(values)), key=values.__getitem__), key=values.__getitem__):
        indices = list(block)
        for i in indices:
            result[i] = pos + (len(indices) - 1) / 2
        pos += len(indices)
    return result


def spearman(scores, pkd):
    center = (len(scores) + 1) / 2
    x = [r - center for r in ranks(scores)]
    y = [r - center for r in ranks(pkd)]
    denom = sqrt(sum(r*r for r in x) * sum(r*r for r in y))
    return sum(a*b for a, b in zip(x, y)) / denom if denom else None


def win_rate(pairs, scores):
    """Average first across comparisons for a target and then across targets."""
    wins = defaultdict(list)
    for target, i, j in pairs:
        a, b = scores[i], scores[j]
        wins[target].append(100 * ((a > b) + 0.5 * (a == b)))
    return mean(map(mean, wins.values()))


def summarize(values):
    if None in values:
        return None, None
    return mean(values), stdev(values) if len(values) > 1 else None


def binding_assays(sequences):
    rows = read("kd.csv")
    groups = defaultdict(list)
    labels = {}
    scale = {"M": Decimal("1e9"), "nM": Decimal(1), "pM": Decimal("0.001")}
    for row in rows:
        rid = row["record_id"]
        kd = Decimal(row["source_numeric_value"]) * scale[row["interpreted_unit"]]
        assert kd > 0 and kd == Decimal(row["kd_nM"]) and rid not in labels
        labels[rid] = 9 - log10(float(kd))
        seq_hash = hashlib.sha256(sequences[rid].encode()).hexdigest()
        if row["assay_method"]:
            groups[row["patent"], row["uniprot"], seq_hash, row["assay_method"]].append(rid)

    # Compare distinct affinities only within matching experiments.
    pairs = []
    for (_, target, _, _), members in groups.items():
        for i, j in combinations(members, 2):
            if labels[i] != labels[j]:
                tighter, weaker = (i, j) if labels[i] > labels[j] else (j, i)
                pairs.append((target, tighter, weaker))
    assert len(labels) == 495 and len({r["patent"] for r in rows}) == 148
    assert len({r["uniprot"] for r in rows}) == 97
    assert len(pairs) == 1310 and len({t for t, _, _ in pairs}) == 70
    return labels, pairs


def screen(lists, model, scores, seed_rows):
    by_seed = defaultdict(list)
    ranks_by_list = []
    for row in lists:
        binder = row["binder_record"]
        pool = row["candidates"].split()
        assert len(pool) == 50 and pool.count(binder) == 1
        # The last tied rank counts every candidate scoring at least as high.
        rank = sum(scores[i] >= scores[binder] for i in pool)
        by_seed[row["seed"]].append(rank)
        ranks_by_list.append(rank)
    assert len(by_seed) == 3 and all(len(v) == 540 for v in by_seed.values())
    for seed, values in sorted(by_seed.items()):
        for k in range(1, 11):
            hits = sum(rank <= k for rank in values)
            seed_rows.append(dict(model=model, seed=seed, k=k, lists=len(values),
                                  hits=hits, recovery_pct=100 * hits / len(values)))
    return ranks_by_list


def affinity_bins(labels, scores):
    """Median score percentile in each of the four pKD ranges in Figure 3B."""
    bins = [[] for _ in range(4)]
    values = ranks([scores[k] for k in labels])
    for pkd, rank in zip(labels.values(), values):
        bins[sum(pkd >= edge for edge in (8, 9, 10))].append(100 * (rank - 1) / (len(values) - 1))
    return [median(group) for group in bins]


def lag3_contacts(record):
    """Read the fixed atom columns of the two released Protenix-v2 case files."""
    antigen, antibody = [], []
    with gzip.open(DATA / "lag3" / (record + ".cif.gz"), "rt") as source:
        for line in source:
            if line.startswith("ATOM "):
                atom = line.split()
                if atom[1] == "H":
                    continue
                xyz = tuple(map(float, atom[14:17]))
                if atom[5] == "A":
                    antigen.append((int(atom[7]), xyz))
                elif atom[5] in ("B", "C"):
                    antibody.append(xyz)
    assert antigen and antibody
    return {i for i, xyz in antigen if any(dist(xyz, pos) < 5 for pos in antibody)}


def run(out):
    out.mkdir(parents=True, exist_ok=True)
    sequences = {r["input_id"]: r["antigen"] for r in read("sequences.csv.gz")}
    records = read("records.csv.gz")
    input_ids = {r["record_id"]: r["input_id"] for r in records}
    pfms = list(records[0])[2:]
    ratings = read("llm.csv.gz")
    llms = list(ratings[0])[2:]
    assert len(llms) == 12 and len(pfms) == 6
    by_prompt = defaultdict(dict)
    for r in ratings:
        pid, i = r["prompt"], r["input_id"]
        assert i in sequences and i not in by_prompt[pid]
        by_prompt[pid][i] = {m: int(r[m]) for m in llms}
        assert all(0 <= v <= 100 for v in by_prompt[pid][i].values())
    assert set(by_prompt) == set(PROMPTS)
    assert all(i in by_prompt["P1"] for i in input_ids.values())

    lists = read("lists.csv.gz")
    pairs = read("pairs.csv")
    native = [(r["target"], r["binder_record"], r["decoy_record"]) for r in pairs]
    swapped = [(r["target"], r["swapped_binder_input"], r["swapped_decoy_input"]) for r in pairs]
    assert len(pairs) == 190 and len({r["target"] for r in pairs}) == 45
    assert len(lists) == 1620 and len({r["construct_sha256"] for r in lists}) == 27
    assert len({r["target"] for r in lists}) == 25
    labels, matched = binding_assays({k: sequences[i] for k, i in input_ids.items()})
    needed = set(labels) | {rid for _, i, j in native for rid in (i, j)}

    metrics, seed_rows, summary = [], [], []
    ranks_by_model = {}
    bins = []
    for model in llms + pfms:
        rows, medians = [], []
        for prompt in PROMPTS if model in llms else ("",):
            if model in llms:
                scores = {i: d[model] for i, d in by_prompt[prompt].items()}
                fixed = {k: scores[i] for k, i in input_ids.items() if prompt == "P1" or k in needed}
                swap_pct = win_rate(swapped, scores)
            else:
                fixed = {r["record_id"]: float(r[model]) for r in records}
                assert all(0 <= x <= 1 for x in fixed.values())
                swap_pct = None
            if prompt in ("P1", ""):
                ranks_by_model[model] = screen(lists, model, fixed, seed_rows)
            medians.append(affinity_bins(labels, fixed))
            rows.append(dict(model=model, prompt=prompt, original_pct=win_rate(native, fixed),
                             swapped_pct=swap_pct,
                             rho=spearman([fixed[k] for k in labels], list(labels.values())),
                             concordance_pct=win_rate(matched, fixed)))
        metrics.extend(rows)
        bins.append(dict(model=model, **dict(zip(
            ["pkd_lt8", "pkd_8_to_lt9", "pkd_9_to_lt10", "pkd_ge10"], map(mean, zip(*medians))
        ))))
        result = dict(model=model, family="LLM" if model in llms else "PFM")
        for key in ("original_pct", "swapped_pct", "rho", "concordance_pct"):
            result[key], result[key + "_sd"] = summarize([r[key] for r in rows])
        for k in (1, 5, 10):
            vals = [r["recovery_pct"] for r in seed_rows if r["model"] == model and r["k"] == k]
            result[f"top{k}_pct"], result[f"top{k}_pct_sd"] = summarize(vals)
        summary.append(result)

    cases = []
    for row, rank_a, rank_b in zip(lists, ranks_by_model["Fable 5.2"], ranks_by_model["Protenix-v2"]):
        cases.append(dict(seed=row["seed"], target=row["target"], trial=row["trial"],
                          binder_record=row["binder_record"], fable_rank=rank_a, protenix_v2_rank=rank_b))
    # Figure 3C traces one complete LAG3 list, identified before ranking.
    lag3, = [r for r in lists if r["target"] == "P18627" and r["seed"] == "0"
             and r["trial"] == "3" and r["binder_record"] == "99216_0"]
    ptx = {r["record_id"]: float(r["Protenix-v2"]) for r in records}
    case_rows = [dict(record_id=i, label="binder" if i == lag3["binder_record"] else "decoy",
                      fable_score=by_prompt["P1"][input_ids[i]]["Fable 5.2"], protenix_v2=ptx[i])
                 for i in lag3["candidates"].split()]
    case_sequences = [r for r in case_rows if r["label"] == "binder" or
                      r["fable_score"] == max(c["fable_score"] for c in case_rows)]
    contacts = {r["record_id"]: lag3_contacts(r["record_id"]) for r in case_sequences}
    for row in case_rows:
        row["contact_residues"] = " ".join(map(str, sorted(contacts.get(row["record_id"], ()))))
    write(out / "affinity_bins.csv", bins)
    write(out / "lag3.csv", case_rows)
    write(out / "metrics.csv", summary)
    write(out / "by_prompt.csv", metrics)
    write(out / "by_seed.csv", seed_rows)
    write(out / "list_ranks.csv", cases)
    print(f"Computed POISK scores for {len(summary)} models in {out}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results" / "poisk")
    run(parser.parse_args().out)


if __name__ == "__main__":
    main()
