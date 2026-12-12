"""Recompute sequence-probe accuracy, matched random baselines and masking contrasts."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev

DATA = Path(__file__).resolve().parents[1] / "data/probes"
PROBES = {"F": ("antigen_identification_pct", 45),
          "G": ("antibody_to_antigen_pct", 192),
          "H": ("epitope_hit_pct", 50),
          "I": ("cdr_h3_next_residue_pct", 56)}


def load(filename):
    with (DATA / filename).open(encoding="utf-8", newline="") as stream:
        yield from csv.DictReader(stream)


def write(path, header, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(header.split())
        for row in rows:
            writer.writerow([f"{x:.8f}" if isinstance(x, float) else x for x in row])


def chance(length, annotated, selected):
    """At least one overlap under uniform sampling without replacement."""
    if not (0 < annotated <= length and 0 <= selected <= min(length, 20)):
        raise ValueError("Invalid epitope counts")
    return 1 - math.comb(length - annotated, selected) / math.comb(length, selected)


def score_probes(dest):
    trials = defaultdict(dict)
    null = defaultdict(list)
    per_antigen = defaultdict(list)
    for row in load("calls.csv"):
        panel, model, prompt, sample = (row[k] for k in ("panel", "model", "prompt", "case"))
        hit = int(row["hit"])
        key = (panel, model, prompt)
        if hit not in (0, 1) or sample in trials[key]:
            raise ValueError(f"Invalid or duplicate score row {key}, {sample}")
        trials[key][sample] = hit
        if panel == "H":
            n, m, k = (int(row[c]) for c in ("length", "annotated", "nominated"))
            if hit and k == 0:
                raise ValueError(f"Empty hit for {sample}")
            null[key].append(chance(n, m, k))
            per_antigen[model, sample].append(hit)
    models = sorted({k[1] for k in trials})
    if len(models) != 12 or len(trials) != len(PROBES) * len(models) * 3:
        raise ValueError("Expected 12 models and three prompts in each probe")
    scores, by_prompt, epitope = [], [], []
    for panel, (metric, n) in PROBES.items():
        reference = trials[panel, models[0], "P1"].keys()
        for model in models:
            rates, baselines = [], []
            for prompt in ("P1", "P2", "P3"):
                key = panel, model, prompt
                calls = trials[key]
                if calls.keys() != reference or len(calls) != n:
                    raise ValueError(f"Inconsistent sample panel for {key}")
                rates.append(100 * mean(calls.values()))
                by_prompt.append([*key, sum(calls.values()), n, rates[-1]])
                if panel == "H":
                    baselines.append(100 * mean(null[key]))
            scores.append([panel, model, metric, mean(rates), stdev(rates)])
            if panel == "H":
                item_rates = [100 * mean(per_antigen[model, sample]) for sample in reference]
                epitope.append([model, mean(rates), mean(baselines),
                                mean(rates) - mean(baselines), stdev(item_rates)])
    write(dest / "metrics.csv", "panel model metric mean sd", scores)
    write(dest / "by_prompt.csv", "panel model prompt hits cases accuracy_pct", by_prompt)
    write(dest / "epitope.csv", "model hit_pct matched_random_pct gain_pp sd_across_antigens_pp", epitope)


def close_comparisons(dest):
    """Figure 4B and C use a fixed wording to vary the evidence supplied."""
    columns = ("fr3_original", "fr3_shuffled", "h3_original", "h3_shuffled")
    names = ("sequence_only", "antigen_name", "antibody_name", "both_names")
    prefixes = defaultdict(dict)
    for row in load("prefixes.csv"):
        prefixes[row["model"]][row["case"]] = [int(row[k]) for k in columns]
    clones = defaultdict(dict)
    for row in load("names.csv"):
        left, right = float(row["original"]), float(row["replacement"])
        key = row["model"], row["condition"]
        clones[key][row["clone"]] = (left > right) + 0.5 * (left == right)
    rows = []
    for model, cases in sorted(prefixes.items()):
        sequence, both = clones[model, names[0]], clones[model, names[3]]
        if len(cases) != 34 or len(sequence) != 24 or any(
                clones[model, name].keys() != sequence.keys() for name in names):
            raise ValueError(f"Unmatched controls for {model}")
        correct = [100 * mean(hits) for hits in zip(*cases.values())]
        rates = [100 * mean(clones[model, name].values()) for name in names]
        better = sum(both[k] > v for k, v in sequence.items())
        worse = sum(both[k] < v for k, v in sequence.items())
        rows.append([model, *correct, *rates, better, worse])
    write(dest / "controls.csv", "model " + " ".join(columns + names) +
          " improved_with_both worsened_with_both", rows)


def signed_rank_p(differences):
    """Exact two-sided signed-rank test using doubled midranks for ties."""
    scores = [round(x, 10) for x in differences if round(x, 10)]
    magnitudes = sorted(map(abs, scores))
    ways = [1]
    observed = 0
    for score in scores:
        weight = 2 * magnitudes.index(abs(score)) + magnitudes.count(abs(score)) + 1
        if score > 0:
            observed += weight
        shifted = [0] * weight + ways
        ways = [a + b for a, b in zip(ways + [0] * weight, shifted)]
    tail = min(observed, len(ways) - 1 - observed)
    return min(1, 2 * sum(ways[:tail + 1]) / sum(ways))


def score_controls(dest):
    # Compare the same antibody across conditions, weighting targets equally.
    scores = defaultdict(list)
    columns = ("original", "distal", "contact", "swapped")
    for row in load("mask.csv"):
        scores[row["target"]].append([float(row[c]) for c in columns])
    by_target = [[mean(col) for col in zip(*group)] for group in scores.values()]
    original, distal, contact, swapped = [mean(col) for col in zip(*by_target)]
    retained = 100 * (contact - swapped) / (original - swapped)
    p = signed_rank_p([c - d for _, d, c, _ in by_target])
    write(dest / "mask.csv", "pairs targets original distal contact swapped "
          "contact_minus_distal advantage_retained_pct signed_rank_p",
          [[sum(map(len, scores.values())), len(scores), original, distal, contact, swapped,
            contact - distal, retained, p]])

    # A lower value favors the patent antibody for both sequence-only rules.
    rules = defaultdict(list)
    for row in load("antibody_only.csv"):
        identity = float(row["patent_identity"]) - float(row["decoy_identity"])
        differences = (identity, float(row["ablang_difference"]))
        rules[row["target"]].append([(d < 0) + 0.5 * (d == 0) for d in differences])
    win_rates = [[mean(col) for col in zip(*group)] for group in rules.values()]
    write(dest / "antibody_only.csv", "rule win_pct",
          [[name, 100 * mean(col)] for name, col in
           zip(("germline_identity", "AbLang"), zip(*win_rates))])


def family_comparison(dest):
    groups = defaultdict(list)
    for row in load("families.csv"):
        groups[int(row["identified"])].append(int(row["top1_hits"]) / int(row["lists"]))
    write(dest / "families.csv", "identified families top1_pct",
          [[k, len(v), 100 * mean(v)] for k, v in sorted(groups.items())])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    dest = parser.parse_args().out
    dest.mkdir(exist_ok=True, parents=True)
    score_probes(dest)
    close_comparisons(dest)
    score_controls(dest)
    family_comparison(dest)


if __name__ == "__main__":
    main()
