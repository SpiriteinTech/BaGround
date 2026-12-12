"""Recompute the AbGround panels of BaGround with no network access."""

import argparse
import csv
import math
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from statistics import mean, stdev


DATA = Path(__file__).resolve().parents[1] / "data" / "abground"
PROMPTS = ("p1", "p2", "p3")
IL7 = "IL-7Ralpha"
PDL1 = "PD-L1"


def rows(name):
    with (DATA / name).open(encoding="utf-8", newline="") as handle:
        yield from csv.DictReader(handle)


def write(out, name, records):
    def clean(value):
        return round(value, 8) if isinstance(value, float) else value

    with (out / name).open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=records[0], lineterminator="\n")
        writer.writeheader()
        for record in records:
            writer.writerow({key: clean(val) for key, val in record.items()})


def grouped(ids, key):
    groups = defaultdict(list)
    for i in ids:
        groups[key(i)].append(i)
    return groups


def ap(ids, labels, scores):
    """Average precision in percent. Add equal scores as one threshold."""
    seen = hits = 0
    area = 0.0
    groups = grouped(ids, scores.get)
    for value in sorted(groups, reverse=True):
        block = groups[value]
        added = sum(labels[i] for i in block)
        seen += len(block)
        hits += added
        area += added * hits / seen
    return 100 * area / hits


def retest_baselines(mixed, label):
    """Expected average precision for constant scores and a uniformly random order."""
    flat, random_order = [], []
    for ids in mixed:
        n, b = len(ids), sum(label[i] for i in ids)
        flat.append(100 * b / n)
        # Conditional on a hit at rank r, the expected number of earlier
        # hits under random ordering is (r-1)(b-1)/(n-1).
        random_order.append(100 * mean((1 + (r-1) * (b-1) / (n-1)) / r
                                       for r in range(1, n + 1)))
    return [dict(baseline="Constant score", retest_pr_auc_pct=mean(flat)),
            dict(baseline="Random order", retest_pr_auc_pct=mean(random_order))]


def top_k(ids, scores, k):
    """Expected inclusion probabilities under random tie breaking at rank k."""
    cutoff = sorted((scores[i] for i in ids), reverse=True)[k - 1]
    n_above = sum(scores[i] > cutoff for i in ids)
    tied = sum(scores[i] == cutoff for i in ids)
    share = (k - n_above) / tied
    return {i: share if scores[i] == cutoff else int(scores[i] > cutoff) for i in ids}


def screen5(groups, scores):
    """Compute the fraction of strict wins over every four-negative subset."""
    by_target = defaultdict(list)
    for (target, binder), negatives in groups.items():
        wins = sum(scores[binder] > scores[i] for i in negatives)
        by_target[target].append(math.comb(wins, 4) / math.comb(len(negatives), 4))
    return 100 * mean(mean(values) for values in by_target.values())


def voting_null(positive_calls, n):
    """Expected vote histogram after independently shuffling each model's calls."""
    probabilities = [1.0]
    for positives in positive_calls:
        p = len(positives) / n
        nxt = [0.0] * (len(probabilities) + 1)
        for k, weight in enumerate(probabilities):
            nxt[k] += weight * (1 - p)
            nxt[k + 1] += weight * p
        probabilities = nxt
    return [n * p for p in probabilities]


def get_scores():
    # A model has three separately evaluated LLM scores or one structural score.
    runs = defaultdict(dict)
    for row in rows("llm_scores.csv"):
        for prompt in PROMPTS:
            runs[(row["model"], prompt)][row["sample_id"]] = int(row[prompt]) if row[prompt] else None
    for row in rows("pfm_scores.csv"):
        runs[(row["model"], "ipSAE10")][row["sample_id"]] = float(row["ipsae10"])
    return runs


def calls(ids, scores, llm):
    """Return positive and negative IDs. An LLM score of 50 counts in neither."""
    if llm:
        return {i for i in ids if scores[i] is not None and scores[i] > 50}, {i for i in ids if scores[i] is not None and scores[i] < 50}
    yes = {i for i in ids if scores[i] >= 0.30}
    return yes, set(ids) - yes


def summarize(per_run):
    groups = grouped(per_run, lambda r: (r["model"], r["metric"]))
    summary = []
    for (model, metric), group in groups.items():
        values = [r["value"] for r in group]
        summary.append(dict(model=model, metric=metric, mean=mean(values),
                            sd=stdev(values) if len(values) > 1 else ""))
    return summary


def evaluate(out):
    out.mkdir(exist_ok=True, parents=True)
    design = {r["sample_id"]: r for r in rows("candidates.csv")}
    label = {i: int(r["binding"]) for i, r in design.items()}
    retest = [i for i, r in design.items() if r["panel"] == "retest"]
    retest_pos = {i for i in retest if label[i]}
    retest_neg = set(retest) - retest_pos
    targets = grouped(retest, lambda i: design[i]["target"])
    mixed = [ids for ids in targets.values() if len({label[i] for i in ids}) == 2]
    prospective = grouped((i for i in design if i not in retest), lambda i: design[i]["target"])
    il7, pdl1 = prospective[IL7], prospective[PDL1]
    il7_pos = [i for i in il7 if label[i]]
    assert (len(retest), len(retest_pos), len(targets)) == (123, 46, 23)
    assert (len(il7), len(il7_pos), len(pdl1), sum(label[i] for i in pdl1)) == (221, 9, 105, 0)

    inputs = {r["sample_id"]: r["antigen_sequence"] for r in rows("sequences.csv")}
    assert set(inputs) == set(design) and len(design) == 449
    pools = defaultdict(set)
    for row in rows("selection.csv"):
        b, n = row["binder_id"], row["negative_id"]
        assert b in retest_pos and n in retest_neg
        assert design[b]["target"] == design[n]["target"]
        assert float(design[b]["published_kd_nm"]) > float(design[n]["published_kd_nm"])
        pools[(design[b]["target"], b)].add(n)
    # Match constructs as well as target names before enumerating the lists.
    for b in retest_pos:
        eligible = {n for n in retest_neg if design[n]["target"] == design[b]["target"]
                    and inputs[n] == inputs[b]
                    and float(design[n]["published_kd_nm"]) < float(design[b]["published_kd_nm"])}
        selected = pools.get((design[b]["target"], b), set())
        assert selected == (eligible if len(eligible) >= 4 else set())
    assert len(pools) == 7 and sum(math.comb(len(g), 4) for g in pools.values()) == 12138

    strata, per_run, binder_rows, ccl2 = [], [], [], []
    votes = defaultdict(list)
    iptm = defaultdict(dict)
    for r in rows("pfm_scores.csv"):
        if r["sample_id"] in il7:
            iptm[r["model"]][r["sample_id"]] = float(r["iptm"])
    for target, ids in sorted(targets.items()):
        strata.append(dict(target=target, designs=len(ids), binders=sum(label[i] for i in ids)))

    runs = get_scores()
    assert len(runs) == 12 * len(PROMPTS) + 4
    for (model, prompt), scores in runs.items():
        llm = prompt in PROMPTS
        expected = set(design) - (set(pdl1) if model == "AlphaFold 3" else set())
        assert set(scores) == expected
        if not llm:
            assert set(iptm[model]) == set(il7)

        def add(metric, value):
            per_run.append(dict(model=model, prompt=prompt, metric=metric, value=value))

        add("selection_top1_pct", screen5(pools, scores))
        y, n = calls(retest, scores, llm)
        add("published_positive_accuracy_pct", 100 * len(y) / len(retest))
        add("retest_positive_accuracy_pct", 100 * len(y & retest_pos) / len(retest_pos))
        add("retest_negative_accuracy_pct", 100 * len(n & retest_neg) / len(retest_neg))
        add("retest_accuracy_pct", 100 * (len(y & retest_pos) + len(n & retest_neg)) / len(retest))
        add("retest_pr_auc_pct", mean(ap(ids, label, scores) for ids in mixed))
        for kind, ids in [("binders", retest_pos), ("nonbinders", retest_neg)]:
            add(f"retest_{kind}_positive", len(ids & y))
            add(f"retest_{kind}_negative", len(ids & n))
            add(f"retest_{kind}_undecided", len(ids - y - n))
        for i in retest:
            if design[i]["case"]:
                ccl2.append(dict(model=model, prompt=prompt, case=design[i]["case"],
                                 sample_id=i, score=scores[i],
                                 call="positive" if i in y else "negative" if i in n else "undecided"))

        y, n = calls(il7, scores, llm)
        add("il7ra_pr_auc_pct", ap(il7, label, scores))
        correct = sum(label[i] for i in y) + sum(not label[i] for i in n)
        add("il7ra_accuracy_pct", 100 * correct / len(il7))
        for k in (10, 30):
            chances = top_k(il7, scores, k)
            expected = sum(chances[i] for i in il7_pos)
            add(f"il7ra_top{k}_hits", expected)
            if k == 10:
                add("il7ra_recall10_pct", 100 * expected / len(il7_pos))
                for i in il7_pos:
                    binder_rows.append(dict(model=model, prompt=prompt, sample_id=i,
                                            kd_nm=design[i]["observed_kd_nm"],
                                            score=scores[i], top10_probability=chances[i]))

        if not llm:
            chances = top_k(il7, iptm[model], 10)
            add("il7ra_iptm_top10_hits", sum(chances[i] for i in il7_pos))
        published = [i for i in targets[IL7] if label[i]]
        negatives = [i for i in il7 if not label[i]]
        add("il7ra_published_pr_auc_pct", ap(negatives + published, label, scores))
        add("il7ra_new_subset_pr_auc_pct",
            mean(ap(negatives + list(binders), label, scores)
                 for binders in combinations(il7_pos, len(published))))

        # Only include models with the complete prospective PD-L1 panel.
        if not set(pdl1).issubset(scores):
            assert not llm and set(pdl1).isdisjoint(scores)
            continue
        y, n = calls(pdl1, scores, llm)
        add("pdl1_positive", len(y))
        add("pdl1_negative", len(n))
        add("pdl1_undecided", sum(scores[i] == 50 for i in pdl1))
        add("pdl1_no_score", sum(scores[i] is None for i in pdl1))
        add("pdl1_accuracy_pct", 100 * len(n) / len(pdl1))
        if llm:
            votes[prompt].append(y)

    hist, vote_stats = [], []
    for prompt in PROMPTS:
        assert len(votes[prompt]) == 12
        counts = Counter(sum(i in ids for ids in votes[prompt]) for i in pdl1)
        null = voting_null(votes[prompt], len(pdl1))
        for k, expectation in enumerate(null):
            hist.append(dict(prompt=prompt, votes=k, observed=counts[k], expected=expectation))
        vote_stats.append(dict(prompt=prompt, majority=sum(counts[k] for k in range(7, 13)),
                               expected_majority=sum(null[7:])))
    vote_stats.append(dict(prompt="mean", majority=mean(r["majority"] for r in vote_stats),
                           expected_majority=mean(r["expected_majority"] for r in vote_stats)))

    write(out, "metrics.csv", summarize(per_run))
    write(out, "by_prompt.csv", per_run)
    write(out, "retest_baselines.csv", retest_baselines(mixed, label))
    write(out, "retest_targets.csv", strata)
    write(out, "ccl2_example.csv", sorted(ccl2, key=lambda r: (r["model"], r["prompt"], r["case"])))
    write(out, "il7ra_binders.csv", binder_rows)
    write(out, "pdl1_votes.csv", hist)
    write(out, "pdl1_majority.csv", vote_stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("results/abground"))
    evaluate(parser.parse_args().out)
