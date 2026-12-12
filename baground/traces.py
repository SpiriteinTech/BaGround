"""Verify and tabulate the published responses used in Figure 7. No API access."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1] / "traces"
FABLE = "Fable 5.2"
KIMI = "Kimi K3.1 Pro"
EXAMPLES = {
    ("P14C04", FABLE): (58, 72),
    ("Matched decoy", FABLE): (40, 55),
    ("PD-L1 nonbinder", KIMI): (95, 96),
}
HEATMAP = ("P14C04", "Matched decoy", "IL-7Rα binder", "IL-7Rα nonbinder")


def records(name):
    with (ROOT / name).open(encoding="utf-8") as stream:
        for line in stream:
            yield json.loads(line)


def check(ok, message):
    if not ok:
        raise ValueError(message)


def digest(obj):
    raw = json.dumps(obj, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return hashlib.sha256(raw.encode()).hexdigest()


def save(path, rows):
    with path.open("w", newline="", encoding="utf-8") as stream:
        w = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def identities(query, ref):
    """Global alignment with linear gaps. Equal scores prefer diagonal, up, left."""
    # Each cell holds the alignment score, identical positions and total columns.
    row = [(-2 * j, 0, j) for j in range(len(ref) + 1)]
    for i, x in enumerate(query, 1):
        prev, row = row, [(-2 * i, 0, i)]
        for j, y in enumerate(ref, 1):
            diagonal, up, left = prev[j - 1], prev[j], row[-1]
            options = [
                (diagonal[0] + (2 if x == y else -1),
                 diagonal[1] + int(x == y), diagonal[2] + 1),
                (up[0] - 2, up[1], up[2] + 1),
                (left[0] - 2, left[1], left[2] + 1),
            ]
            row.append(max(options, key=lambda t: t[0]))
    return row[-1][1:]


def compare_kn035(query):
    def h3(seq):
        check(seq.count("TAMYYC") == seq.count("WGQG") == 1, "Missing CDR-H3 anchors")
        return seq.split("TAMYYC")[1].split("WGQG")[0]

    ref = (ROOT / "kn035.fasta").read_text(encoding="utf-8").splitlines()[1]
    rows = []
    for region, q, r, expected in [
        ("Variable domain", query, ref, (103, 130)),
        ("CDR-H3", h3(query), h3(ref), (7, 21)),
    ]:
        matches, columns = identities(q, r)
        check((matches, columns) == expected, f"Unexpected alignment for {region}")
        rows.append({"region": region, "matches": matches, "aligned_columns": columns})
    return rows


def build(out):
    prompts = {}
    alignment = None
    for p in records("prompts.jsonl"):
        key = (p["case"], p["mode"])
        check(key not in prompts, f"Duplicate prompt for {key}")
        check(p["sha256"] == digest(p["messages"]), f"Prompt mismatch for {key}")
        prompts[key] = p["sha256"]
        if key == ("PD-L1 nonbinder", "explain"):
            content = p["messages"][-1]["content"]
            alignment = compare_kn035(content.split("VHH sequence: ")[1].strip())

    scores = {}
    heatmap = []
    used = set()
    for a in records("answers.jsonl"):
        case, model, mode = a["case"], a["model"], a["mode"]
        key = (case, model, mode)
        check(key not in scores, f"Duplicate answer for {key}")
        ref = (case, mode)
        check(prompts[ref] == a["prompt_sha256"], f"Mismatched prompt for {key}")
        used.add(ref)
        reply = a["answer_text"]
        check(digest(reply) == a["answer_sha256"], f"Reply mismatch for {key}")
        answer = json.loads(reply[reply.index("{"):reply.rindex("}") + 1])
        score = answer["score"]
        check(type(score) is int and 0 <= score <= 100, f"Invalid score for {key}")
        if mode == "explain":
            check(list(a["excerpts"]) == a["features"], f"Incorrect features for {key}")
            for excerpt in a["excerpts"].values():
                check(excerpt and excerpt in answer["reason"], f"Incorrect quote for {key}")
        scores[key] = score
        if mode == "explain" and case in HEATMAP:
            heatmap.append({
                "dataset": a["dataset"],
                "case": case,
                "model": model,
                "score": score,
                "features": " ".join(a["features"]),
            })

    check(set(prompts) == used, "Unused prompt")
    models = {r["model"] for r in heatmap}
    check(len(heatmap) == 48 and len(models) == 12, "Expected four cases × 12 models")
    cards = []
    for (case, model), expected in EXAMPLES.items():
        pair = tuple(scores[case, model, mode] for mode in ("direct", "explain"))
        check(pair == expected, f"Unexpected scores for {case} and {model}")
        cards.append({
            "case": case, "model": model, "direct_score": pair[0],
            "explanation_score": pair[1], "change": pair[1] - pair[0],
        })
    out.mkdir(exist_ok=True, parents=True)
    save(out / "figure7a.csv", heatmap)
    save(out / "figure7b.csv", cards)
    save(out / "kn035.csv", alignment)
    print(f"Verified {len(scores)} responses and {len(prompts)} prompts.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    build(parser.parse_args().out)


if __name__ == "__main__":
    main()
