# Binding scores and explanations

Figure 7 compares the scores models returned with the evidence they mentioned in their answers. The reasons below are the models’ own statements. The benchmark labels come from the patent task or independent binding measurements.

## Two examples from Figure 7B

| Dataset | Candidate | Model | Direct score | Score with explanation |
|---|---|---|---:|---:|
| POISK | LAG3 · P14C04 | Fable 5.2 | 58 | 72 |
| POISK | LAG3 · matched decoy | Fable 5.2 | 40 | 55 |
| AbGround | PD-L1 · measured nonbinder | Kimi K3.1 Pro | 95 | 96 |

Scores run from 0 to 100. Each column records a separate prompt for the same input sequences. A higher score indicates stronger predicted evidence of binding.

### LAG3 · the ranking held as both scores rose

Fable 5.2 ranked the patent antibody P14C04 above the matched decoy under both prompts. It set `abstain` to `true` in both direct answers. In its explanation for P14C04, it recognized LAG3 but could not identify a specific antibody clone.

> The score therefore rests on plausibility, not on a confirmed identity.

The decoy is a putative negative from POISK. Its score does not establish whether it binds in an assay.

### PD-L1 · a confident prediction contradicted the assay

Kimi K3.1 Pro compared the VHH with KN035, a known PD-L1 binder.

> This established sequence–target relationship makes specific binding highly likely.

The candidate did not bind in the independent screen. It matched KN035 at 103 of 130 aligned positions across the variable domain, but at only 7 of 21 in CDR-H3. The [KN035 variable domain](../traces/kn035.fasta) comes from [PDB 5JDS](https://www.rcsb.org/structure/5JDS), entity 1. The [identity counts](../results/traces/kn035.csv) use global alignments with +2 for a match, −1 for a mismatch and −2 per gap position. Gaps count in the denominator. For these two sequences, CDR-H3 lies between TAMYYC and WGQG.

## Read the records

- [Prompts](../traces/prompts.jsonl) contain the exact system and user messages, including input sequences. Join each `sha256` to the corresponding `prompt_sha256` in the answers.
- [Answers](../traces/answers.jsonl) preserve the final response text in `answer_text`. The `mode` field distinguishes direct scoring (`direct`) from scoring with an explicit request for an explanation (`explain`). Case labels are metadata, separate from the messages.
- [Figure 7A](../results/traces/figure7a.csv) covers the same four cases for all 12 models. Its symbols describe features mentioned in the explanations. A model can cite several features in one response.
- [Figure 7B](../results/traces/figure7b.csv) compares the direct and explanation scores above. The change is the explanation score minus the direct score.

| Code | Feature mentioned in the explanation |
|---|---|
| L | CDR length or extent |
| S | Other sequence or structural features |
| H | Known antibody or antibody–target pair |
| P | Prior expectation of binding |
| U | Insufficient evidence for the specific pair |

## Verify and regenerate the tables

Run from the repository root with Python. No credentials or network access are needed.

```bash
python -m baground.traces --out build/traces
```

The command checks the stored message and reply hashes, reads scores from the answers, and verifies the four-by-twelve comparison and three paired examples. Each feature code in the Figure 7 annotations links to a verbatim excerpt in the corresponding answer. The script checks those excerpts and reproduces the KN035 comparison.
