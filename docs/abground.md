# AbGround experimental panels

[BaGround overview](../README.md) · [Source data](../data/abground/) · [Computed results](../results/abground/) · [Analysis](../baground/abground.py)

The experimental data come from [AbGround](https://github.com/SpiriteinTech/AbGround) and its [report](https://doi.org/10.64898/2026.11.30.770269). The retest and prospective panels answer different questions. The former compares published labels with an independent experiment. The latter measures recovery of binders in a new library and false positives in a library with no detected binders.

| Panel | Designs | Positive outcomes | Negative outcomes | Main figures |
| --- | ---: | ---: | ---: | --- |
| Literature retest, 23 targets | 123 | 46 | 77 | 1D, 5 |
| Prospective IL-7Rα | 221 | 9 | 212 | 1E, 6A–B |
| Prospective PD-L1 | 105 | 0 | 105 | 6C–D |

All 123 literature designs were originally reported as binders. Of the 77 negative outcomes, 76 had no detected binding on retest. One design failed purification and received a negative benchmark label without a binding measurement. The file records this distinction in `assay_status`. The prospective panels exclude reference controls. Target X denotes one literature retest target throughout.

## Run offline

From the repository root, run the following command with Python 3.10 or newer. It uses the standard library and requires no credentials.

```bash
python -m baground.abground --out build/abground
```

## Inputs

Join the files by `sample_id`. A row refers to one antibody paired with the antigen construct used for scoring. Concentrations are expressed in nM. Empty concentration fields denote unavailable values. The sequences reproduce the inputs used for scoring. For 221 IL-7Rα and 65 PD-L1 candidates, the recorded antigen sequence lengths differ from those in the assay workbook. The structure scores are linked by candidate ID.

| File in [data/abground](../data/abground/) | Contents |
| --- | --- |
| `prompts.json` | System and user messages for P1, P2 and P3. |
| `candidates.csv` | Panel, target, binary benchmark outcome, assay status, published and retest or prospective dissociation constants, and the two CCL2 case labels. |
| `sequences.csv` | Antigen and VHH sequences supplied to the models. |
| `llm_scores.csv` | One row per model and sample with scores from each of the three prompt wordings, on a 0–100 scale. Eleven Fable 5.2 entries for PD-L1 are blank. They remain in the denominator and contribute no positive or negative calls. |
| `pfm_scores.csv` | The ipSAE score at a 10 Å cutoff and the native ipTM score for each model and sample. Four structural models cover the retest and IL-7Rα panels. Three cover the full PD-L1 panel. |
| `selection.csv` | One row per eligible retest binder and comparator. Each comparator is a negative scored against the identical antigen sequence with a lower published dissociation constant. |

## Read the results

The script evaluates each prompt separately. [metrics.csv](../results/abground/metrics.csv) gives the arithmetic mean and sample standard deviation across those three measurements. [by_prompt.csv](../results/abground/by_prompt.csv) gives their individual values. Structural models have one measurement and no prompt standard deviation. Metrics ending in `_pct` are percentages.

**Figure 1D.** Each list contains a binder and four distinct negatives drawn from its eligible comparators. There are 12,138 lists across seven binders and three targets. A binder wins only when its score exceeds all four alternatives. For each binder, the number of winning lists equals the number of ways to choose four lower-scoring comparators. Average the resulting fractions first across binders within each target, then equally across targets.

**Figure 1E.** Rank the 221 IL-7Rα candidates by descending score. Add all candidates tied at a threshold together. PR-AUC is average precision, the sum of precision times the increment in recall at each threshold.

**Figure 5.** An LLM score above 50 predicts binding, a score below 50 predicts nonbinding, and a score of 50 is undecided. Undecided calls remain in the accuracy denominator. Structural models use the same ipSAE threshold of 0.30, inclusive. The retest PR-AUC averages over targets with both benchmark outcomes. [Baselines](../results/abground/retest_baselines.csv) give the corresponding mean for constant scores and the exact expectation for random ordering. [retest_targets.csv](../results/abground/retest_targets.csv) gives counts by target. [ccl2_example.csv](../results/abground/ccl2_example.csv) provides the scores and calls for the CCL2 pair.

**Figure 6.** A tie at the selection boundary splits the remaining places equally among tied candidates. Summing the [nine inclusion probabilities](../results/abground/il7ra_binders.csv) gives expected top-ten hits. The ipTM comparison reranks the same candidates by the native score. The fixed-receptor comparison uses each set of four out of nine new binders and the four published binders against the same 212 prospective negatives.

PD-L1 majorities require at least seven positive calls from the 12 LLMs. For each prompt, independent permutations of the candidates preserve each model's number of positive calls. Convolving the 12 resulting Bernoulli distributions gives the exact expected [vote counts](../results/abground/pdl1_votes.csv) and [number of majorities](../results/abground/pdl1_majority.csv).
