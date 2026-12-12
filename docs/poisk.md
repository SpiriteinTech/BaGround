# POISK patent benchmark

Figures 1B–C and 3 compare 12 general-purpose language models (LLMs) with six protein folding models (PFMs). Run the following command from the repository root with Python 3.10 or later. It reads only the files under `data/poisk/` and requires no network connection or third-party packages.

```sh
python -m baground.poisk --out build/poisk
```

## Reading the results

- [Model summary](../results/poisk/metrics.csv) reports Top-1, Top-5 and Top-10 recovery, pairwise win rates, Spearman’s ρ and within-assay concordance. Percentages use the 0–100 scale. The SD columns use the sample standard deviation across the relevant three seeds or three wordings.
- [Seed scores](../results/poisk/by_seed.csv) give the number of lists recovered for each cutoff from 1 through 10. [List ranks](../results/poisk/list_ranks.csv) compare Fable 5.2 with Protenix-v2 on the same lists. The [LAG3 example](../results/poisk/lag3.csv) contains all 50 scores in Fig. 3C (P18627, seed 0, trial 3, binder `99216_0`).
- [Median percentiles](../results/poisk/affinity_bins.csv) show the four pK<sub>D</sub> bins in Fig. 3B. Scores receive midranks across all records, scaled from rank 1 to 495 as 0–100. Each bin contains the median score percentile per wording, averaged over wordings. The bin boundaries at 8, 9 and 10 belong to the bin on the right.
- [Per-prompt scores](../results/poisk/by_prompt.csv) report the three language-model runs separately. PFMs have one interface score per record. Blank cells denote an undefined correlation for a constant score, an unmeasured swapped-antigen PFM score or a statistic without replicates.

## Input files

All paths below are relative to [data/poisk](../data/poisk/). Compressed tables decompress to UTF-8 CSV.

| File | Contents |
| --- | --- |
| `sequences.csv.gz` | Distinct input IDs with antigen, heavy-chain variable region (`vh`) and light-chain variable region (`vl`). |
| `records.csv.gz` | POISK record → input ID and the six released interface scores. |
| `llm.csv.gz` | One row per input ID and prompt. Each model column is its integer score from 0 to 100. |
| `prompts.json` | Three prompt wordings keyed by P1–P3. |
| `lists.csv.gz` | One row per list with seed, antigen construct, binder ID and 50 space-separated candidate record IDs. |
| `pairs.csv` | Fixed binder and decoy record IDs plus the two input IDs for the replacement antigen. |
| `kd.csv` | Record and patent identifiers, target, method, source location, original value and units, conversion basis, normalized equilibrium dissociation constant and patent URL. |
| `lag3/*.cif.gz` | Two Protenix-v2 predictions for the LAG3 case, with antigen chain A and antibody chains B and C. |

## Evaluation

**1 in 50.** Each seed contains 20 lists for each of 27 constructs representing 25 proteins. A list has one patent binder and 49 decoys. Count candidates whose score is at least as high as the binder’s, including the binder itself. The list succeeds at depth *K* when this count is at most *K*. The three seeds change list membership while P1 scores stay fixed. Each seed contributes 540 lists.

**LAG3 example.** Use the full 50-candidate list above to recover the paper’s top-ranked decoy under Fable and the patent binder. Their `contact_residues` in `lag3.csv` are antigen residue indices within 5 Å of an antibody heavy atom in the respective predicted complexes. Contact data apply only to these two records. The predicted footprints contain 23 and 29 residues, respectively, with no overlap.

**Target dependence.** The 190 matched pairs cover 45 targets. Within each pair the patent binder earns 1 for a win, ½ for a tie and 0 for a loss. Average within each original target and give all targets equal weight. The swapped control changes the antigen for both candidates and keeps the original grouping. The two conditions use identical pairs. Original-antigen PFM scores are the mean of heavy-chain and light-chain ipSAE toward the antigen.

**Affinity.** The 495 patent measurements cover 97 proteins and 148 patents. The starting pool contained 793 source-verified records. The initial sample retained 169 records already scored by all 12 LLMs under P1, covered each remaining target and filled the other slots in proportion to target representation, for a total of 500 records. We capped each target at 20 records, then added one binder with K<sub>D</sub> ≤ 1 nM for each of 20 targets with only one or two records. Within targets, records were ordered by the SHA-256 digest of `poisk-kd500-20261211-v1|record_id`, substituting the POISK identifier for `record_id`. The [earlier report](https://patents.google.com/patent/US10526413B2/en) and [later patent](https://patents.google.com/patent/US12240911B2/en) both list the same 42 nM SPR measurement for 20B7 against OX40 in Table 16. Only the earlier record is counted. The cohort uses point estimates of equilibrium dissociation constants with a traceable patent source and a supported unit. Source units were molar for 273 entries, nanomolar for 169 and picomolar for 53. The script converts them to nM and checks each conversion with decimal arithmetic. Potency endpoints, ranges and bounds are outside this evaluation. Compute pK<sub>D</sub> as `9 − log10(KD in nM)`. Larger values indicate tighter binding. Spearman’s ρ uses midranks for ties and remains undefined for a constant score.

**Matched experiments.** To compare affinities within a common measurement context, group by patent, target, exact antigen sequence and reported assay method. Compare all pairs of distinct measured affinities within each group. The tighter binder earns the same win credit as in the target-dependence task. Pool comparisons by target before averaging equally across 70 targets (1,310 comparisons).

For the pair and affinity analyses, compute the metric under each wording first and then average the three metrics. The three prompts share the same experimental labels and candidate identities.

## Data attribution

Daria Tupikina, Andrea Roncoli, Alexander Bujotzek and Brennan Abanades released *POISK: Patent-extracted Organization of Immunoglobulin Sequence Knowledge* under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The sequence inputs, folding scores and two case structures come from the [v1.1 release](https://doi.org/10.5281/zenodo.21775623). The patent identifiers and assay methods use [v1.0.1 records](https://doi.org/10.5281/zenodo.19883049). BaGround selected the records, assembled the comparisons and candidate lists, checked equilibrium constants against the linked patents, standardized units and collected the LLM ratings.
