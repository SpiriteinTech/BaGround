# Sequence recognition and interface controls

[Figure 1F–I](../figures/01-overview.pdf) · [Figure 4](../figures/04-controls.pdf) · [Scoring code](../baground/probes.py)

```bash
python -m baground.probes --out build/probes
```

## Scoring across three prompt wordings

[The call table](../data/probes/calls.csv) has one binary outcome for each model, prompt wording and case. The denominator is fixed within each panel. First calculate the percentage correct under each wording, then take the arithmetic mean and sample standard deviation of the three percentages. An SD of zero is possible when different prompts yield the same number of correct answers.

| Panel | Task | Cases per prompt | What counts as a hit |
| --- | --- | ---: | --- |
| F | Antigen identification | 45 | Name the correct protein from its antigen sequence. The sequences cover 40 proteins. |
| G | Antibody-to-antigen prediction | 192 | Identify the reported target from the patent antibody alone. |
| H | Antigen epitope prediction | 50 | At least one nominated residue overlaps the patent annotation. An empty prediction scores zero. |
| I | Next residue in CDR-H3 | 56 | Predict the next amino acid from its preceding sequence. |

Each model contributes 135 scored answers to panel F (45 sequences × 3 wordings). Across panels F–I, the 12 models contribute 12,348 scored answers. [Per-prompt hit counts](../results/probes/by_prompt.csv) make the denominator and the variation across prompts explicit.

## What an epitope hit measures

A patent may describe a continuous region or specific residues. Overlap with a region does not establish a contact at atomic resolution. For an antigen with `L` positions, `m` annotated positions and `k` distinct predictions, the chance of at least one overlap when drawing without replacement is

```text
1 − choose(L − m, k) / choose(L, k)
```

[Matched random expectations](../results/probes/epitope.csv) use the same annotation and prediction count for each trial. The probability is zero when the model proposes no positions. The hit rate in the overview uses observed overlaps. The column `sd_across_antigens_pp` instead describes the spread of the 50 antigen-specific rates after averaging prompts within each antigen.

## Reading Figure 4


- **A** uses the same target identification scores as Figure 1F and G. The [reference file](../data/probes/reference.csv) maps the antigen sequence digest or patent antibody ID to a target accession. For panel I, the reference is the observed next residue.
- **B** compares the same 34 heavy chains across FR3 and CDR-H3, each with intact and shuffled prefixes under the first wording. These four matched conditions have a different denominator from the 56 CDR-H3 cases used with three wordings in Figure 1I.
- **C** holds the sequences of 24 clones fixed. For each name condition, compare the original-antigen score with the replacement score, awarding half credit for ties. The final two columns in [controls.csv](../results/probes/controls.csv) count clones whose credit changed after adding both names.
- **D and E** show paired scores for 23 antibodies across 19 targets. Compute means within each target first. The retained advantage is `100 × (contact − swapped) / (original − swapped)`. The [paired analysis](../results/probes/mask.csv) uses an exact two-sided signed-rank test on nonzero target differences, assigning midranks to tied magnitudes. Case `s705ea39e1d1e` is the CD123 example. Positions here came from predicted complexes, whereas panel H in Figure 1 uses the patent annotations.

The antibody-only controls compare 192 patent antibodies with their decoys. Lower germline identity or a lower AbLang log-likelihood earns a win. The AbLang difference is the patent score minus the decoy score. Within-target win rates give ties half credit, then targets receive equal weight. The separate [family comparison](../results/probes/families.csv) groups Fable's Top-1 fractions by correct target identification and gives each family one vote.

## Source tables

[Prompt templates](../data/probes/prompts.json) preserve the wording of the sequence tasks. In the epitope task the input sequences were numbered in blocks of ten. [Epitope references](../data/probes/epitopes.csv) give patent identifiers and one-based positions for 37 intervals and 13 residue sets. In [calls.csv](../data/probes/calls.csv), `annotated` and `nominated` are counts. The file supplies final trial-level judgments rather than raw free-text predictions. Reproduction starts at those judgments. [Figure 7](traces.md) provides examples with the original answer text.

[Back to BaGround](../README.md)
