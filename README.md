# BaGround

**Benchmarking large language models for antibody binding prediction with BaGround**

[Paper (PDF)](https://arxiv.org/pdf/2612.21346) · [Cite BaGround](#citation) · [Reproduce the results](#reproduce-the-results) · [Tasks and data](#tasks-and-data) · [Model answers](#what-the-models-said) · [Run a prompt](docs/inference.md) · [Noncommercial use](#license)

BaGround evaluates 12 general-purpose language models and specialist protein folding models on antibody screening across 136 targets. The benchmark follows candidates from public patent records through independent retests of published designs and blinded experimental screens.

**Strong patent rankings did not carry over to new antibodies.** Fable 5.2 led the 50-candidate patent task. On a new IL-7Rα library, it recovered only 0.05 expected binders in ten selections. The panels below show how binding scores, sequence recognition and experimental outcomes diverged.

[![Figure 1. Eight benchmark tasks, from patent screening to target recognition and residue prediction.](figures/01-overview.png)](figures/01-overview.pdf)

**Figure 1 · Model performance across eight tasks.** Each column measures a different ability. Read each score in its own units. A model that recognizes a target by name can still miss its binders.

## Reproduce the results

From a clean checkout, run the offline analysis with Python 3.10 or newer.

```bash
git clone https://github.com/SpiriteinTech/BaGround.git
cd BaGround
python -m baground.reproduce
```

Python's standard library is sufficient. Use `python -m baground.reproduce --out build/results` to keep the recomputed tables in a new directory. Run the small input and API-format tests with `python -m unittest discover -s tests`.

The offline run checks **26 result files**, including [116 model–task estimates](results/overview.csv) and the [eight-task LLM ranks](results/rank.csv). It starts from released scores, experimental labels and scored probe responses. It makes no API calls. Click a figure to open its vector PDF from the manuscript.

Figure 1A averages within-task ranks across the eight tasks. Tied models share their average rank and undefined affinity correlations tie for last. Error bars use the sample SD across three list seeds in B and three prompt wordings for language models in C–I.

## Tasks and data

| Benchmark | Evaluation set | Primary question | Reproduction |
| --- | --- | --- | --- |
| POISK | 1,620 lists of 50 candidates | Does the patent binder rank first? | [Selection](docs/poisk.md) |
| POISK | 495 measured K<sub>D</sub> records, 97 targets | Do scores track measured affinity? | [Affinity](docs/poisk.md) |
| AbGround | 12,138 lists of five candidates | Can the model identify the retest binder when the reported affinities favor its competitors? | [Retests](docs/abground.md) |
| AbGround | 221 IL-7Rα and 105 PD-L1 candidates | How many new binders reach the first ten, and how often do models call negatives positive? | [Prospective screens](docs/abground.md) |
| POISK | 45 antigen sequences, 192 antibodies, 50 annotated antigens, 56 CDR-H3 sites | Which aspects of a sequence can a model recognize or predict? | [Probes and controls](docs/probes.md) |

<details>
<summary><strong>Figure 2 · Datasets, inputs and evaluation tasks</strong></summary>

[![Figure 2. Study design with the model inputs and readouts for each task.](figures/02-design.png)](figures/02-design.pdf)

</details>

## What the benchmark shows

### Patent screening and affinity ranking

Fable 5.2 favored the patent binder in **91.9%** of matched comparisons on the original antigen and **76.1%** after antigen replacement. It ranked the patent binder first in **42.1%** of 50-candidate lists, ahead of Protenix-v2 at **29.5%**. Predicting relative affinity was harder. Across 495 measurements, the highest Spearman correlation was **0.077** among language models and **0.059** among folding models.

[![Figure 3. POISK rankings and controls for antigen dependence.](figures/03-patents.png)](figures/03-patents.pdf)

[POISK data](data/poisk/) · [Results](results/poisk/) · [Methods](docs/poisk.md)

### Sequence recognition and interface localization

Fable 5.2 identified all 45 antigen sequences under all three prompts. On the epitope task, its **60.0%** hit rate was close to the **54.8%** expected from selecting the same number of positions at random. Masking predicted contacts left **90.6%** of the original-antigen score advantage intact. These controls distinguish evidence of sequence familiarity from evidence that a score depends on the binding interface.

[![Figure 4. Sequence recognition, local sequence order, name cues and paired masking controls.](figures/04-controls.png)](figures/04-controls.pdf)

[Probe data](data/probes/) · [Results](results/probes/) · [Methods](docs/probes.md)

### Published claims and independent retests

Only **46 of 123** published designs showed binding on independent retest. A model that calls most candidates positive can match the published labels and still struggle to identify which designs bind under the retest conditions. The released labels distinguish an unsuccessful purification from a measured negative.

[![Figure 5. Published binding claims compared with independent retests.](figures/05-retests.png)](figures/05-retests.pdf)

### Blinded screening

All four folding models ranked above the language models by PR-AUC on IL-7Rα. Among nine confirmed binders, GPT-6.3 Astra had the highest mean yield among language models, with **0.58 expected binders in ten selections** after accounting for ties and averaging over prompts. On PD-L1, a majority of the 12 language models called **76.7 of 105** nonbinders positive on average.

[![Figure 6. Recovery of IL-7Rα binders and false-positive calls for PD-L1.](figures/06-screens.png)](figures/06-screens.pdf)

[AbGround data](data/abground/) · [Results](results/abground/) · [Methods](docs/abground.md)

## What the models said

The direct prompt requested a score. A second prompt asked the model to explain its score. These examples pair the final answers with the reference labels. A stated rationale is a model-generated claim, which can be checked against the assay.

| Input | Model | Direct score | Score with explanation | Reference |
| --- | --- | ---: | ---: | --- |
| LAG3 · P14C04 | Fable 5.2 | 58 | 72 | Patent binder |
| LAG3 · matched decoy | Fable 5.2 | 40 | 55 | Putative negative |
| PD-L1 · `a95fa6e4` | Kimi K3.1 Pro | 95 | 96 | No binding detected |

**Fable 5.2 on P14C04** · “The score therefore rests on plausibility, not on a confirmed identity.” Fable flagged both direct LAG3 answers as uncertain.

**Kimi K3.1 Pro on the PD-L1 nonbinder** · “This established sequence–target relationship makes specific binding highly likely.” Kimi cited a resemblance to KN035, although only 7 of 21 CDR-H3 positions matched.

[![Figure 7. Evidence cited in model answers and two paired examples.](figures/07-explanations.png)](figures/07-explanations.pdf)

[Read the examples](docs/traces.md) · [Prompts](traces/prompts.jsonl) · [Final answers](traces/answers.jsonl) · [Optional API example](docs/inference.md)

## Sources and reuse

The binding tasks cover 114 POISK and 23 AbGround targets, with PD-L1 shared. The epitope task uses a separate set of patent annotations.

- [POISK dataset](https://doi.org/10.5281/zenodo.21775623) and [benchmark paper](https://doi.org/10.64898/2026.10.24.761513). The [data notes](docs/poisk.md#data-attribution) describe how the patent records and original units were used.
- [AbGround experimental data](https://github.com/SpiriteinTech/AbGround) and [study report](https://doi.org/10.64898/2026.11.30.770269). The [panel definitions](docs/abground.md) document assay outcomes and structural score coverage.

## Citation

If you use BaGround, please cite [our paper on arXiv](https://arxiv.org/abs/2612.21346). [Download BibTeX](https://arxiv.org/bibtex/2612.21346)

```bibtex
@misc{tan2026benchmarkinglargelanguagemodels,
  title={Benchmarking large language models for antibody binding prediction with BaGround},
  author={Yang Tan and Gangyu Sun and Fan Jiang and Dongxin Ye and Jiajun Yu and
        Jin Su and Juncheng Qian and Yukun Zhang and Zhixing Zhang and Bozitao Zhong and
        Qijia Tian and Zijie Huang and Fang Wu and Lei Bai and Weiran Huang and
        Tianfan Fu and Yu Kang and Tianlei Ying and Stan Z. Li and Liang Hong and
        Nanqing Dong and Yuanxi Yu},
  year={2026},
  eprint={2612.21346},
  archivePrefix={arXiv},
  primaryClass={q-bio.BM},
  url={https://arxiv.org/abs/2612.21346},
}
```

## License

BaGround is available for **noncommercial use**.

- **Code and tests** are licensed under the [PolyForm Noncommercial License 1.0.0](LICENSE).
- **Original BaGround materials**, including documentation, prompts, figures and benchmark compilations, are licensed under [CC BY-NC 4.0](LICENSE-CONTENT) to the extent the authors hold the rights. Credit BaGround, link to the license and indicate any changes.

The source datasets, model outputs and third-party marks retain their own terms. In particular, [POISK materials](docs/poisk.md#data-attribution) remain under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Please cite BaGround and the relevant data sources when using the benchmark.

For commercial use of BaGround materials outside these permissions, obtain separate permission from the relevant rights holders.
