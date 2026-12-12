<h1 align="center"><img src="assets/mark.png" width="32" alt=""> BulkBridge</h1>

<p align="center"><strong>Translating bulk transcriptomes into proteomes using contextual gene representations</strong></p>

<p align="center">
  <a href="https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0"><img alt="Training data release v0.2.0" src="https://img.shields.io/badge/training_data-v0.2.0-11737a?style=flat-square"></a>
  <a href="docs/inference.md"><img alt="Python 3.10 or later" src="https://img.shields.io/badge/python-3.10%2B-316789?style=flat-square"></a>
  <a href="LICENSE"><img alt="MIT licence for BulkBridge code" src="https://img.shields.io/badge/code-MIT-576978?style=flat-square"></a>
</p>

<p align="center">
  <a href="https://kangboming.github.io/BulkBridge/"><strong>Launch BulkBridge</strong></a> &nbsp; · &nbsp;
  <a href="docs/browser.md">Input guide</a> &nbsp; · &nbsp;
  <a href="docs/inference.md">Inference</a> &nbsp; · &nbsp;
  <a href="data/README.md">Datasets</a> &nbsp; · &nbsp;
  <a href="docs/training.md">Training</a> &nbsp; · &nbsp;
  <a href="#benchmarks">Benchmarks</a> &nbsp; · &nbsp;
  <a href="#citation-and-contact">Citation &amp; contact</a>
</p>

**BulkBridge** estimates relative protein abundance for a single human bulk RNA-seq profile or a batch of samples. Choose a paired RNA–protein reference, then supply RNA alone for each new sample. Each output is a protein-specific z score relative to the selected reference.

[![BulkBridge architecture. A frozen BulkFormer encoder provides a contextual representation of the target gene. A separate TabPFN regressor combines this representation with RNA principal components to predict each protein.](assets/architecture.png)](assets/architecture.pdf)

**How it works.** For each target, the frozen BulkFormer-147M encoder represents its encoding gene in the context of the sample’s transcriptome. BulkBridge combines this 640-dimensional representation with RNA principal components fitted on the reference. A separate TabPFN-3.5 regressor uses the observed reference measurements for each protein. [Architecture PDF](assets/architecture.pdf)

## Get started

| Goal | Guide |
| :--- | :--- |
| Predict proteins online with a new RNA matrix | [Open the web app](https://kangboming.github.io/BulkBridge/) · [Input guide](docs/browser.md) |
| Compare samples and export a heatmap | [Try a heatmap](https://kangboming.github.io/BulkBridge/#example) · [Results guide](docs/browser.md#interpret-and-export-results) |
| Look up a protein’s tenfold OOF Pearson correlation | [Search proteins](https://kangboming.github.io/BulkBridge/#performance) · [Per-protein scores](benchmarks/per-protein/) · [Download TSV](https://raw.githubusercontent.com/KangBoming/BulkBridge/main/benchmarks/per-protein/per-protein-oof.tsv) |
| Process RNA on your own GPU | [Run the local browser app](docs/browser.md#prepare-a-reference-once) |
| Predict proteins for a new study or a full target panel | [Prepare inputs and run inference](docs/inference.md) |
| Reproduce the tenfold evaluation | [Training tutorial](docs/training.md) · [Fold assignments](benchmarks/) · [Scoring](docs/evaluation.md) |

```bash
git clone https://github.com/KangBoming/BulkBridge.git
cd BulkBridge
python -m pip install -e '.[web,data,predict]'
```

The [web app](https://kangboming.github.io/BulkBridge/) runs on a shared research GPU. Select **Load example** and **Run prediction** to try the full workflow without installing software. **View example results** opens precomputed predictions even when the GPU is unavailable. Use only public, non-sensitive research data that you have permission to submit.

**Human bulk RNA-seq only.** The app accepts raw gene counts, TPM, ln(1 + TPM), log₂(1 + TPM), RPKM and FPKM. Microarray intensities are unsupported. Choose 1–32 proteins or the full panel of the selected reference. The web app offers three benchmarked references and [15 exploratory cancer references](docs/exploratory-references.md). Save your private job link and download results within 24 hours of completion. See the [RNA-seq input guide](docs/browser.md#prepare-rna-seq-input) for normalization and coverage requirements.

For local prediction, install the [BulkFormer and TabPFN checkpoints and GPU dependencies](docs/inference.md#installation-and-weights). Both interfaces accept CSV and TSV matrices, display relative abundance by sample and export selected predictions.

<details>
<summary><strong>Preview the browser app with a synthetic RNA query</strong></summary>

[![Local BulkBridge browser interface with RNA upload, reference selection and protein search.](assets/browser-setup.png)](docs/browser.md)

[![Compare two synthetic samples on the ProCan scale, with a tenfold OOF Pearson correlation for each protein.](assets/browser-heatmap.png)](https://kangboming.github.io/BulkBridge/#example)

</details>

<details>
<summary><strong>Check the input and PCA workflow on CPU</strong></summary>

The synthetic example needs only the core package. It fits PCA on 65 synthetic reference profiles and projects two new profiles.

```bash
python -m pip install -e .
python examples/make_example.py demo-output
bulkbridge project --reference-rna demo-output/reference.tsv \
    --query-rna demo-output/query.tsv --rank 32 --out demo-output/pca.npz
```

[Run the same example through both frozen models](docs/inference.md#run-an-example) · [Expected predictions](examples/expected-predictions.tsv)

</details>

## Reference cohorts

Each reference is fitted independently. Select a cohort that reflects the query samples and the protein measurement scale of interest.

| Reference | Biological material | RNA profiles | RNA PCs | Proteins available for inference |
| :--- | :--- | ---: | ---: | ---: |
| [ProCan](https://doi.org/10.1016/j.ccell.2022.06.010) | 944 cancer cell lines | 944 | 192 | 4,145 |
| [CCLE](https://doi.org/10.1016/j.cell.2019.12.023) | 367 cancer cell lines | 374 | 192 | 7,895 |
| [Fudan iCCA](https://doi.org/10.1016/j.ccell.2021.12.006) | 208 intrahepatic cholangiocarcinomas | 208 | 186 | 5,639 |

For a single gene, open **Protein performance** in the web app. The [17,759 held-out estimates](benchmarks/per-protein/) measure how well BulkBridge tracks each protein across samples in its own study. Transfer to a different cohort can give different results.

The web app also offers [15 exploratory patient references](docs/exploratory-references.md) from CPTAC, TCGA and Beat AML. Each has its own RNA projection and protein scale. Tenfold performance with BulkFormer-147M is unavailable for these additional panels.

The counts above use the full paired reference and its coverage criteria. The benchmark below uses the common scoring panel from ten held-out folds. Protein eligibility can differ between these settings.

[Training bundles](https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0) · [Data sources and checksums](data/README.md) · [Two-protein example](docs/training.md#4-fit-the-protein-specific-predictors)

<details>
<summary><strong>Reproduce the ProCan benchmark from the released inputs</strong></summary>

Set `BULKFORMER_SOURCE`, `BULKFORMER_WEIGHTS` and `TABPFN_WEIGHTS` as described in the [training guide](docs/training.md). Run from the repository root.

```bash
run=work/procan
d="$run/data"
python data/prepare.py --cohort procan --out "$d"
bulkbridge encode --rna "$d/rna.tsv.gz" --targets "$d/targets.txt" \
    --bulkformer-dir "$BULKFORMER_SOURCE" --checkpoint "$BULKFORMER_WEIGHTS" --out "$run/context"
bulkbridge fold-pca --data "$d" --out "$run/pca"
bulkbridge train-oof --data "$d" --context "$run/context" --pca-dir "$run/pca" \
    --checkpoint "$TABPFN_WEIGHTS" --out "$run/fits"
bulkbridge pool-oof --data "$d" --runs "$run/fits" --out "$run/oof"
python examples/score_oof.py --measured "$run/oof/measured.tsv.gz" \
    --predicted "$run/oof/predicted.tsv.gz" --groups "$d/groups.tsv"
```

</details>

## Benchmarks

**How well does a protein’s predicted abundance track its measured variation across samples?** We pooled tenfold out-of-fold predictions, computed Pearson correlation separately for each protein and averaged across proteins. Replicate profiles from one cell line stayed in the same fold. Error bars show 95% bootstrap confidence intervals.

[![Mean per-protein Pearson correlations across held-out samples. BulkBridge achieved 0.561 in ProCan, 0.592 in CCLE and 0.684 in Fudan iCCA.](assets/benchmark.png)](benchmarks/held-out-performance.tsv)

[Download Pearson r, Q² and 95% intervals](benchmarks/held-out-performance.tsv) · [Evaluation and cross-cohort transfer](docs/evaluation.md)

<details>
<summary><strong>Compare Pearson <em>r</em> and Q² for all methods</strong></summary>

Each cell reports **Pearson r / Q²**. Protein standardization uses the training fold. The direct RNA control gives a correlation only. The single-transcript OLS control predicts on the protein scale.

| Method | ProCan | CCLE | Fudan iCCA |
| :--- | ---: | ---: | ---: |
| **BulkBridge** | **0.561 / 0.344** | **0.592 / 0.370** | **0.684 / 0.487** |
| DeepGxP (MS) | 0.485 / 0.236 | 0.495 / 0.240 | 0.620 / 0.397 |
| STRING-OLS | 0.439 / 0.220 | 0.507 / 0.242 | 0.578 / −0.173 |
| Flexynesis | 0.462 / 0.210 | 0.426 / 0.171 | 0.553 / 0.312 |
| MOSA | 0.414 / 0.158 | 0.420 / 0.182 | 0.483 / 0.240 |
| T2Pdecoder | 0.381 / 0.115 | 0.367 / 0.090 | 0.313 / 0.109 |
| Own RNA (OLS) | 0.351 / 0.162 | 0.455 / 0.257 | 0.492 / 0.304 |
| Own RNA (r) | 0.352 / — | 0.463 / — | 0.498 / — |

</details>

## Citation and contact

Boming Kang and Qinghua Cui. *BulkBridge: a unified framework for translating bulk transcriptomes into proteomes using contextual gene representations.* [Software citation](CITATION.cff)

**Correspondence** · Prof. Qinghua Cui · [cuiqinghua@bjmu.edu.cn](mailto:cuiqinghua@bjmu.edu.cn)<br>
**Software support** · [GitHub Issues](https://github.com/KangBoming/BulkBridge/issues)

BulkBridge code is released under the [MIT licence](LICENSE). [Reference datasets](data/README.md), [BulkFormer](https://github.com/KangBoming/BulkFormer) and [TabPFN-3.5](https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE) retain their respective terms.
