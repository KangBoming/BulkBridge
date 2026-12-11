<h1 align="center">BulkBridge</h1>

<p align="center"><strong>Translate bulk transcriptomes into relative protein abundance profiles.</strong></p>

<p align="center">
  <a href="https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0"><img alt="Software and training data v0.2.0" src="https://img.shields.io/badge/release-v0.2.0-487795?style=flat-square"></a>
  <a href="LICENSE"><img alt="BulkBridge code is MIT licensed" src="https://img.shields.io/badge/license-MIT-77664e?style=flat-square"></a>
</p>

<p align="center"><a href="#model-architecture">Architecture</a> &nbsp;·&nbsp; <a href="#performance">Benchmarks</a> &nbsp;·&nbsp; <a href="data/README.md">Training data</a> &nbsp;·&nbsp; <a href="docs/training.md">Training guide</a> &nbsp;·&nbsp; <a href="docs/inference.md">Inference</a> &nbsp;·&nbsp; <a href="#contact">Contact</a></p>

For each protein, BulkBridge combines the contextual representation of its encoding gene with principal component scores from the same RNA profile. A protein-specific TabPFN regressor uses a paired RNA–protein reference to estimate relative abundance in a new sample.

## Model architecture

[![BulkBridge architecture. A frozen BulkFormer encoder provides a sample-specific representation of the target gene. RNA principal components and the target representation are passed to a protein-specific TabPFN regressor.](assets/architecture.png)](assets/architecture.pdf)

## Performance

How closely does each protein’s predicted abundance track its measured variation across held-out cell lines or patients? The table shows mean per-protein Pearson correlation after pooling tenfold out-of-fold predictions. The strongest comparator is identified separately in each cohort.

| Cohort | Independent samples | Proteins | BulkBridge r | Best comparator (r) | Δr |
| :--- | ---: | ---: | ---: | :--- | ---: |
| ProCan | 944 | 4,187 | **0.561** | DeepGxP (MS) · 0.485 | +0.076 |
| CCLE | 367 | 7,960 | **0.592** | STRING-OLS · 0.507 | +0.085 |
| Fudan iCCA | 208 | 5,612 | **0.684** | DeepGxP (MS) · 0.620 | +0.064 |

CCLE included 374 profiles from 367 distinct cell lines. Replicates stayed in the same fold. Protein z scores were defined from the training fold. Δr is the absolute difference between mean correlations.

<details>
<summary><strong>All methods, including the cognate RNA controls</strong></summary>

Each cell reports **Pearson r / Q²** across samples, averaged over proteins. The direct RNA control yields a correlation. The single-transcript OLS model also produces abundance-scale predictions for Q².

| Method | ProCan | CCLE | Fudan iCCA |
| :--- | ---: | ---: | ---: |
| **BulkBridge** | **0.561 / 0.344** | **0.592 / 0.370** | **0.684 / 0.487** |
| DeepGxP (MS) | 0.485 / 0.236 | 0.495 / 0.240 | 0.620 / 0.397 |
| STRING-OLS | 0.439 / 0.220 | 0.507 / 0.242 | 0.578 / -0.173 |
| Flexynesis | 0.462 / 0.210 | 0.426 / 0.171 | 0.553 / 0.312 |
| MOSA | 0.414 / 0.158 | 0.420 / 0.182 | 0.483 / 0.240 |
| T2Pdecoder | 0.381 / 0.115 | 0.367 / 0.090 | 0.313 / 0.109 |
| Own RNA (OLS) | 0.351 / 0.162 | 0.455 / 0.257 | 0.492 / 0.304 |
| Own RNA (r) | 0.352 / — | 0.463 / — | 0.498 / — |

[Download aggregate scores and 95% intervals](benchmarks/held-out-performance.tsv)

</details>

## Train on the published cohorts

The release contains training bundles for **ProCan**, **CCLE** and **Fudan iCCA**, including the original fold assignments. The preparation command retrieves the required assay files and verifies the reconstructed RNA and protein matrices against the manuscript inputs.

```bash
git clone --branch v0.2.0 https://github.com/KangBoming/BulkBridge.git
cd BulkBridge
python -m pip install -e '.[data,predict]'
python data/prepare.py --cohort procan --out work/procan/data
```

After installing the two checkpoints, run the following commands from the repository root. The training guide gives the download links, environment variables, GPU setup and a two-protein example.

```bash
d=work/procan/data
bulkbridge encode --rna "$d/rna.tsv.gz" --targets "$d/targets.txt" \
    --bulkformer-dir "$BULKFORMER_SOURCE" --checkpoint "$BULKFORMER_WEIGHTS" --out work/procan/context
bulkbridge fold-pca --data "$d" --out work/procan/pca
bulkbridge train-oof --data "$d" --context work/procan/context --pca-dir work/procan/pca \
    --checkpoint "$TABPFN_WEIGHTS" --out work/procan/fits
bulkbridge pool-oof --data "$d" --runs work/procan/fits --out work/procan/oof
```

[Training and scoring tutorial](docs/training.md) · [Dataset contents and sources](data/README.md) · [Download the release assets](https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0)

## Inference quick start

Install the package and generate the synthetic example. The commands below fit RNA PCA on the reference and project two unseen profiles using NumPy.

```bash
git clone https://github.com/KangBoming/BulkBridge.git
cd BulkBridge
python -m pip install -e .
python examples/make_example.py demo-output
bulkbridge project --reference-rna demo-output/reference.tsv \
    --query-rna demo-output/query.tsv --rank 32 --out demo-output/pca.npz
```

For protein predictions, the [inference guide](docs/inference.md) provides the checkpoint downloads, input formats and complete CUDA commands. It also explains how to use one new transcriptome or a batch. The study used **640 target-gene features**, **192 RNA components** for cell lines or **186 for iCCA**, and **TabPFN-3.5**.

## Citation and software

Boming Kang and Qinghua Cui. *BulkBridge: a unified framework for translating bulk transcriptomes into proteomes using contextual gene representations*. [Software citation](CITATION.cff) · [MIT licence for BulkBridge code](LICENSE). BulkFormer and TabPFN are distributed by their respective developers.

## Contact

For scientific correspondence about BulkBridge, contact **Prof. Qinghua Cui** at [cuiqinghua@bjmu.edu.cn](mailto:cuiqinghua@bjmu.edu.cn).
