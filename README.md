<h1 align="center">BulkBridge</h1>

<p align="center"><strong>Translate bulk transcriptomes into relative protein abundance profiles.</strong></p>

<p align="center">
  <a href="https://github.com/KangBoming/BulkBridge/releases/tag/v0.1.0"><img alt="Software release v0.1.0" src="https://img.shields.io/badge/release-v0.1.0-487795?style=flat-square"></a>
  <a href="LICENSE"><img alt="BulkBridge code is MIT licensed" src="https://img.shields.io/badge/license-MIT-77664e?style=flat-square"></a>
</p>

<p align="center"><a href="#model-architecture">Architecture</a> &nbsp;·&nbsp; <a href="#performance">Benchmarks</a> &nbsp;·&nbsp; <a href="#quick-start">Quick start</a> &nbsp;·&nbsp; <a href="docs/inference.md">Inference guide</a></p>

For each protein, BulkBridge combines the contextual representation of its encoding gene with principal component scores from the same RNA profile. A protein-specific TabPFN regressor uses a paired RNA–protein reference to estimate relative abundance in a new sample.

## Model architecture

[![BulkBridge Figure 1. Panel a compares within-sample and across-sample correlations. Panel b shows frozen BulkFormer target-gene embeddings combined with reference RNA principal components and a per-protein TabPFN regressor.](assets/figure-1.png)](assets/figure-1.pdf)

*Figure 1 from the manuscript.* **a**, Two axes for comparing predicted and measured protein abundance. **b**, The prediction pathway from bulk RNA to a protein-specific abundance score. Select the figure to open the vector PDF.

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

## Quick start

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
