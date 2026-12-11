# Training datasets

The [v0.2.0 data release](https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0) supports independent training on three reference cohorts. The bundle, original assay files and reconstruction code together reproduce the paired numerical tables used for the formal BulkBridge benchmark.

| Dataset | Paired profiles | Independent identities | Training target columns¹ | Common scoring panel |
| :--- | ---: | ---: | ---: | ---: |
| [ProCan](https://github.com/KangBoming/BulkBridge/releases/download/v0.2.0/procan-training.zip) | 944 | 944 cell lines | 4,194 | 4,187 |
| [CCLE](https://github.com/KangBoming/BulkBridge/releases/download/v0.2.0/ccle-training.zip) | 374 | 367 cell lines | 7,992 | 7,960 |
| [Fudan iCCA](https://github.com/KangBoming/BulkBridge/releases/download/v0.2.0/fudan-icca-training.zip) | 208 | 208 patients | 5,639 | 5,612 |

¹ The training matrix includes the union of eligible targets. Training-fold coverage determines which targets can be fitted in each fold. The last column counts proteins on the published common scoring panel. Each RNA table has 19,973 columns in registered gene order.

## Build a dataset

From a clone of this repository, with Python 3.10 or later:

```bash
python -m pip install -e '.[data]'
python data/prepare.py --cohort procan --cache downloads --out work/procan/data
python data/prepare.py --cohort ccle --cache downloads --out work/ccle/data
python data/prepare.py --cohort fudan-icca --cache downloads --out work/fudan-icca/data
```

Each command verifies the SHA-256 of every input and the exact float32 contents of both reconstructed matrices, including missing entries. You can prepopulate `--cache` with the filenames in [the machine-readable download manifest](sources.json). An output directory is published only after both matrix checks pass. Follow the [training guide](../docs/training.md) to fit or evaluate the model.

| Prepared file | Contents |
| :--- | :--- |
| `rna.tsv.gz` | Samples × unversioned Ensembl gene IDs, ln(1 + TPM) on the aligned gene axis. |
| `protein.tsv.gz` | Samples × encoding gene IDs, measured on the source cohort's protein scale. Missing measurements are `NA`. |
| `folds.tsv`, `groups.tsv` | Sample ID, biological identity and outer test-fold assignment, also a two-column grouping table for scoring. |
| `targets.tsv`, `targets.txt` | Ensembl ID, protein ID, gene symbol, scoring-panel membership, and the ordered list used by the encoder. |
| `score-mask.npz` | Boolean sample-by-target mask for the common evaluation set, with explicit sample and gene axes. |
| `dataset.json` | Cohort dimensions, expected numerical checksums, rank, model mode and seed. |

## Assay sources and contents of the release

**ProCan proteomics.** The ProCan bundle contains the normalized, gene-mapped measured protein table used for training. It also includes stable source identifiers and selection metadata. The authors' release is licensed under CC BY 4.0. [Gonçalves, Poulos, Cai et al., ProCan-DepMapSanger v1](https://doi.org/10.6084/m9.figshare.19345397.v1)

**CCLE proteomics.** The CCLE bundle includes the channel-to-sample map, protein-to-gene mapping and original observation mask. The preparation script retrieves the corrected normalized table directly from the Gygi laboratory and combines technical channels using the archived mapping. [Nusinow et al., Cell](https://doi.org/10.1016/j.cell.2019.12.023) · [Authors' normalized matrix](https://gygi.hms.harvard.edu/data/ccle/protein_quant_current_normalized.csv.gz)

**Cell-line RNA.** The main source is the 23 March 2026 merged Sanger/Broad RSEM release from Cell Model Passports (921 ProCan and 369 CCLE profiles). The [RNA source asset](https://github.com/KangBoming/BulkBridge/releases/download/v0.2.0/sanger-rsem-20260323.zip) includes the complete original gene-level CSV and a source notice. It retains the source licence (CC BY-NC-ND 4.0). Feature mapping, normalization and matrix assembly take place locally. [Cell Model Passports downloads](https://cellmodelpassports.sanger.ac.uk/downloads) · [Sanger data usage policy](https://depmap.sanger.ac.uk/documentation/data-usage-policy/)

**Additional cell-line RNA.** The other 23 ProCan profiles and 5 CCLE profiles have sample-level source mappings in their respective bundles. The script retrieves the registered GDSC and Genentech cell-line RNA count tables and the archival CCLE RSEM TPM table. The bundles include five additional harmonized profiles with their original measurement identifiers: two quantified from public sequencing reads, two from NCI CellMiner and one from DepMap Public 24Q2. [E-MTAB-3983](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-3983) · [E-MTAB-2706](https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-2706) · [CCLE RNA](https://sites.broadinstitute.org/ccle/datasets) · [ERR6685583](https://www.ebi.ac.uk/ena/browser/view/ERR6685583) · [SRR23620575](https://www.ncbi.nlm.nih.gov/sra/SRR23620575) · [CellMiner](https://discover.nci.nih.gov/cellminer/) · [DepMap](https://depmap.org/portal/download/all/)

**Fudan iCCA.** The bundle provides paired specimen column keys, pseudonymous sample identifiers, gene mappings, fold assignments and masks. The script obtains the RNA and protein abundances from the authors' public Supplementary Table S1 (sheets S1C and S1D). It reconstructs the 208 paired specimens and the original complete-measurement protein panel before applying the registered gene axis. [Dong et al., Cancer Cell](https://doi.org/10.1016/j.ccell.2021.12.006) · [Publisher's workbook](https://ars.els-cdn.com/content/image/1-s2.0-S1535610821006590-mmc2.xlsx)

The [Expression Atlas source archive](https://github.com/KangBoming/BulkBridge/releases/download/v0.2.0/expression-atlas-counts.zip) contains both complete, unmodified count matrices with their source attribution. The preparation script extracts the required study and verifies its original checksum. [Expression Atlas usage and attribution](https://www.ebi.ac.uk/gxa/licence.html)

The [MIT licence](../LICENSE) covers the BulkBridge software. Numerical assay data and third-party checkpoints retain their source terms. Cite the originating studies when using the cohort data.
