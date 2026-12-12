# Exploratory cancer references

These 15 references extend the paired RNA–protein datasets available for research with BulkBridge. **None has a completed tenfold out-of-fold evaluation with BulkFormer-147M.** The sample and protein counts describe the reference panels. They do not measure predictive accuracy.

Choose a reference that matches the tumor type, specimen and assay as closely as possible. A score of +1 indicates one reference standard deviation above the mean for that protein. Compare scores for the **same protein within one reference**. Different assays, reference pools and study populations can shift the scale. These estimates are for research only.

| Reference | Patients | Proteins | Data sources | Measurement and interpretation |
|---|---:|---:|---|---|
| CPTAC · Pancreatic ductal adenocarcinoma | 139 | 7,618 | [PDC000270][pdac], [Cao et al.](https://doi.org/10.1016/j.cell.2021.08.023) | One pooled protein reference. RNA includes 134 RSEM and 5 STAR profiles. |
| CPTAC · Breast cancer | 122 | 8,744 | [PDC000120][brca], [Krug et al.](https://doi.org/10.1016/j.cell.2020.10.036) | One prospective protein report. One RNA profile was recovered from author-reported FPKM alongside 121 RSEM profiles. |
| TCGA · Breast cancer (iTRAQ) | 105 | 8,291 | [TCGA-BRCA][tcga], [PDC000173][mertins], [Mertins et al.](https://www.nature.com/articles/nature18003) | Unshared-peptide ratios to an internal reference. RNA and proteomics match by participant and tissue, with separate assay aliquots. |
| CPTAC · Lung adenocarcinoma | 111 | 9,174 | [PDC000153][luad] | The reference pool combines tumor and adjacent tissue. The paired profiles used here are tumors. |
| CPTAC · Lung squamous cell carcinoma | 110 | 9,656 | [PDC000234][lscc] | Ratios use the study-wide squamous tumor reference. Analyze separately from lung adenocarcinoma. |
| CPTAC · Head and neck squamous cell carcinoma | 110 | 8,285 | [PDC000221][hnscc] | Ratios use the head and neck study pool. They do not share the lung squamous reference. |
| CPTAC · Colon adenocarcinoma | 96 | 5,924 | [PDC000116][coad] | Protein ratios use the ColonRef pool. This reference covers colon tumors. |
| CPTAC · High-grade serous ovarian carcinoma | 82 | 7,140 | [PDC000118][ov], [McDermott et al.](https://doi.org/10.1016/j.xcrm.2020.100004) | One protein report with a PNNL–JHU reference. RNA includes 56 RSEM and 26 STAR profiles. |
| CPTAC · Endometrial cancer | 225 | 9,542 | [PDC000125][ucec1], [PDC000439][ucec2] | The two batches share a reference aliquot and use CDAP ratios. TMT10 and TMT11 platforms and RNA quantification differ between batches. |
| CPTAC · Clear cell renal cell carcinoma (DIA) | 186 | 5,129 | [PDC000200][dia1], [PDC000411][dia2], [Li et al.](https://pubmed.ncbi.nlm.nih.gov/36563681/) | Author-reported label-free DIA intensities on a log₂ scale. The two study batches contribute 93 patients each. |
| CPTAC · Clear cell renal cell carcinoma (TMT) | 110 | 7,865 | [PDC000127][tmt] | Ratios use a pooled TMT reference. This cohort shares 93 patients with the DIA reference and cannot serve as an independent validation cohort for it. |
| CPTAC · Glioblastoma (discovery) | 99 | 9,106 | [PDC000204][gbm1] | Protein ratios use the discovery pool. The confirmatory cohort uses a different reference. |
| CPTAC · Glioblastoma (confirmation) | 67 | 9,844 | [PDC000446][gbm2] | CDAP protein ratios use the confirmatory pool. The relatively small cohort limits generalization. |
| CPTAC · Cutaneous melanoma | 120 | 10,714 | [PDC000735][skcm1], [PDC000736][skcm2] | Both batches share a reference aliquot. The cohort includes primary and metastatic tumors. |
| Beat AML · Acute myeloid leukemia | 129 | 8,321 | [Beat AML 2.0 RNA][beat], [PDC000477][aml], [proteogenomic study](https://pmc.ncbi.nlm.nih.gov/articles/PMC10829797/) | CDAP ratios use the Beat AML universal reference. The panel includes bone marrow and peripheral blood, with 40 samples annotated as post-treatment. |

## How the panels were assembled

Each reference contains one paired profile per patient. Across the 15 references, 1,811 profiles correspond to 1,718 distinct patient identities after accounting for the overlap between renal cancer assays.

RNA profiles were aligned to 19,973 human genes and expressed as ln(1 + TPM) on this gene set. Counts were adjusted for gene length before normalization. The protein panel requires an unambiguous [HGNC](https://www.genenames.org/) gene assignment, a matching BulkFormer gene and measured cognate RNA in the reference. Each protein had observed values in at least 80% of patients and at least 20 observations, with nonzero variation, in the full reference and in every training fold. Missing protein measurements were excluded from the corresponding fits. These checks establish coverage only.

## Sources and reuse

The National Cancer Institute Clinical Proteomic Tumor Analysis Consortium (CPTAC) generated the CPTAC data used here. Study links identify the underlying experiments. Several panels use University of Michigan protein reports and Broad RSEM expression from the [CPTAC pan-cancer release](https://doi.org/10.5281/zenodo.8394329). The TCGA breast reference combines open [Genomic Data Commons](https://portal.gdc.cancer.gov/) RNA quantification with the published proteome archived in [BioStudies S-BSST1423](https://www.ebi.ac.uk/biostudies/studies/S-BSST1423). The Beat AML RNA inputs are publicly released gene counts from the study authors.

Please acknowledge the relevant studies, datasets and repositories, follow the [PDC data use guidelines](https://pdc.cancer.gov/pdc/data-use-guidelines) and [GDC access policies](https://gdc.cancer.gov/access-data/data-access-policies), and never attempt to identify participants. The [Beat AML RNA release][beat] and the cited CPTAC pan-cancer release use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The alignment, filtering and transformations above describe the changes made for BulkBridge. The software license does not cover third-party data. This guide provides aggregate panel information only.

[pdac]: https://pdc.cancer.gov/pdc/study/PDC000270
[brca]: https://pdc.cancer.gov/pdc/study/PDC000120
[tcga]: https://portal.gdc.cancer.gov/projects/TCGA-BRCA
[mertins]: https://pdc.cancer.gov/pdc/study/PDC000173
[luad]: https://pdc.cancer.gov/pdc/study/PDC000153
[lscc]: https://pdc.cancer.gov/pdc/study/PDC000234
[hnscc]: https://pdc.cancer.gov/pdc/study/PDC000221
[coad]: https://pdc.cancer.gov/pdc/study/PDC000116
[ov]: https://pdc.cancer.gov/pdc/study/PDC000118
[ucec1]: https://pdc.cancer.gov/pdc/study/PDC000125
[ucec2]: https://pdc.cancer.gov/pdc/study/PDC000439
[dia1]: https://pdc.cancer.gov/pdc/study/PDC000200
[dia2]: https://pdc.cancer.gov/pdc/study/PDC000411
[tmt]: https://pdc.cancer.gov/pdc/study/PDC000127
[gbm1]: https://pdc.cancer.gov/pdc/study/PDC000204
[gbm2]: https://pdc.cancer.gov/pdc/study/PDC000446
[skcm1]: https://pdc.cancer.gov/pdc/study/PDC000735
[skcm2]: https://pdc.cancer.gov/pdc/study/PDC000736
[beat]: https://github.com/biodev/beataml2.0_data
[aml]: https://pdc.cancer.gov/pdc/study/PDC000477
