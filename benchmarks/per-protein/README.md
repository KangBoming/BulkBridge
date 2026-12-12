# Per-protein performance in held-out samples

[Download the table](per-protein-oof.tsv) to look up the performance of an
individual protein in a reference cohort. Match `cohort` and `gene_id` together.
The table contains one row per evaluated protein and cohort, with its Ensembl
gene ID, gene symbol, HGNC identifier and pooled tenfold out-of-fold (OOF) scores.

| Reference | Profiles | Independent identities | Proteins scored | n per protein | Mean Pearson r | Mean Q² |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| ProCan | 944 | 944 | 4,187 | 50–944 | 0.560707 | 0.343537 |
| CCLE | 374 | 367 | 7,960 | 20–367 | 0.592146 | 0.369645 |
| Fudan iCCA | 208 | 208 | 5,612 | 208 | 0.684243 | 0.486820 |

The scores come from the BulkFormer-147M and TabPFN-3.5 evaluations in
Figures 2–4. Each protein-specific regressor used 640 contextual features and
192 RNA principal components for cell lines or 186 for patients. Each held-out
prediction and matched measurement is on the corresponding training fold's
protein z scale. Scores use the common evaluation mask for each cohort. They
summarize performance across samples in the reference study. They provide no
sample-specific prediction interval or measure of transfer to another cohort.

- `n` counts distinct cell lines or patients with an evaluable measurement and
  prediction for that protein. Replicate profiles share a fold and divide one
  identity's unit weight equally among its evaluable profiles.
- `pearson_r` is the weighted Pearson correlation between measured and predicted
  abundance after pooling all held-out observations for one protein.
- `q2` is one minus the weighted sum of squared prediction errors divided by the
  weighted sum of squared measured z scores. The reference predictor is the
  training-fold mean, which has a z score of zero.

A protein can meet measurement coverage thresholds in only a subset of folds.
Fitting on all available samples gives a separate target set with 4,145 ProCan,
7,895 CCLE and 5,639 Fudan iCCA proteins. The 27 additional Fudan targets lack
a score on the common benchmark panel. Missing scores are unavailable.

## Reproduce the summary

Follow the [full-panel training guide](https://github.com/KangBoming/BulkBridge/blob/v0.2.0/docs/training.md)
through the pooling step for all three cohorts. Run the following command in an
environment with BulkBridge installed, with `build.py` in the working directory.
The script reads `work/<cohort>/data/` and the measured and predicted tables in
`work/<cohort>/oof/` for `procan`, `ccle` and `fudan-icca`.

```bash
python build.py --work work --out per-protein-oof.tsv
```

The released table uses the original pooled predictions. Recomputing both
metrics from the archived folds reproduced all 17,759 rows to within 10⁻⁹.
The average over proteins matches the [published cohort scores](https://github.com/KangBoming/BulkBridge/blob/v0.2.0/benchmarks/held-out-performance.tsv).
Fresh model runs can differ slightly with numerical precision and software versions.
The table contains only aggregate scores and public gene annotations.

SHA-256 of the released TSV

`6dd3b3f6a6d8f970053b65bdb06bc9c1fcd7abade940c5ebe4bf99ad7b3dd3d0`
