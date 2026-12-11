# Evaluation in the manuscript

## Cohorts and units

ProCan consisted of 944 cell lines, CCLE of 374 profiles from 367 cell lines, and the Fudan iCCA reference of 208 patients. The three protein scales were defined independently. The [cell-line fold files](../benchmarks) give the original profile identifier, identity group and outer fold. Public measurements are available from [Sanger/ProCan](https://depmap.sanger.ac.uk/documentation/datasets/proteomics/), [CCLE](https://sites.broadinstitute.org/ccle/datasets) and [Fudan NODE OEP001105](https://www.biosino.org/node/project/detail/OEP001105).

Hold out whole biological identities. Fit protein standardization, RNA preprocessing and PCA on the outer training rows. Run the target-specific head for each protein with observed reference labels. The cell-line training filter requires at least 50 measured identities, at least 70% protein coverage, at least 90% cognate RNA coverage and protein SD above 10⁻⁶. The patient filter requires at least 20 measured patients and at least 80% protein coverage. The full-reference cell-line run used seed 20261021. For outer fold f the seed was 20261021 + 1000 × f. The 192-component choice was developed on 200 ProCan proteins, using the same 10-fold framework. Transfer to the independent cohort provides an additional check after method development.

## Two evaluation axes

**Across samples.** For each protein, calculate the Pearson correlation of its pooled out-of-fold predictions with measured protein abundance, then average across proteins. Duplicate records of the same identity share a total weight of one within that target. Each cell-line target must have at least 20 evaluable identities.

**Within a sample.** Calculate the correlation across measured proteins in a profile on the training-reference z scale, then average over biological identities. Q² uses the training-mean prediction (zero on this scale) as the reference in both directions.

```bash
python examples/score_oof.py --measured measured-fold-z.tsv \
    --predicted predictions-fold-z.tsv --groups sample-groups.tsv
```

The script uses the finite pairs in the supplied matrices. For comparisons across methods, prepare the common mask first. The [aggregate data](../benchmarks/held-out-performance.tsv) include 95% confidence limits. In the manuscript, uncertainty was estimated by resampling the same biological identities jointly across methods 2,000 times.

## Cross-cohort testing

For the source-disjoint population, the ProCan-trained model predicted the 63 nonoverlapping CCLE lines (3,978 proteins; mean across-line r = 0.545). The CCLE-trained model predicted the 640 nonoverlapping ProCan lines (4,015 proteins; r = 0.469). Target outcomes were used for evaluation only. After prediction, 304 shared identities provided calibration anchors for comparing profile correlations and prediction error across protein assays. Exclude each shared target identity from its own anchors when scoring the full target population.

## Implementation check

On the original ProCan fold 1 support, the public BulkFormer adapter reproduced the archived 640-dimensional CFL1 vector exactly for a held-out RNA profile. Reference-only CUDA PCA reproduced the archived scores. Recomputing CFL1 for all 94 held-out profiles with these features gave a maximum absolute difference below 10⁻⁷ reference standard deviations from the archived predictions. NumPy PCA also supports the cell-line workflow. In this check its predictions differed by at most 0.0028 reference standard deviations. The [synthetic example](../examples/make_example.py) exercises encoding, projection and protein inference without requiring cohort records.

## Sources

- [ProCan cell-line proteome](https://doi.org/10.1016/j.ccell.2022.06.010)
- [CCLE proteome](https://doi.org/10.1016/j.cell.2019.12.023)
- [Fudan intrahepatic cholangiocarcinoma cohort](https://doi.org/10.1016/j.ccell.2021.12.006)
- [BulkFormer encoder](https://github.com/KangBoming/BulkFormer)
- [TabPFN implementation](https://github.com/PriorLabs/TabPFN)
