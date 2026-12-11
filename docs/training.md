# Train BulkBridge on paired RNA and protein data

This walkthrough reproduces the protein-specific training and tenfold out-of-fold (OOF) evaluation. ProCan, CCLE and Fudan iCCA are three separately fitted reference cohorts. To apply the full ProCan reference to a new transcriptome, see the last section.

## 1. Install the software and obtain the two checkpoints

```bash
git clone --branch v0.2.0 https://github.com/KangBoming/BulkBridge.git
cd BulkBridge
python -m pip install -e '.[data,predict]'
```

The encoder needs the original BulkFormer source, graph files and PyTorch Geometric dependencies. The cell-line CUDA projection needs CuPy and the patient projection needs RAPIDS cuML. The regression step uses TabPFN 9.2.0. See the [tested versions, weight downloads and SHA-256 digests](inference.md#installation-and-weights). You can install BulkBridge in separate environments for the encoder, RAPIDS and TabPFN and reuse the output directory between commands.

```bash
export BULKFORMER_SOURCE=/path/to/BulkFormer
export BULKFORMER_WEIGHTS=/path/to/bulkformer_147M.pt
export TABPFN_WEIGHTS=/path/to/tabpfn-v3.5-20260909.safetensors
```

## 2. Prepare the cohort

Choose `procan`, `ccle` or `fudan-icca`. Run the three cohorts separately. The preparation script downloads the cohort bundle and the required original assay files, aligns sample and gene identifiers and verifies both training matrices. Subsequent preparations reuse the download cache.

```bash
cohort=procan
run="work/$cohort"
d="$run/data"
python data/prepare.py --cohort "$cohort" --cache downloads --out "$d"
```

The output contains paired RNA and protein tables, fold assignments, biological identity groups, target identifiers and the common evaluation mask. The RNA unit is ln(1 + TPM) after harmonization on the registered gene axis. RNA, protein and matrix provenance are described in the [data guide](../data/README.md).

## 3. Encode the samples and fit training-fold PCA

```bash
bulkbridge encode --rna "$d/rna.tsv.gz" --unit ln1p-tpm \
    --targets "$d/targets.txt" --bulkformer-dir "$BULKFORMER_SOURCE" \
    --checkpoint "$BULKFORMER_WEIGHTS" --out "$run/context"

bulkbridge fold-pca --data "$d" --backend cuda --out "$run/pca"
```

The frozen BulkFormer encoder processes each RNA profile independently. Its cache can be shared across folds. Allow approximately 9.4 GiB (ProCan), 7.1 GiB (CCLE) or 2.8 GiB (Fudan iCCA) for the float32 context array alone. In contrast, RNA feature filtering, imputation, standardization and PCA are fitted separately inside every training fold. The release specifies 192 principal components for the two cell-line cohorts and 186 for iCCA. All profiles from one biological identity share a test fold.

## 4. Fit the protein-specific predictors

```bash
bulkbridge train-oof --data "$d" --context "$run/context" \
    --pca-dir "$run/pca" --checkpoint "$TABPFN_WEIGHTS" \
    --device cuda --out "$run/fits"
```

For each eligible protein, training pairs the 640-dimensional target-gene representation and the sample's RNA component scores with measured protein abundance. Each training fold provides the protein mean and standard deviation used for both the fit and the held-out evaluation. TabPFN calls `.fit()` on those labeled reference examples and predicts the test profiles with eight ensemble members. The pretrained neural-network weights stay frozen. Repeating the command resumes from completed protein blocks. Use `--fold 1` through `--fold 10` to fit a specific fold or to distribute distinct folds across GPUs.

**Two-protein run.** To test the pipeline with real measurements before encoding the full panel, write the target IDs for CFL1 and LGALS1. Use a fresh output directory for the reduced run. It can reuse the same RNA PCA cache.

```bash
awk -F '\t' 'NR > 1 && ($3 == "CFL1" || $3 == "LGALS1") {print $1}' \
    "$d/targets.tsv" > "$run/two-genes.txt"
bulkbridge encode --rna "$d/rna.tsv.gz" --targets "$run/two-genes.txt" \
    --bulkformer-dir "$BULKFORMER_SOURCE" --checkpoint "$BULKFORMER_WEIGHTS" \
    --out "$run/two-gene-context"
bulkbridge train-oof --data "$d" --context "$run/two-gene-context" \
    --pca-dir "$run/pca" --targets "$run/two-genes.txt" \
    --checkpoint "$TABPFN_WEIGHTS" --out "$run/two-gene-fits"
```

## 5. Pool the held-out predictions and score them

```bash
bulkbridge pool-oof --data "$d" --runs "$run/fits" --out "$run/oof"
python examples/score_oof.py --measured "$run/oof/measured.tsv.gz" \
    --predicted "$run/oof/predicted.tsv.gz" --groups "$d/groups.tsv"
```

For the two-protein example, substitute `"$run/two-gene-fits"` and `"$run/two-gene-oof"` above. Pooling checks the identity, target order and test rows of each fold. It writes one prediction per held-out sample and eligible target. The measured table contains training-fold-standardized values only for entries on the published comparison mask. The scoring command reports mean per-protein Pearson *r* and Q² across samples and mean within-sample scores across proteins. The published whole-profile scores use the full comparison panel. [Evaluation definitions and release benchmarks](evaluation.md)

For release verification, the two-protein example was run on all ten folds of each cohort using the registered contextual embeddings and newly fitted PCA projections. Against the archived per-sample predictions, the maximum absolute differences were 0 in ProCan, 0.00283 protein z-score units in CCLE, and 0 in Fudan iCCA. The smallest correlation between rerun and archived predictions for these six protein–cohort pairs exceeded 0.9999998. Input reconstruction was tested with Python 3.12.7, NumPy 2.0.2, pandas 2.2.3 and openpyxl 3.1.5.

## Use all paired samples to predict a new transcriptome

Start with the full target context created in step 3. Supply `query.tsv` with the same RNA units and gene identifiers as the reference. These commands fit the PCA projection and condition the regressors on the full ProCan reference. For CCLE use its own reference directory. For Fudan iCCA set `--mode patient --rank 186`.

```bash
bulkbridge encode --rna query.tsv --unit ln1p-tpm --targets "$d/targets.txt" \
    --bulkformer-dir "$BULKFORMER_SOURCE" --checkpoint "$BULKFORMER_WEIGHTS" \
    --out "$run/query-context"
bulkbridge project --reference-rna "$d/rna.tsv.gz" --query-rna query.tsv \
    --groups "$d/groups.tsv" --mode cell-line --rank 192 --backend cuda \
    --out "$run/full-reference-pca.npz"
bulkbridge predict --reference-rna "$d/rna.tsv.gz" --query-rna query.tsv \
    --protein "$d/protein.tsv.gz" --groups "$d/groups.tsv" \
    --reference-context "$run/context" --query-context "$run/query-context" \
    --pca "$run/full-reference-pca.npz" --checkpoint "$TABPFN_WEIGHTS" \
    --out "$run/query-protein-z.tsv"
```

Output values are protein-specific standard deviation units relative to the training reference. Keep the reference RNA, measured labels, preprocessing settings and contextual embeddings for future inference.
