# Predicting proteins in new bulk RNA profiles

BulkBridge needs paired RNA and protein in the reference cohort. A query can contain a single new RNA profile. Protein targets are the measured reference proteins mapped to their encoding genes.

## Installation and weights

1. Install BulkBridge with `python -m pip install -e '.[predict]'`. The reported run used Linux, Python 3.12, PyTorch 2.5.1 with CUDA 12.4 and TabPFN 9.2.0.
2. Check out the [original BulkFormer source](https://github.com/KangBoming/BulkFormer/tree/5bcf5b99e799cd55f41e4d6fe8200b2cdf3d9589). Use the linked revision and download the original 147M checkpoint from its [model instructions](https://github.com/KangBoming/BulkFormer/blob/5bcf5b99e799cd55f41e4d6fe8200b2cdf3d9589/model/README.md). Place `bulkformer_gene_info.csv`, `G_tcga.pt` and `G_tcga_weight.pt` in the source's `data/` directory. The authors provide these in [Zenodo](https://doi.org/10.5281/zenodo.15744294).
3. Install the encoder's matching PyTorch Geometric extensions. The tested setup used `torch-geometric==2.6.1`, `torch-sparse==0.6.18`, `torch-scatter==2.1.2` and `performer-pytorch==1.1.4`. Install wheels matching your PyTorch and CUDA versions using the [PyG installation guide](https://pytorch-geometric.readthedocs.io/en/latest/install/installation.html).
4. Obtain `tabpfn-v3.5-20260909.safetensors` from [Prior Labs](https://huggingface.co/Prior-Labs/tabpfn_3_5) under their access terms. Keep the files on your machine and supply their paths. Install CuPy for the reported CUDA cell-line PCA. Patient-mode PCA also requires cuML. The reference environment used RAPIDS 25.08 and the matching CUDA toolkit headers. The projection step can be run in a separate RAPIDS environment.

| File | SHA-256 |
| --- | --- |
| BulkFormer-147M checkpoint | `07b69eed9b74154bf6f98a5632f0b8b685124e90bea32b795f73d9e23d9e9f3f` |
| TabPFN-3.5 checkpoint | `ece4d67eadfea42eb0e610df5189bea60cb7f31073d81e9c7a019b76eacf0be3` |

## Input tables

Supply tab-separated matrices with unique sample identifiers in the first column and unique unversioned human Ensembl gene IDs across the header. The protein table uses the Ensembl identifiers of the encoding genes. Put all reference profiles in both reference tables, representing missing protein measurements as `NA`. Supply protein measurements on a common within-cohort scale, such as the normalized log abundance reported by a single proteomics study. The query requires RNA only. Use human bulk RNA-seq input only. Microarray data are unsupported. Choose `--unit` from `counts`, `rpkm`, `fpkm`, `tpm`, `ln1p-tpm` or `log2p1-tpm`. The [normalization guide](browser.md#prepare-rna-seq-input) describes conversion on the reference gene axis. If you encode a raw count query using `encode --unit counts` with a released ln(1 + TPM) reference, use `--unit ln1p-tpm --query-unit counts` for both `project` and `predict`. This keeps the reference scale unchanged. The optional groups TSV has columns `sample_id` and `group_id`, in that order. Use it to identify replicated cell lines in reference calibration.

## Run an example

From the repository root, generate 65 synthetic reference samples and two query profiles. The compact fixture checks the interface. For a full-vocabulary synthetic example, pass the original gene-information CSV with `--vocabulary`.

```bash
python examples/make_example.py demo-output
bulkbridge project --reference-rna demo-output/reference.tsv \
    --query-rna demo-output/query.tsv --rank 32 --backend numpy \
    --out demo-output/pca.npz
```

To run both frozen models, set the three variables to the paths from installation.

```bash
export BULKFORMER_SOURCE=/path/to/BulkFormer
export BULKFORMER_WEIGHTS=/path/to/bulkformer_147M.pt
export TABPFN_WEIGHTS=/path/to/tabpfn-v3.5-20260909.safetensors
for part in reference query; do
    bulkbridge encode --rna "demo-output/${part}.tsv" \
        --targets demo-output/targets.txt --bulkformer-dir "$BULKFORMER_SOURCE" \
        --checkpoint "$BULKFORMER_WEIGHTS" --out "demo-output/${part}-context"
done
bulkbridge predict --reference-rna demo-output/reference.tsv \
    --query-rna demo-output/query.tsv --protein demo-output/protein.tsv \
    --reference-context demo-output/reference-context --query-context demo-output/query-context \
    --pca demo-output/pca.npz --checkpoint "$TABPFN_WEIGHTS" \
    --out demo-output/predicted.tsv
```

The output has one row per query and one column per target. A value of +1 corresponds to one standard deviation above that protein's reference mean on the fitted scale. Targets below the reference coverage requirements receive `NA`. The formal cell-line configuration uses `--mode cell-line --rank 192 --backend cuda`. The Fudan iCCA projection uses `--mode patient --rank 186` with cuML. The toy rank of 32 fits its smaller reference. For repeated use with the same reference, retain the reference embeddings. The supplied CLI reconstructs each protein's TabPFN context from measured reference rows at prediction time.

The [example output](../examples/expected-predictions.tsv) was generated with the compact input fixture, the two pinned checkpoints and 32 CUDA principal components. The NumPy projection gives close results; rounding can differ between solvers and GPU software versions.
