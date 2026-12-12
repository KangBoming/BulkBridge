# Predict proteins in your browser

Select a paired reference, upload one or more human bulk RNA-seq profiles and download predicted protein z scores. [Try the sample comparison](https://kangboming.github.io/BulkBridge/#example) or [look up a protein](https://kangboming.github.io/BulkBridge/#performance) without an upload. The screenshots show the built-in synthetic RNA example processed by the full ProCan model.

## Use the shared research GPU

[Open BulkBridge](https://kangboming.github.io/BulkBridge/) without signing in. **Load example** fills the form with two synthetic profiles. Choose **Run prediction** to submit a new job. **View example results** shows precomputed predictions separately.

**Use human bulk RNA-seq measurements only.** Microarray intensities, probe-level measurements and single-cell matrices are unsupported. The server cannot reliably identify an assay from its numeric values. Confirm the source technology before uploading your file.

| Paired reference | Reference samples | Full panel |
| --- | ---: | ---: |
| ProCan | 944 cell lines | 4,145 proteins |
| CCLE | 374 profiles from 367 cell lines | 7,895 proteins |
| Fudan iCCA | 208 tumors | 5,639 proteins |

The three references above have [per-protein tenfold scores](../benchmarks/per-protein/). The shared web app also offers [15 exploratory cancer references](exploratory-references.md). These panels have undergone input and inference checks. Their predictive accuracy with this model has yet to be evaluated. The precomputed examples use the three benchmarked studies.

Choose **Selected proteins** for 1–32 targets, or **Full panel** for all eligible proteins in the chosen reference. Each protein uses its own measured reference data. Coverage varies across references and is smaller than the complete human proteome. A full panel can take several hours. The service has separate queues for selected and full-panel jobs on the shared research GPU.

The browser encrypts the matrix before sending it through a Gradio connection to the research server. The server decrypts the query to run inference. Submit only public, non-sensitive data approved for this service. Use a suitable local environment for restricted data.

After submission, save the **private job link**. You can close the tab and return from another browser. Anyone with this link can view, cancel or delete your job. Keep it private. Results expire 24 hours after completion. A service restart may interrupt running jobs or remove in-memory results. The connection can be temporarily unavailable during renewal.

## Prepare RNA-seq input

Upload a UTF-8 CSV or TSV file with samples on one axis and human Ensembl gene IDs on the other. Gene ID version suffixes are optional. Include the entire expression profile, even when requesting only a few proteins. Each sample must have at least 10,000 observed reference genes. Use a single unit throughout the file.

| Input | Processing |
| --- | --- |
| Raw gene counts | Divide each count by its gene length in kilobases, scale the observed rates in each sample to sum to one million, then apply ln(1 + TPM). |
| RPKM or FPKM | Rescale the observed values in each sample to sum to one million, then apply ln(1 + TPM). These units already account for length. |
| TPM | Apply ln(1 + TPM). |
| ln(1 + TPM) | Use the supplied values directly. |
| log₂(1 + TPM) | Multiply by ln(2) to obtain ln(1 + TPM). |

The counts, RPKM and FPKM conversions use the observed genes on the 19,973-gene RNA axis from the [training release](https://github.com/KangBoming/BulkBridge/releases/tag/v0.2.0). The packaged [length table](../src/bulkbridge/gene_lengths.tsv.gz) records the union of a gene’s annotated exons in [Ensembl release 107, GRCh38](https://ftp.ensembl.org/pub/release-107/gtf/homo_sapiens/Homo_sapiens.GRCh38.107.gtf.gz). This matches the gene-count preprocessing in [data/prepare.py](../data/prepare.py). The resulting TPM values are estimates. A fixed gene length cannot account for sample-specific isoform use or effective transcript lengths. When compatible gene-level TPM values are already available from the quantifier, use them directly. Supply raw counts, RPKM and FPKM on their linear scales. Preserve missing entries as blanks or `NA` and measured zeros as zero.

## Prepare a reference once

Use the current `main` branch. Follow the [checkpoint and environment instructions](inference.md#installation-and-weights) to set `BULKFORMER_SOURCE`, `BULKFORMER_WEIGHTS` and `TABPFN_WEIGHTS`. The GPU projection needs CuPy for the two cell-line cohorts and cuML for Fudan iCCA. The [training guide](training.md) lists reference cache sizes and dependencies.

```bash
git clone https://github.com/KangBoming/BulkBridge.git
cd BulkBridge
python -m pip install -e '.[web,data,predict]'
cohort=procan
run="work/$cohort"
python data/prepare.py --cohort "$cohort" --out "$run/data"
bulkbridge encode --rna "$run/data/rna.tsv.gz" --unit ln1p-tpm \
    --targets "$run/data/targets.txt" --bulkformer-dir "$BULKFORMER_SOURCE" \
    --checkpoint "$BULKFORMER_WEIGHTS" --out "$run/context"
```

If you have already generated `data/` and `context/`, you can reuse them. The app checks both model hashes, the reference matrices, sample order and target coverage. It uses the paired reference measurements for each query, so the tenfold evaluation files are optional.

## Start a private session

Create a password once in the ignored `work/` directory. Use a private terminal to read it.

```bash
python -c 'import os, secrets; os.umask(0o077); open("work/browser-password", "x").write(secrets.token_urlsafe(18))'
cat work/browser-password
bulkbridge-web --reference work/procan --password-file work/browser-password
```

Open [127.0.0.1:8765](http://127.0.0.1:8765) and sign in as `bulkbridge`. The first launch reads the reference data before the page becomes available. To enable additional prepared cohorts, add `--reference work/ccle` and `--reference work/fudan-icca`. To use a separate RAPIDS environment, install BulkBridge there too and append `--pca-python /path/to/rapids/bin/python`.

For a personal session on your own remote GPU workstation, run the app there and forward the loopback port from your laptop.

```bash
ssh -N -L 127.0.0.1:8765:127.0.0.1:8765 user@your-gpu-host
```

The browser app binds only to the loopback interface. Stop it with Ctrl+C when finished. The [TabPFN-3.5 licence](https://huggingface.co/Prior-Labs/tabpfn_3_5/blob/main/LICENSE) requires a separate commercial licence for hosted services, including free ones. Use this interface for your own non-commercial research.

## Run a prediction

1. Choose **Load example** to try two synthetic profiles, or select a UTF-8 CSV or TSV. Use unique de-identified sample names and human Ensembl gene IDs. The reader accepts either orientation and removes numeric Ensembl version suffixes. Resolve duplicate IDs before upload.
2. Choose the expression unit used in the file from the six options above.
3. Choose the reference that matches your biological material. Choose **Full panel** or search by gene symbol or Ensembl ID under **Selected proteins**.
4. Select **Run prediction** and confirm that the data come from human bulk RNA-seq. Keep the tab open until the job link appears. Switch samples or search the results by gene. **Download TSV** exports every requested protein and sample, including rows outside the current result page or search filter.

A small excerpt of an input matrix in TPM:

```tsv
gene_id	Sample_A	Sample_B
ENSG00000100097	14.28	17.09
ENSG00000172757	22.53	13.99
```

Each job accepts up to 16 MiB and 32 profiles. For larger batches, use the [command-line workflow](training.md#use-all-paired-samples-to-predict-a-new-transcriptome).

## Interpret and export results

[![Comparing two synthetic samples and inspecting per-protein OOF accuracy.](../assets/browser-heatmap.png)](../assets/browser-heatmap.png)

Each protein has its own reference distribution. A predicted z score of +1 is one standard deviation above that protein’s reference mean. Compare the same protein across samples using one reference. Scores from different references can have different biological and assay baselines.

### Compare samples

Upload at least two profiles in one matrix. **Compare samples** displays one row per protein and one column per sample. The rows with the largest difference between maximum and minimum prediction appear first. Search by gene symbol or Ensembl ID, change the order or choose a fixed color scale. The scale applies to the full submitted panel, including proteins on other pages. Clipping affects only the colors.

| Show values as | Interpretation |
| --- | --- |
| Reference z score | Relative abundance on the model’s original scale |
| Center on sample mean | Subtract each protein’s mean prediction across the uploaded samples |
| Subtract a specified sample | Subtract that sample’s score from every score for the same protein |

For example, a control score of −0.4 and a treated score of +0.7 give a difference of +1.1 reference standard deviations when the control is selected. This difference describes the model estimates. It does not provide a fold change or test of statistical significance. Use comparable RNA-seq protocols and the same reference for all samples in a comparison.

**Matrix TSV** saves the current scale for all matching proteins across all pages. **Heatmap SVG** saves the page on screen. **Download full TSV** always saves original reference z scores. **Single sample** gives the individual profile view.

### Look up model performance

Open **Protein performance** without an upload, or select a protein’s **OOF r** in either result view. For each gene, Pearson *r* compares measured and predicted protein levels across held-out identities pooled from ten folds of the selected study. The table reports the number of distinct evaluable cell lines or patients. Its TSV includes Q² when available.

A dash indicates unavailable data. Proteins labeled **OOF only** met the criteria for a held-out evaluation but cannot be predicted using the full reference. Review [how the metrics are computed](../benchmarks/per-protein/) before applying them to new cohorts. The scores describe within-study performance and do not measure the confidence of a particular prediction.

### Local job management

The local app serializes jobs by default. Use `--separate-full-queue` only on a GPU with enough memory for two simultaneous workers. The app releases each CUDA context and cleans up temporary query files after the run. **Cancel job** stops a pending or running prediction. **Delete results** removes completed results immediately. Downloads already saved on your computer are unaffected.
