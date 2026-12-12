# Predict proteins in your browser

Select a paired reference, upload one or more human bulk RNA-seq profiles and download predicted protein z scores. The screenshots show the built-in synthetic RNA example processed by the full ProCan model.

## Use the shared research GPU

[Open BulkBridge](https://kangboming.github.io/BulkBridge/) without signing in. **Load example** fills the form with two synthetic profiles. Choose **Run prediction** to submit a new job. **View example results** shows precomputed predictions separately.

For a new query, upload a UTF-8 CSV or TSV matrix containing at least 10,000 measured reference genes per sample. Use human Ensembl gene IDs, select the correct TPM transformation and choose ProCan, CCLE or Fudan iCCA. A job accepts up to 32 samples and 32 selected proteins in a file of up to 16 MiB. The shared GPU processes one job at a time. Prediction time depends on the selected proteins and queue length.

The browser encrypts the matrix before sending it through a Gradio share connection to the research server. The server decrypts the query to run inference. Keep the tab open and save the TSV before leaving. You can delete completed results immediately. The service expires results automatically after 60 minutes. The research endpoint can be temporarily unavailable while the connection renews.

Use only public, non-sensitive research data approved for this service. Keep identifiable and restricted data in an authorized local environment.

[![Choose an expression matrix, its units, a paired cohort and target proteins.](../assets/browser-setup.png)](../assets/browser-setup.png)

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
2. Select **TPM**, **ln(1 + TPM)** or **log₂(1 + TPM)**. Use one unit for the entire matrix. Convert raw counts to TPM upstream. Mark missing values with `NA` or empty fields.
3. Choose the reference that matches your biological material. Search by gene symbol or Ensembl ID. The interface lists targets with an available contextual representation and sufficient reference measurements.
4. Select **Run prediction** and keep the tab open. Switch samples to compare their profiles. **Download TSV** exports all selected proteins and samples, including the reference name, matched gene count, gene ID and symbol.

A small excerpt of an input matrix in TPM:

```tsv
gene_id	Sample_A	Sample_B
ENSG00000100097	14.28	17.09
ENSG00000172757	22.53	13.99
```

Each interactive job accepts up to 16 MiB, 32 profiles and 32 target proteins. The browser requires at least 10,000 observed reference genes per profile and nonconstant expression. This input check is a practical guard against sparse uploads. It does not establish assay compatibility. For larger panels, use the [full-reference command line workflow](training.md#use-all-paired-samples-to-predict-a-new-transcriptome).

## Interpret and export results

[![BulkBridge results for two synthetic queries, with relative abundance and a TSV download.](../assets/browser-results.png)](../assets/browser-results.png)

Each protein has its own reference distribution. A predicted z score of +1 is one standard deviation above that protein’s reference mean. Compare the same protein across samples using one reference. Scores from different references can have different biological and assay baselines.

One GPU worker processes jobs in order, then releases its CUDA context. The app removes its temporary query files after each run. Results stay in memory for 60 minutes after a job finishes. **Delete results** removes a completed job immediately. Downloaded files remain on your computer.
