# Usage

## Input

A samplesheet CSV with one row per sample. FASTA files can be plain or gzipped.

```csv
sample,proteins,batch
sample_a,s3://bucket/sample_a.faa.gz,b1
sample_b,s3://bucket/sample_b.faa.gz,b1
sample_c,s3://bucket/sample_c.faa.gz,b2
```

- `sample` must be unique and must not contain spaces or `::`.
- `batch` is optional. Samples that share a batch are searched together, which is
  much cheaper: a DIAMOND run costs over an hour on 16 cores however small its
  input. Without it, each sample is searched alone.
- Keep a batch under about 5 GB of gzipped proteins. A 4.9 GB batch took 11.5 h on
  16 cores and 125 GB of memory.

CLOWM uses one S3 endpoint per run, so the samplesheet, the proteins and the
output directory must all be on the same S3 provider.

## Parameters

| Parameter | Required | Description |
|---|---|---|
| `--input` | yes | Samplesheet CSV |
| `--outdir` | yes | Output directory |
| `--annotate` | no | Also write the annotations files (default `true`) |
| `--eggnog_data_dir` | resource | Directory with eggNOG 7.0.0's `eggnog_proteins.dmnd` |
| `--eggnog_precompute_dir` | resource | Directory of `chunk_*.annotations.gz` (119 files, 4.3 GB). Needed unless `--annotate false` |
