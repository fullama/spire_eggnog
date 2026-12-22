# eggnog-mapper-v7

## Description

Annotates protein sequences exactly as SPIRE does, using eggNOG-mapper
3.0.0-beta6 against eggNOG 7.0.0. Everything about the run is fixed, so results
can be compared directly with SPIRE's eggNOG 7 annotations. The only inputs are
the proteins.

- **Search:** `emapper.py -m diamond --no_annot` with emapper's default search
  settings.
- **Annotation:** the hit's seed ortholog is joined to a precompute of every
  eggNOG 7.0.0 protein, the same table SPIRE loads from. This replaces emapper's
  annotation phase, which costs about 2.7 CPU-hours per sample.
- **Annotation options:** the emapper defaults the precompute was built with,
  which can't be changed without rebuilding it:
  - `--tax_scope auto`
  - `--target_orthologs all`
  - `--donor_pool closest`
  - `--annot_evalue 0.001`
  - `--pfam_realign none`
  - no taxonomic filters

  Hits above an e-value of 0.001 are dropped, as emapper would drop them.

No emapper options are exposed. For other options, run emapper directly.

The search output (`seed_orthologs`, `hits`) is identical to SPIRE's. For
about 0.05% of genes, the seed's annotation is a low-confidence consensus tie
that a per-sample emapper run can resolve either way: `Preferred_name` and
`annotation_confidence` may differ. This workflow always reports the
precomputed value. SPIRE holds that same value for samples annotated since the
precompute was introduced. For the earlier samples, which SPIRE annotated with
per-sample emapper runs, it may hold the other one.

## Input

A samplesheet CSV with one row per protein FASTA file. The FASTA can be plain or
gzipped. Rows that share a `sample` are concatenated into a single search.

```csv
sample,proteins
sample_a,s3://bucket/sample_a.faa.gz
sample_b,s3://bucket/sample_b.faa.gz
```

## Parameters

| Parameter | Required | Description |
|---|---|---|
| `--input` | yes | Samplesheet CSV (`sample,proteins`) |
| `--outdir` | yes | Output directory |
| `--eggnog_data_dir` | resource | eggNOG 7.0.0 data directory (`eggnog.db`, `eggnog_proteins.dmnd`, `eggnog.taxa.db`, ...) |
| `--eggnog_precompute_dir` | resource | Directory of `chunk_*.annotations.gz` (119 files, 4.3 GB) |

## Output

```
<outdir>/<sample>/eggnog_mapper/
    <sample>.emapper.seed_orthologs.gz
    <sample>.emapper.hits.gz
    <sample>.emapper.annotations.gz
```

The annotations file uses emapper 3.0's 22-column format.

## Running

```bash
nextflow run main.nf -profile singularity \
    --input assets/samplesheet.csv --outdir results \
    --eggnog_data_dir /path/to/eggnog-mapper/3.0.0 \
    --eggnog_precompute_dir /path/to/eggnog-mapper/3.0.0/precomputed_annotations
```

The singularity and apptainer profiles pull the official `.sif` from
`data.cgmlab.org`. No Docker image is published for 3.0.0-beta6, so build one
locally before using `-profile docker`:

```bash
docker build -t eggnog-mapper:3.0.0-beta6 docker/
```

## Citation

- Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: functional annotation, orthology assignments, and domain prediction at the metagenomic scale. *Mol Biol Evol* 38, 5825–5829 (2021). doi:10.1093/molbev/msab293
- Hernández-Plaza A, Szklarczyk D, Botas J, et al. eggNOG 6.0: enabling comparative genomics across 12 535 organisms. *Nucleic Acids Res* 51, D389–D394 (2023). doi:10.1093/nar/gkac1022
- Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nat Methods* 18, 366–368 (2021). doi:10.1038/s41592-021-01101-x
