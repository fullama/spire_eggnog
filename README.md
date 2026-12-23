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

Samples can be searched in batches. DIAMOND may then report a different, equally
scored best hit than a per-sample run would (0.5-1.6% of genes per sample in a
nine-sample test). The tied hits it reports resolve to the lowest eggNOG protein
id, whereas emapper takes the first one DIAMOND lists, as in SPIRE's earlier
per-sample runs.

For about 0.05% of genes, the seed's annotation is a low-confidence consensus tie
that a per-sample emapper run can resolve either way: `Preferred_name` and
`annotation_confidence` may differ. This workflow always reports the precomputed
value.

See [docs/usage.md](docs/usage.md) for the samplesheet and parameters, and
[docs/output.md](docs/output.md) for the output files.

## Running

```bash
nextflow run main.nf -profile singularity \
    --input samplesheet.csv --outdir results \
    --eggnog_data_dir /path/to/eggnog-mapper/3.0.0 \
    --eggnog_precompute_dir /path/to/eggnog-mapper/3.0.0/precomputed_annotations
```

The singularity and apptainer profiles pull the official `.sif` from
`data.cgmlab.org`. There is no official Docker image for 3.0.0-beta6, so
`.github/workflows/docker.yml` builds one from `docker/`.

## Running SPIRE samples on CLOWM

`launcher/launch_eggnog7.py` takes a list of samples, batches them by size, and
submits them through the CLOWM API. Proteins are read from `s3://genes` and
results written to `s3://eggnog7` on Aruna. It needs `boto3` and `requests`, and
`CLOWM_API_TOKEN`, `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY` (the Aruna
keys) in the environment.

```bash
launcher/launch_eggnog7.py plan runs/study_1827 samples.txt
launcher/launch_eggnog7.py submit runs/study_1827 config.json
launcher/launch_eggnog7.py submit runs/study_1827 config.json --yes
```

`plan` skips samples that already have outputs. `submit` is a dry run without
`--yes`; with it, it keeps polling until every run has finished, then resubmits
samples with missing outputs once. It can be stopped and started again. The
config names the workflow version and the resource paths: see
`launcher/config.example.json`, or `launcher/config.dev.example.json` to run a
commit that is not registered on CLOWM yet.

## Citation

- Cantalapiedra CP, Hernández-Plaza A, Letunic I, Bork P, Huerta-Cepas J. eggNOG-mapper v2: functional annotation, orthology assignments, and domain prediction at the metagenomic scale. *Mol Biol Evol* 38, 5825–5829 (2021). doi:10.1093/molbev/msab293
- Hernández-Plaza A, Szklarczyk D, Botas J, et al. eggNOG 6.0: enabling comparative genomics across 12 535 organisms. *Nucleic Acids Res* 51, D389–D394 (2023). doi:10.1093/nar/gkac1022
- Buchfink B, Reuter K, Drost HG. Sensitive protein alignments at tree-of-life scale using DIAMOND. *Nat Methods* 18, 366–368 (2021). doi:10.1038/s41592-021-01101-x
