# Output

```
<outdir>/<sample>/eggnog_mapper/
    <sample>.emapper.hits.gz
    <sample>.emapper.seed_orthologs.gz
    <sample>.emapper.annotations.gz
```

- `hits`: every best hit DIAMOND reported, including ties.
- `seed_orthologs`: one hit per protein, sorted by eggNOG protein id. Tied hits
  resolve to the lowest id.
- `annotations`: emapper 3.0's 22-column format. Not written with `--annotate false`.

A sample without hits still gets all of its files, with no rows.
