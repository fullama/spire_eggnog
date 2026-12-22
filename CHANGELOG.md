# Changelog

## 1.1.0

- Samples can be grouped into batches that share one DIAMOND search (`batch` column).
- Tied best hits resolve to the lowest eggNOG protein id.
- `--annotate false` writes the search results only.
- A batch that keeps failing now fails the run instead of being skipped.
- `launcher/` runs sample lists on CLOWM through its API.

## 1.0.0

- One DIAMOND search per sample, annotated from the SPIRE precompute.
