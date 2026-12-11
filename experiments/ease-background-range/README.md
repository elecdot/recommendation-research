# Reproduce the background-range study

The [protocol](protocol.md) and [fixed coefficient list](candidates.csv) determine the finite estimand. The original study is at [revision 7b152ed](../../agents/ease-activity-null/pure-null-study.md). Use the repository's locked uv environment and the Yelp inputs described in that study. No movie files are needed.

The reconstruction checks the old source fingerprint, training file digest, row and column margins, all five graph hashes, counts of kept and negative coefficients, and each graph's cutoff. It stores the empirical sparse bank and the separate four reference tables under the ignored `artifacts/ease-background-range/world-*/` directories. A completed cache can be resumed.

```sh
exp=experiments/ease-background-range
uv run --locked python "$exp/candidates.py"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --locked python "$exp/range_rank.py"
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 uv run --locked python "$exp/cache_training.py"
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/screen.py" --workers 3
uv run --locked python "$exp/screen.py" --seal
```

For the actual overlapping run, start the fit reconstruction, then run `screen.py yelp-pilot yelp-A yelp-B` with two threads, and `batch_screen.py` with the same thread environment. The latter waits for the corresponding banks and CPU slots. The bank reconstructor uses the original two workers with three threads for worlds 1–2 and three workers with two threads for 3–24.

Commit the verified screening manifest and its locks before assessment. The assessment command compares the manifest byte-for-byte with its committed copy, validates each lock and uses the original scoring implementation for the finite native switches. To assess and summarize:

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/assess.py" --workers 3
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --locked python "$exp/assess.py" --summarize
```

For fast exact screening, rules with equal $(a,c)$ are grouped into small intervals of $b$. Each item's affine score lies between its two endpoint values. If its upper score is strictly below the catalog's $K$th largest lower score, at least $K$ other eligible items outrank it throughout the interval. Retaining equality preserves boundary ties. The test in `range_rank.py` compares this procedure against an unrestricted stable sort on every candidate and both normalized tie policies. The main run additionally checks every previously evaluated screening rule in its own setting against the earlier archived score.
