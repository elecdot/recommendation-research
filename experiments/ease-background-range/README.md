# Reproduce the background-range study

The [protocol](protocol.md) and [fixed coefficient list](candidates.csv) determine the finite estimand. The source baseline was commit `7b152ed`; see the [original study](../../agents/ease-activity-null/pure-null-study.md) for the Yelp inputs. Use the repository's locked uv environment. No movie files are needed.

The reconstruction checks the old source fingerprint, training file digest, row and column margins, all five graph hashes, counts of kept and negative coefficients, and each graph's cutoff. It stores the empirical sparse bank and the separate four reference tables under the ignored `artifacts/ease-background-range/world-*/` directories. A completed cache can be resumed.

```sh
exp=experiments/ease-background-range
uv run --locked python "$exp/candidates.py"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --locked python "$exp/range_rank.py"
OMP_NUM_THREADS=3 OPENBLAS_NUM_THREADS=3 uv run --locked python "$exp/cache_training.py"
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/screen.py" --workers 3
uv run --locked python "$exp/screen.py" --seal
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/limit_gate.py"
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/direct_audit.py" --workers 3
```

For the actual overlapping run, start the fit reconstruction, then run `screen.py yelp-pilot yelp-A yelp-B` with two threads, and `batch_screen.py` with the same thread environment. The latter waits for the corresponding banks and CPU slots. The bank reconstructor uses the original two workers with three threads for worlds 1–2 and three workers with two threads for 3–24.

The original waiting scheduler received SIGTERM before finishing world 1. The three real locks remained valid. The world screens continued using `resumable_screen.py world-001` and subsequent explicit world lists. It uses the same score kernel, order of users, finite grid and tie rules and writes checksummed-input groups of 384 coordinates under the per-world cache. When a job stops, rerun the same command. The updated waiting scheduler uses this runner too.

Commit the verified screening manifest and its locks before assessment. The assessment command compares the manifest byte-for-byte with its committed copy, validates each lock and uses the original scoring implementation for the finite native switches. To assess and summarize:

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/assess.py" --workers 3
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 uv run --locked python "$exp/assess.py" --summarize
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 uv run --locked python "$exp/check_events.py"
uv run --locked python "$exp/reporting.py" --figure
```

For fast exact screening, rules with equal $(a,c)$ are grouped into small intervals of $b$. Each item's affine score lies between its two endpoint values. If its upper score is strictly below the catalog's $K$th largest lower score, at least $K$ other eligible items outrank it throughout the interval. Retaining equality preserves boundary ties. The test in `range_rank.py` compares this procedure against an unrestricted stable sort on every candidate and both normalized tie policies. The main run additionally checks every previously evaluated screening rule in its own setting against the earlier archived score.

Two descriptive checks separate a change in calibration from a change in score units. `score_scale.py` uses only the screening histories to measure the candidate-centered RMS of each selected degree scorer and its native residual, and overlap with the old top 100. After all choices are frozen, the assessment replays the previously reported privileged evaluation-frequency comparator on each synthetic cohort, checks its means against the original publication, and measures the remaining gap above the new degree winner. Neither diagnostic supplies features or labels to the selector.

On any fixed ray, if $g_i>g_j$, the score $p_i+R g_i$ exceeds $p_j+R g_j$ for all $R>(p_j-p_i)_+/(g_i-g_j)$. A finite catalog has finitely many such pairs. Equal $g$ leaves the decision to $p$, then the catalog ID. Setting $p=0$ instead ties directly on ID; this can change zero-score or equal-degree recommendations. This statement concerns each listed direction, not a global optimum over continuous directions.
