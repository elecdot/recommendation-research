# What changed after review

19 December 2026 · [English manuscript](paper.tex) · [Study handoff](README.md)

The [mathematical review](audit-math.md), [review of limits and pricing](review-boundary.md), [prior-work assessment](../novelty-audit.md) and [ratings audit](../audit-real.md) are internal AI assessments. The first reviewer participated in developing the parity boundary argument. The second examined it independently. The reviews predate this assembled manuscript. The new score proposition and its proof incorporate the second review's argument. None of this constitutes external peer review.

## Scientific scope

* The [introduction](counts-intro.tex) leads with the two-sided bound on the joint release. It states fixed dimension, independent identically distributed rows, a positive lower bound on pattern probabilities, one partition per conjunction and the common finest singleton partition. The example with block probability $2^{-125}$ illustrates why the comparison constants cannot serve as practical thresholds.
* There are strong precedents for using cumulants of sums to recover shared contributions, and for measuring information after losing pairings. See [Smith et al., Lemmas 4 and 6](https://arxiv.org/pdf/2005.07880#page=6), [Steel, Beh and Chambers, chapter 2](https://doi.org/10.1017/CBO9780511510595.004), [Bi, Schmitzer and Stier, Theorems 1.8–1.9](https://arxiv.org/pdf/2602.09833#page=4), and [Hang et al., Proposition 2](https://arxiv.org/pdf/2612.23593#page=5). The exponent $2-k$ has a continuous entropic precedent in [Bobkov, Chistyakov and Götze, Corollary 6.2](https://arxiv.org/pdf/1104.3994#page=24). A central comparison for fixed-alternative covariance testing is [Jiao, Wu and Xu, section 3.4](https://arxiv.org/pdf/2503.14619v2#page=14). The claims left for examination are the uniform joint converse with matching estimator and the conditional limit under reuse of the same rows. The search does not establish priority.
* Self-assessment is a particular estimation problem. Reporting zero can have the right rate in other models too, as in [Cai and Guo, discussion preceding (2.11)](https://arxiv.org/pdf/1603.03474#page=9). Here the three-point lower bound applies even to a learner chosen for the ease of reporting its own regret. The [menu theorem](value.tex) fixes the menus. Its constants may depend on them.
* [Pricing](pricing.tex) derives the limiting law of posterior error by conditioning on one side of the three correlated Gaussian pairs. Conditional on that side, the reject rule is classical. [Chow, sections V–VI.A](https://doi.org/10.1109/TIT.1970.1054406) gives the threshold, risk calculation and Gaussian case. A peak in the advantage of choosing when to pay can coexist with decreasing absolute loss. It does not determine the right storage budget.

## Failures kept in the manuscript

* A bounded $\tau_n$ gives the inconsistency direction of the testing result. The displayed Gaussian limit and purchase peak additionally require $\min_g b_g\to\infty$ and convergence of $\tau_n$. The $(1,n-1)$ example exposes a full row and gives a different limiting purchase value at the same $\tau$. The limiting error for the parity boundary depends on $n$ modulo four even when the labeled residue laws shift.
* [Table 1](counts-checks.tex) gives the exact comparison. At $k=5,n=4,G=1$, $\theta=1/2$ and price $0.10$, optimal conditional buying gains $0.00135$. The score loses $0.05277$ against the better fixed Bayes strategy and $0.01890$ against the better fixed strategy using the same score fallback. The [second enumeration](audit_options.py) groups samples before computing the table risk and after computing the full-data risk. The [simulation](selective.py) approximates both the value and the skipped action. Conditional calibration uses the prior mixture. Simulating one sign by symmetry checks averages only.
* The [Jester evidence](panel-results.md) distinguishes finite-file ceilings, random-half bounds for the **whole** file, and supplementary intervals under independent profiles. The grouping intervention estimates training triples under permutation using a finite-population correction. The raw-profile option, pairwise maximum entropy, no-change option and direct refitting all remain visible. The [transfer check](transfer-results.md) keeps the small adverse cohort and the two post hoc forecasts using current single-item rates alone. New target feedback was available for updates. This is an offline choice comparison and cannot identify causal exposure effects or memory savings.

## Rechecking the revision

From the repository root, the paired simulation and guard checks need only the locked shared project. The packed sampler in `selective.py` uses a fixed flip probability of one quarter. It now rejects other values of `THETA` explicitly. The stored CSV files and default parameter are unchanged. The earlier review’s source checksum for this script predates the guard.

```bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
uv run --locked --offline python agents/collaborative-memory/aggregation/audit_options.py
uv run --locked --offline python - <<'PY'
import sys
sys.path.insert(0, 'agents/collaborative-memory/aggregation')
import selective
selective.THETA = .6
try:
    selective.counts(3, 128, 8, None, 16)
except ValueError as error:
    assert "THETA = 0.5" in str(error)
else:
    raise AssertionError('unsupported strength accepted')
PY
cd agents/collaborative-memory/aggregation
latexmk -pdf -halt-on-error -outdir=/tmp/cm-aggregation paper.tex
```

The plot reads [price-curve.csv](price-curve.csv) directly through PGFPlots. For Table 2 see the three `parity-*.csv` files and for Table 3 see [selective.csv](selective.csv) and [peak.csv](peak.csv). The [two-answer protocol](panel-protocol.md) and [later transfer protocol](transfer-plan.md) pin the raw inputs, code, splits and analysis. The empirical tables can be inspected from the [aggregate outputs](panel_results/) without opening individual ratings.

## Response after the assembled manuscript was reviewed

An additional [independent referee](counts-referee.md) examined the assembled manuscript. The current version includes the two cyclic partitions that invalidate extrapolating the weight to repeated releases of the same item. The score proposition restates the fixed-strength assumption and gives a sequence approaching the boundary where the approximate policy loses the full price. The empirical comparison now reports ME and the zero-centered third moment on the same 120 training triples, with the two new RMSE comparisons marked post hoc. It gives the direct update-row forecast alongside the updated pair forecast. Whole-file audit bounds now round upward in Table 4 with the simultaneous coverage stated in its caption. The exact previous file means remain in the CSV tables. The [independent checks](counts_referee.py) reproduced the two additional training errors and the evaluation rates, using the same anonymous inputs. These changes postdate the initial six-table check above.
