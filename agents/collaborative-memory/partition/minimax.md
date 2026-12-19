# How many hits can an exact answer supplement save in the worst case?

19 December 2026 · Retrospective follow-up to the [whole-map calculation](exact-map.md) on the same 64 releases. No new holdout.

**Finding.** With no additional information, a randomized decoder can limit expected loss against the full-file oracle to **17.80 and 6.37 hits per million requests** on average across the volume 2 and 3 releases. For each release the corresponding loss is unavoidable in the worst case. Both claims hold for one fixed compatible file across all input cells. A different file may be worst for a different policy.

The required number of extra bits for a perfect decision does not determine the size of a mistake. In volume 2, ten releases needed [eight additional bits](exact-map-weak.csv) for any optimum. Two of them, replicates 19 and 27, each had eight uncertain cells. Their minimax losses were 10.27 and 25.74 per million, respectively, the minimum and maximum over all 32 releases of that file. The 14 two-bit releases in volume 3 ranged from 2.36 to 10.82 per million. These are selected examples.

## Results

Each entry gives mean worst expected hits lost per million requests and the randomization SE in parentheses. Each row uses only the same public counts. The first and fourth rows allow a separate adversary in each cell. The other rows require one common file.

| Decoder and evaluation | Volume 2 | Volume 3 |
|---|---:|---:|
| Sum of separate deterministic minima | 42.83 (1.93) | 11.80 (0.75) |
| Cellwise deterministic rule on one file | 22.94 (0.98) | 9.26 (0.61) |
| **Joint deterministic optimum** | **22.52 (0.95)** | **9.26 (0.61)** |
| Sum of separate randomized minima | 28.86 (1.22) | 7.93 (0.48) |
| Cellwise randomized rule on one file | 23.60 (0.92) | 7.58 (0.43) |
| **Joint randomized optimum** | **17.80 (0.71)** | **6.37 (0.36)** |

[Aggregate values by release](minimax.csv) · [Means, extrema and SE](minimax-summary.csv). Divide the sample standard deviation across 32 draws by $\sqrt{32}$. These SEs concern the random partition of a fixed archive. There is no sampling model for future people or prior on compatible files.

Two effects separate the last three rows. Requiring one compatible file tightens the cellwise guarantee by 5.25 and 0.36 per million on average. Then jointly choosing the randomization probabilities improves the guarantee by another 5.80 and 1.21 (paired SE 0.40 and 0.16), strictly in 32/32 and 26/32 releases. Joint randomization improves on the best deterministic policy on all 64 releases. Even a locally minimax randomized policy can fare worse on one shared file than a locally minimax deterministic policy, as the volume 2 averages show.

### Price of a full answer

Suppose the decoder can **buy once after seeing the release, before any requests**, at cost $c$ in hits per request over the intended workload. The purchase reveals enough to make all optimal decisions for this file. Let $R$ be that release's minimax loss without the supplement. The optimal worst cost including forgone hits is $\min(c,R)$. Purchasing with probability $a$ would cost $ac+(1-a)R$ under optimal fallback. The adversary knows the rule and chooses a file before any private coin toss. This assumes fixed access and no learning from later feedback.

For illustration, take a price of 20 hits per million requests, chosen after inspecting the results. In volume 2, comparing the sum of separate randomized minima with that price suggests buying on 29 of 32 releases. Evaluating the same cellwise policy on its worst compatible file suggests buying on 25. With jointly chosen probabilities the count drops to 9. All comparisons use a strict greater-than threshold. These are hypothetical decisions under a worst-case criterion. The exercise does not estimate realized benefits, a market price per bit, or the value of selectively paying after the input is known.

## Calculation

Follow the [fixed protocol](plan.md) and [checked local enumeration](exact-map.md#exact-calculation) for nominal group size eight. The decoder sees group sizes and within-group binary Grams, including diagonals. No memberships, other partitions or earlier published results are side information. The uncertainty set permits one compatible integer histogram per group, including repeated rows. Independent group choices concatenate into one file. This imposes no independence model on the answers.

A request draws an unordered input pair uniformly from 45 and a row uniformly from the archive. With the pair and its two binary values known, choose one of eight remaining positions. The oracle sees the entire archive and the same input, with no knowledge of which matching row produced it. It may take any action maximizing positive hits. Summing hit counts over cells and dividing by $T=45N$ accounts for their unequal frequencies exactly.

Use a common optimum wherever available. On every other cell, drop an action only if one fixed rival **strictly** outperforms it on every compatible file. The [implementation](minimax.py) checks this with the exact minimum pairwise differences and verifies that two survivors remain per uncertain cell. This licenses the reduction even for randomized strategies. The mere absence of an action from all oracle maps would be insufficient. There were $k=1$ to $11$ uncertain cells.

Let $d_j$ be hits from the later-index survivor minus hits from the earlier in cell $j$. The whole vector satisfies $d=d_0+\sum_g z_g$, taking one $z_g$ from a finite set $Z_g$ per group. A decoder selects the later action with probability $p_j$. Only marginal probabilities matter for expected total hits. For fixed $d$ the loss in count units is

$$
L(p,d)=\sum_j \max(d_j,0)-p^\top d .
$$

Maximizing over files gives

$$
\max_d L(p,d) =
\max_{u\in\{0,1\}^k}
\left[(u-p)^\top d_0 + \sum_g \max_{z\in Z_g}(u-p)^\top z\right].
$$

The equality follows by exchanging finite maxima. For each file, maximizing over all binary maps attains exactly the oracle score. A map that can never be jointly optimal cannot inflate this maximum. Group maxima then separate for each direction $u-p$.

### From the formula to certified values

* **Cellwise comparisons.** Let $-\ell_j<0<h_j$ be the minimum and maximum attainable score gap. These endpoints follow by adding group extrema one coordinate at a time. The separate worst loss is $\max\{\ell_j p_j,h_j(1-p_j)\}$. The local deterministic rule takes the later action only if $h_j>\ell_j$. The randomized rule uses $p_j=h_j/(\ell_j+h_j)$. Summing the individual minima gives the two columns ending in `_bound`. Re-evaluating these same rules with the shared-file maximum gives `_shared`.
* **Deterministic optimum.** For binary $p$, every direction $u-p$ lies in $\{-1,0,1\}^k$. Tabulate the group maximum formula for every direction, use base-three indexing to look up all opponents of each policy and minimize over policies. Restricting the last step to locally minimax actions, with either action allowed on local ties, gives `cell_det_best_ties`. In volume 2 this favorable tie handling leaves 7 of 32 releases where the joint optimum still improves, compared with 9 of 32 when local ties go to the earlier action. In volume 3 both counts are zero.
* **Randomized optimum.** Start with one compatible file. For accumulated gap vectors $d^i$ solve the restricted LP minimizing $t$ subject to $0\le p_j\le1$ and $t\ge L(p,d^i)$. Find a worst file for the proposed policy by the formula above and add its vector if needed. On these releases the LP used 2 to 22 file vectors. For any probability weights $y_i$ over the accumulated files, the worst loss for every policy is bounded below by its optimal expected loss against that mixture,

$$
\sum_i y_i\sum_j\max(d^i_j,0)
-\sum_j\max\left(\sum_i y_i d^i_j,0\right).
$$

This follows by minimizing expected loss separately over each $p_j$ in the unit interval. Any feasible $p$ supplies an upper bound via its worst file. The dual mixture is a mathematical witness. No frequency assumption about compatible archives enters the result.

**Exact verification.** Floating-point LP solutions guide the search. First round probabilities and dual weights to denominator $Q=10^{12}$, placing the dual rounding residual on a largest weight. Check nonnegativity, unit sum and the primal box. Evaluate the upper and lower expressions as integers divided by $Q$. The largest such gap across 64 releases after normalization by $T$ was below $4\times10^{-17}$ per request. For a final exact check, solve the tentative active equations by rational elimination for both strategies. Verify feasibility again, and independently evaluate the global upper bound and mixture lower bound with each strategy's own denominator. **Both values agreed exactly on every release.** The computation checks $4Q(\lVert d_0\rVert_1+\sum_{gj}\max_{z\in Z_g}|z_j|)<2^{63}$ and all scaled strategy denominators are at most $Q$. This bounds the signed 64-bit products and sums in the support and mixture calculations. Rational elimination uses arbitrary-precision integers.

For each release, divide `deterministic_hits` and `random_hits_num / random_hits_den` respectively by `requests` to recover the exact minimax losses per request. The two `random_*_numerator` columns are the additional fixed-denominator checks, each divided by $QT$. The `gap` column refers to that rounding check. Other rates and SEs are rounded to 12 significant digits. Policies, compatible files, group results and individual answers stay in memory.

[Small checks](minimax_check.py) compared 250 synthetic games of up to three uncertain cells against complete enumeration of files and deterministic policies. They also checked a random policy's worst loss and witness, and the exact randomized value by enumerating all LP vertices with integer determinants. The separate [local checks](exact-map.md#verification-and-reproduction) validate the underlying releases and attainable vectors.

## Reproduce

Run from the repository root using the scripts versioned alongside this note, the root locked uv project, and the [same decoded files and checksums](exact-map.md#verification-and-reproduction). Jester Dataset 1 volumes 2 and 3 contribute 23,494 and 24,904 complete ten-answer rows, thresholded at rating $>0$. Each file serves as its own evaluation archive. For each volume and replicate 0 through 31, the NumPy default generator with seed `[401598, volume, 8, replicate]` permutes rows into $\lfloor N/8\rfloor$ balanced groups. The computation decodes each release in isolation.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 2621440
taskset -c 2 uv run --locked --offline python agents/collaborative-memory/partition/minimax_check.py
taskset -c 2 uv run --locked --offline python agents/collaborative-memory/partition/minimax.py
~~~
