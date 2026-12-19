# Independent review of the two-counter development check

19 December 2026 · [Frozen design at `b3d98f6`](tail-development.md) · [Independent checker](check_development.py)

**The reported file scores reproduce.** The interval rules sometimes certified a large share of requests, yet never changed a conditional prediction in any of the 960 method-by-regime-by-release rows. Simple point estimates computed from the same group tables did change predictions and sometimes improved on the pooled rule. The improvement available on this file is small even in hindsight. This check gives no evidence of transport to heterogeneous markets.

## What the comparison can resolve

Each of 8,569 evaluation rows contributes to each of 120 triples, for 1,028,280 equally weighted decisions per task. In the global task a rule chooses agreement or its opposite once per triple. The conditional task allows a separate answer in each of four contexts. The table counts actual correct answers. Hindsight chooses the more frequent winning answer on the evaluation file within the relevant action class.

| Rule | Global hits | Conditional hits | Global gain per 1,000 | Conditional gain per 1,000 |
| --- | ---: | ---: | ---: | ---: |
| Pooled maximum entropy (ME10) | 543,602 | 624,108 | 0 | 0 |
| Full training triple counts | 544,688 | 624,662 | 1.056133 | 0.538764 |
| File hindsight | 544,771 | 625,106 | 1.136850 | 0.970553 |

The last row bounds every realized score on these same decisions when a rule shares the corresponding input restrictions. The 120 outcomes for a respondent are dependent. The 16 repetitions at each size permute the same training file and share all evaluation outcomes. The file ceiling places no bound on a new population.

## Review of the frozen calculations

[The main implementation](tail_development.py) and [the independent checker](check_development.py) agree on every field of the [1,248 release rows](development-repeats.csv) and [78 mean rows](development.csv) at the tolerances in `compare`. I also reproduced both CSVs byte for byte after the conflict correction below.

* **Information and scoring.** The checker builds binary contingency tables and fits ME10 by Newton iterations on the 55 binary features of the 1,024 possible profiles. The largest absolute fitted moment discrepancy was $3.34\times10^{-16}$ or less. Only the first and second moments enter that fit. Counting correct outcomes directly reproduces the signed-score calculation, including the factor of four for the context probabilities. For context $(x,y)$, the mass-weighted advantage of predicting positive over negative is $E[Z\,1\{X=x,Y=y\}]$. Multiplication by $xy$ gives the corresponding advantage of agreement over its opposite. Ties on the evaluation file contribute no disagreement. Point rules choose positive at a zero score with the specified $10^{-10}$ tolerance.
* **Availability.** The pooled counts determine the six means per triple. The frozen `homogeneous` rule needs each group's single counts and the pooled pair counts. Expanding the centered cubic in `tag` reproduces `tag3` with correction $(N-n)(N-2n)/[(N-1)(N-2)]$. This rule ignores the pairing information within each group table. In a size-two group, constant columns are known. Choose one varying column to order the two rows. Each pair count with this column then determines the other varying columns. Thus `full` itself is attainable from these tables at $n=2$. For larger groups, access to complete rows for `full` is an additional resource.
* **Multiplicity.** With $B=N/n$ and $d=6$ or $55$, the two-sided radius on means is $\sqrt{2\log(2d/.025)/B}$. The one-sided error for each product endpoint is $.025/2$ or $.025/240$, respectively. The same simultaneous event covers the four context signs via substitution, requiring a strictly positive lower bound on context mass. The two regimes address a fixed triple or all 120 for one method on one release. Searching across methods, sizes or permutations has no joint 95% guarantee. A population interpretation needs the independent market model. Conditional on a fixed file, sampling disjoint groups without replacement does not supply it.
* **Thresholds and inversion.** In increasing order of $n$ the thresholds are $2,4,5,7,10,13$. In a group, $D_\pm$ sums $(X\pm YZ)/2$. Its row-level nonzero rate averaged over markets is $(1\pm T)/2$. Each binomial upper endpoint bounds an exceedance probability from above. Inverting a nondecreasing convex lower bound gives upper endpoints $u_\pm$ for the corresponding rates and hence $[1-2u_-,2u_+-1]$ for $T$. The checker solves the binomial CDF and binary relative-entropy equations by scalar root finding. For the square method, conditional on a market law, $E[D^2/n]=r+(n-1)a^2$ for nonzero rate $r$ and signed mean $a$. This justifies multiplying the upper endpoint for the mean of $D^2/n^2$ by $n$.
* **Elevation.** The checker convolves symmetric walks and elevates Bernstein coefficients one degree at a time. On all 1,025 grid points at each size the degree-1024 envelope lies between the original envelope and the balanced tail, to $2\times10^{-14}$. Analytically, degree elevation replaces a coefficient by a convex combination at the matching abscissa. A previous convex minorant therefore remains valid. Jensen's inequality bounds the new envelope by the polynomial. For $k=n$ the exact convex polynomial $2(r/2)^n$ is used. The numerical checks reproduce outward slack and do not constitute a proof of directed machine rounding.
* **Local ranges.** For binary counts $a,b,c,ab,ac,bc$, the feasible count of 111 lies in
  $[\max(0,ab+ac-a,ab+bc-b,ac+bc-c),\min(ab,ac,bc,n-a-b-c+ab+ac+bc)]$.
  Every integer between these endpoints completes the eight local counts. I checked all multisets of one through five profiles on three signs. A global table may impose additional cross-triple constraints. Averaging the local endpoints gives bounds before adding the two one-sided market errors. The pooled calculation expands the plug-in sign bounds by six mean radii, and the conditional numerator by three plus the product uncertainty.

**Conflict correction.** The initial implementation reset an empty product interval to $[-1,1]$, which still allowed a large lower-order offset to certify a context. In a synthetic release with every pair $(+,+,+),(+,-,+)$, both threshold counts are zero. The elevated bounds conflict while two conditional offsets remain decisive. The corrected code suppresses all four decisions for a conflicting triple by widening its mean radius. [The regression test](check_contexts.py) passed with 36 of 120 triples conflicting. No observed release had a conflict.

The following totals count repeated decisions across five interval methods and 96 releases per regime. The last two columns count empirical product moments inside the displayed bounds, out of 57,600 each. They are descriptive diagnostics.

| Regime | Directions certified | Against evaluation winner | Changed directions | Certified cells | Changed cells | Training inside | Evaluation inside |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fixed triple | 4,809 | 2 | 64 | 22,393 | 0 | 57,574 | 57,491 |
| Family | 2,737 | 0 | 18 | 16,892 | 0 | 57,600 | 57,599 |

For example, with $n=2$ and family protection the elevated procedure certified 188.3125 of 480 cells on average, covering 46.9341% of requests. The conditional hit rate stayed at 0.606943634. No certified cell opposed its evaluation winner. Both disagreeing global directions occurred for elevated bounds in the fixed-triple regime. At $(n,\mathrm{rep})=(16,15)$ the fallback already made that choice. At $(32,14)$ the change cost 0.220757 hits per thousand. A file winner may disagree with the true population winner.

## Three point controls added after seeing the results

These are exploratory comparisons on exactly the same 96 releases. They use the same pooled moments, tie rule and unmodified scores. They have no confidence claim.

**Binary and sign cross-products.** Use coordinates $W_i$ equal to either the positive indicators or the signs. Let $U_{gi}$ sum coordinate $i$ in group $g$ and $V_{gi}$ sum the product of the complementary two coordinates. Let $q_i$ be the product of the two corresponding pooled means. Estimate the third moment by

$$
\widehat H = \frac13\sum_{i=1}^3\left[
q_i+\frac{N-1}{N-n}\left(\frac1N\sum_g U_{gi}V_{gi}-nq_i\right)\right].
$$

Each row contributes once to the diagonal terms. Two distinct rows are grouped together with probability $(n-1)/(N-1)$. Expanding the expectation gives $E[\sum_g U_{gi}V_{gi}/N-nq_i]=(N-n)(H-q_i)/(N-1)$ conditional on the file. The checker verifies unbiasedness by enumerating every size-two and size-three subset of every six-row multiset of the eight profiles. The binary estimate targets the mass of 111 and converts to sign parity using pooled moments. The sign estimate targets parity directly.

The difference in scores has a concrete source. Let $\widehat Q_{ij}$ be the same corrected cross-product estimate applied to two single sign columns and $\mu_{ij}$ their known pooled pair moment. Expanding the positive indicators gives

$$
\widehat T_{\rm binary}-\widehat T_{\rm sign}
=\frac23\sum_{i<j}(\widehat Q_{ij}-\mu_{ij}).
$$

The checker verifies the identity to $10^{-12}$ across all releases. The binary version re-estimates three known pair moments. The identity alone gives no universal ordering of variances or decisions.

**Midpoint.** Take the midpoint of each group's local feasible range and average these estimates, with no confidence padding. At $n=2$ this exactly recovers the full training triple counts. At larger sizes it need not be unbiased.

Each cell below gives **global / conditional** mean changes in hits per 1,000 relative to ME10 over 16 groupings. The checker also prints positive, tied and negative repetition counts.

| Group size | Binary | Sign | Midpoint |
| ---: | ---: | ---: | ---: |
| 2 | +0.939980 / +0.470446 | +1.055099 / +0.546908 | +1.056133 / +0.538764 |
| 4 | +0.333080 / +0.246285 | +1.002159 / +0.525027 | +1.056133 / +0.530619 |
| 8 | −0.654187 / −0.042121 | +0.921381 / +0.364565 | +1.103299 / +0.476281 |
| 16 | −2.745361 / −0.723781 | +0.602523 / +0.192494 | +0.879989 / +0.515485 |
| 32 | −5.392075 / −1.741257 | −0.004194 / +0.117611 | +0.654248 / +0.248473 |
| 64 | −10.412898 / −4.334058 | −2.128554 / −0.593284 | +0.359399 / −0.642760 |

For sizes two through eight both sign and midpoint improved both tasks in every repetition. At size 64 both lost on every repetition of the conditional task. Thus the weak performance of `tag3` alone would exaggerate the case against direct updating from these group tables. A point rule can use information that a conservative confidence procedure leaves unused.

## Retained representation

Write $L(M)=\lceil\log_2(M+1)\rceil$. With $N=16{,}384$, $n,B$ and task order known, the common pooled representation costs $55L(N)=825$ bits. The following are sufficient extra lengths in separate fixed-width counters after one pass over the group reports. They exclude computation, temporary arrays, transmission of group reports, and any final action cache. The scripts materialize arrays for the audit. These counts give no measured latency, peak memory or optimal coding claim.

| Method | Extra bits | Stored quantities |
| --- | ---: | --- |
| ME10, pooled | 0 | None |
| Full | $120L(N)=1800$ | Positive parity totals |
| Homogeneous | $120L(Nn^2)+45L(Nn)$ | Sums of cubic and pair products of group single counts |
| Tail, elevated | $240L(B)$ | Two exceedance counts per triple |
| Square | $240L(Nn)$ | Two sums of squares per triple |
| Group ranges | $240L(N)=3600$ | Two totals of endpoint counts |
| Binary | $120L(3Nn)$ | Sum of the three cross-products over groups |
| Sign | $120L(3Nn/2)$ | For even $n$ the signed sum is a multiple of four in $[-3Nn,3Nn]$. Shift and divide by four. |
| Midpoint | $120L(N)=1800$ | The two feasible positive parity counts differ by a multiple of four. Their midpoint is an integer in $[0,n]$ per group. |

At size two the group endpoints coincide, so storing both is redundant. The table preserves the implementation's separate endpoint convention. Midpoint always fits in fewer bits than the tested tail pair, which ranges from 3,360 to 2,160 extra bits here. The point and interval outputs answer different questions.

## Reproduction

I used only the previously decoded [Jester volume 1 gauge panel](../aggregation/panel-protocol.md) at `artifacts/collaborative-memory/aggregation/jester-1.npy`, SHA-256 `b2070531870e11f441012c533affb9d47f51199429a3997e6334dba146400fea`. Threshold at strictly positive ratings, shuffle with `default_rng(20261201)`, learn on the first 16,384 rows and evaluate on the remaining 8,569. Group only learning rows with `default_rng([981315,n,rep])` for `rep=0..15`. The frozen design, checker and CSVs identify the code and output versions in this study. I reviewed the corrected `tail_development.py` at SHA-256 `6faf2e1ea5cd86d300842ea61bddfe83bbd2a992c1a19f44a5c00cdbb5e8a179`. The locked environment reported Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1.

Run at the repository root with the decoded file present. The checker reads the one panel and the two aggregate CSVs, imports no study code and saves no respondent outputs.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
d=agents/collaborative-memory/heterogeneity
taskset --cpu-list 0 uv run --locked --offline python -B "$d/check_development.py"
taskset --cpu-list 0 uv run --locked --offline python -B "$d/check_contexts.py"
~~~
