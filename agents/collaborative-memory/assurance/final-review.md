# Independent review of commissioning under a cap

19 December 2026 · [Audit game](../heterogeneity/audit-game.tex) · [Finite rule](finite.tex) · [Evaluation](evaluation.tex) · [Replay](check_final.py)

**Verdict.** I found no counterexample to the audit frontier, the stronger centered bound or the joint guarantee under the stated sampling assumptions. I did find a counterexample to a verification assertion in the first version of [compare.py](compare.py). The corrected comparison distinguishes two coverage events. All paired loss estimates survived that correction.

I reviewed the proofs and code as a separate AI reviewer, starting with the manuscript. I used the [common exact law lemma](../heterogeneity/matrix.tex) as a premise and checked its application to this game. I then consulted the [earlier review](interval-review.md) and reused its independent generator and scalar inversion for the computational checks. This review covers synthetic data only.

## Which event justifies the conditional bound?

Holding the old archive fixed, coverage of the four scaled gains controls the interval actions. An updated action uses the estimated linear part $l_i$ with a *new* estimate of $T$. Cancellation between errors in these two parts on the old archive can disappear after commissioning.

Take $B=M=4096$, $n=128$, $c=.10$, $\kappa=.04$, $q=1$ and $\alpha_0=.05$. Let every market use $p(x,y,z)=(1+.8z)/8$. For each of the eight profiles take 512 old markets consisting solely of 128 copies of that profile. This archive has positive probability since every atom has positive mass.

* The true interaction is zero. The scaled gains $(.7,-.9,-.9,.7)$ all lie in the reported intervals $[-1.28922,1.05482]$ to displayed precision. The mean of $Z$ is .8 and the archive gives an interval of about $[-.05734,.05734]$.
* The rule buys and updates all cells. The common switch probability is $P(K>2252)$ for $K\sim\mathrm{Bin}(4096,1/2)$. The resulting conditional expected cost is $.35+.04+.1P(K>2252)=.390000000008$, above the reported $.244844648793$.
* The example falls outside the joint confidence event. The proposition allows such archives. In the original comparison (SHA-256 prefix `db9e44f93440`) gain coverage alone triggered an assertion of the conditional cost bound. The corrected version checks the six means and $T$, verifies the implied gain and linear-part bounds, and records gain and moment coverage separately. The [negative control](check_frontier.py) exercises the example.

The reported confidence is over draws of the old archive. At a covered archive, the loss averages over the commissioning coin, independent panel, new request and action randomization. A particular realized panel can exceed the forecast. Simultaneity over fees and caps follows because these choices leave the confidence event unchanged.

## Why the two promises can coexist

**Audit frontier.** For a crossing interval write $a=-L$, $b=H$. Averaging the equalized regrets $ab/(a+b)$ across cells is bounded by the same expression at the average endpoint distances, by concavity. One-sided intervals can contribute two zero distances. At radius $e\le1$, the average capacities are $1+c,1-c$ and the total endpoint distance is at most $2e$. The maximizing positive distance is $\min(e,1-c)$, giving $D_c(e)$. The unrestricted rule and the capped rule thus share the same scalar comparison.

For the lower bound, the contracted endpoints and $c$ all give positive row probabilities when $c<1$ and $w>0$. The smallest nuisance eigenvalue at each is $s-|t_0-t|>0$, with trace $6s$ eventually below $(n-1)h_n^2$. The common-law lemma therefore enforces the *same* purchase probability $\lambda$ at the endpoints and at indifference. The endpoint game costs at least $\lambda\kappa+(1-\lambda)D_c(w)$ in the limit as contraction vanishes. Minimizing over $[0,q]$ recovers the proposed expression. At $c=1$ or $w=0$ the lower bound is zero. Necessity of buying when $\kappa<D_c(w)$ concerns the supremum over indifferent populations for unrestricted optimal risk. The populations can change with $n$.

**Centered bound.** With the notation of the proof, expanding the centered linear term and the uncorrelated pair products gives

$$
\operatorname{Var}(V_b)\le r(1-r)/n+8(1-r)\sqrt{\gamma rh/n}
                         +4\gamma rh+2\gamma r^2 .
$$

The weighted second moment used in the covariance step is $(r-E Z^4)/(1-r)\le r$ for $r<1$. Subtracting the variance bound and $w^2$ from $C_n w^2/r$ gives the manuscript's slack. Its mixed term is dominated by $3\gamma r+2C_n h$ since $3nC_n\ge8$ for $n\ge2$. At $n=1$ the inequality follows directly from $Z^4\le Z^2$. The Jensen step uses the probability weight $V_b/w$ when $r>0$. Fair signs with $b=0$ give the second-order coefficient $-C_n/2$. Optimality for every fixed $\lambda$ remains unproved.

**Joint guarantee.** Six projections use 12 centered tail events and up to six raw events. The six mean intervals use 12 product tails and 12 Hoeffding tails. The grid adds no events because, for each statistic at a fixed true moment, the rejection sets are nested. The raw and centered statistics require separate accounting.

The unconditional risk argument needs expected errors even on uncovered archives. Conditional on latent laws, the variance of the linear noise term in $W$ is at most $4[n\overline{(\mu-\bar\mu)^2}+\bar\mu^2/n]/B$. The centered quadratic term has variance $O(1/B)$ by the fourth moment of independent bounded row sums. For $D>2$, $E[W\mid p_1,\ldots,p_B]-1\ge D-1-1/B\ge D/4$, so the probability of a downward deviation to $W<1$ is uniformly $O(1/B)$. For smaller $D$ the expected absolute deviation from the conditional mean is $O(B^{-1/2})$. These two cases control expected missed distances. If lower and upper endpoints cross, the distance to their midpoint is bounded by the sum of the two one-sided violations.

The quadratic identity for the complementary sum and difference makes the average of the six diagonal statistics control the interaction half-width. Profile projection can only contract that width. The larger cell capacities add $O(\epsilon)$ because their average is at most $1+3\epsilon$. Finally

$$
R_0-q(\Delta-\kappa)_+\le F_q(R_0)+q(6\epsilon+M^{-1/2}).
$$

The post-purchase bound already includes the independent panel error. This retains coefficient one on $M^{-1/2}$ and leaves no fixed confidence-error penalty in limiting risk. These claims concern the exact mathematical rule. The numerical implementation uses floating-point padding and a $10^{-13}$ decision tolerance, with that tolerance included in its post-purchase allowance. It omits the optional raw test for even $n>4096$.

## Reproduction and comparison

The [protocol](plan.md) matches revision `5e64b49`. I used its synthetic seeds $[616807,i,r]$, 14 scenarios, 256 replicates each and the same $B,M,n,c$ as above. The frozen rule used 30 events. The post hoc rule used 42 with all optional intersections enabled. The independent replay uses scalar root finding for the product tests, all 64 corners for linear bounds and explicit integration over all 4,097 binomial panel totals. It evaluates the two policies on the same archives. The manuscript table uses a single shared panel draw for Frozen and Always. The paired differences below integrate both policies over the panel.

I reproduced both CSV files byte for byte. All 98 numerical entries in the manuscript table agree with the recorded values at the displayed precision. The independent calculation matched the means and standard errors of purchase probability, both integrated losses, their paired difference, the revised forecast and its success indicator, and both revised coverage indicators to absolute tolerance $10^{-9}$ across 210 scenario, fee and cap combinations.

| $T$ | Frozen purchases | Revised purchases at $q=1$ | Frozen integrated regret | Revised integrated regret | Paired change | MC standard error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| .08 | 44/256 | 18/256 | .01415416 | .01085500 | −.00329915 | .00062522 |
| .12 | 31/256 | 6/256 | .01251736 | .00891497 | −.00360240 | .00061822 |

The revised rule still loses to the common-law comparator in both rows. In the two cancellation cases the revised integrated regrets at $q=1/2$ are .09545182 and .11002630, up from .04 at $q=1$. These comparisons use samples seen during revision. The paired standard errors describe variation across these replications and do not adjust for developing the rule on the same data.

The common-law implementation clips $U$ to $[-1,1]$ on 96 archives at random strength .50 and 196 at strength 1. No action changed in any of the 3,584 archives when omitting this clipping. The original diagonal comparator can retain a nonzero center at unit radius. The supplementary alternative resets that center. Both compare heuristic acquisition decisions. Neither has the joint rule's confidence guarantee.

The revised rule covered all four gains on 3,584 archives and all seven moments on 3,579. The frozen simultaneous event also held on 3,579 archives. The integrated loss stayed within the reported forecast throughout the tested grid. This empirical frequency cannot replace the sampling argument or establish field performance.

From the repository root under the locked project, use one core and a 2 GiB address-space limit. The local replay used Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. The following commands keep independent reruns outside the source tree.

```bash
ulimit -v 2097152
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
work=agents/collaborative-memory/assurance
output="$(mktemp -d)"
review_python() { taskset --cpu-list 15 uv run --locked --offline python "$@"; }
review_python "$work"/check_interval.py
review_python "$work"/check_frontier.py
review_python "$work"/check_final.py
review_python "$work"/simulate.py --out "$output" --details
review_python "$work"/compare.py --out "$output"/comparison.csv
cmp "$output"/results.csv "$work"/results.csv
cmp "$output"/comparison.csv "$work"/comparison.csv
```

At review the SHA-256 prefixes were `dd4fd5ee9957` for the frozen policy, `aaf553751cc5` for the simulator, `810be05a6289` for the revised planner, `db357a34f4bc` for the corrected comparison and `80b630bfd8ac` for the independent replay. The [frozen](results.csv) and [revised](comparison.csv) outputs had prefixes `72a35de27ed3` and `543dffc41f1e` respectively.
