# Final independent review of the single-table results

19 December 2026 · AI mathematical review of [large.tex](large.tex), the independent-sample consequences in [entropy-review.md](entropy-review.md) and the [simulation proposition](simulation.md). I used the model in [feedback.tex](feedback.tex) and the proofs in [upper.tex](upper.tex), [lower.tex](lower.tex) and [extensions.tex](extensions.tex). Snapshot identifiers appear below. All logarithms in this note are natural.

**Recommendation.** Retain the $N\ge C_qD$ entropy proof. I found no reason to revert to the $D\log D$ argument. Both supplementary-bit lower bounds follow, including the recovery of the population order at $N\ge Cr^2t^\delta$ for fixed $\delta>0$. The three sample sizes with a fixed independent encoder sample exhibit strict nonmonotonicity for all sufficiently large $t$ when $m\ge tr$. The bidirectional simulation result also passes, with its separate request distribution and a growing family. These conclusions are independent of the external bound for counting matrices with a prescribed Gram.

**New derivation during this review.** The entropy error can be stated as $O_q(D^2/N)$ with no additive constant. Its dependence on $D,N$ is sharp uniformly over the allowed laws, even with the uniform law's moments through order four. I give the argument and finite checks below so the refinement can be reviewed separately. Sharpness of an entropy estimate does not establish the smallest table size that forces a prediction cost.

## Checking the proof at linear sample size in the number of counts

Here $D=d(d+1)/2$, $T$ consists of integer zero-one singles and pairs, $\psi$ of their sign counterparts, $T=b_0+L\psi$, $P\ge qU$, and $\Sigma=\operatorname{Cov}_P(T)$. In this section $k=N-2D$.

1. **The coarse estimate.** The earlier columns determine their own signed counts. Given the columns one can compare two independent current columns. At each disagreement, the difference sign and its products with previous signs form a uniform sign vector after averaging over those previous columns. This averaging occurs outside the conditional collision sum. The event of fewer than $l/4$ disagreements costs at most $e^{-l/8}$, absorbed into $l^{-j/2}$ once $l\ge C d\log(2d)$ and $j\le d$. Summing the conditional entropy lower bounds recovers $(D/2)\log l-O(D)$. Conditioning on mixture labels and nonuniform rows extends the result to $P$ and preserves the count lattice by translation. In particular $l=D$ works with an enlarged additive constant covering the finitely many exceptional $d$.
2. **No extra frequency peaks.** For fixed pair frequencies each single frequency in $L^\top\theta$ traverses one interval of length $\pi$. Moving it by $\pi$ changes a row phase by a constant sign. The folded box has the correct Jacobian for the modulus, and retaining the original torus in Parseval avoids any periodicity assumption on a complex-valued tilt factor. The coordinate flip forces $r_i=O(\beta)$ when $\beta$ is small, since every pair cosine is nonnegative. For a resampled subset every touched monomial appears once with each set of independent signs, with distinct Walsh labels. Its phase difference has variance between $\sum_I r_i$ and $2\sum_I r_i$. At the first crossing of $1/100$ this variance is at most $4/100$, for which $V/2-81V^2/24\ge V/4$. This proves the dimension-free gap. Under allowed tilts the deleted uniform mass is $O(\|v\|^2/q)$. The fourth moment of the uniform difference controls deletion by Cauchy–Schwarz both in the quadratic form and in $1-\cos$, using boundedness for large frequencies.
3. **The local Gaussian comparison.** Under the tilted law the independent difference has covariance $2C_v$. Removing the submeasure $\omega$ leaves $C_v=A+\int ww^\top d\nu/2$. The remaining exponential $g$ is positive and is a characteristic function, so the shifted Gaussian integral is maximized at zero by the cosine formula. Those two properties give a genuine probability measure $\mu$ and the required sub-Gaussian bound. In the ratio of the Gaussian integral at $C_v$ to $J$ the exponent is $-k\int((w^\top u)^2/2-1+\cos(w^\top u))d\nu/2$. Jensen bounds this ratio from below. The fourth moment coefficient $k/48$ and $\|w\|\le2\sqrt D$ give the advertised upper bound on $J$. No moment assumption on nonuniform rows beyond their bounded support is hidden here.
4. **Discarding heavy atoms.** Write $p$ for a small group's success probability. Its conditional covariance on success has trace at most $D^2/p$ by centering at the original mean. Uniform jitter turns discrete entropy exactly into differential entropy. On failure the number of possible values is at most $D^{D/2}e^{-aN}$. Combining the two upper bounds gives $(1-p)aN\le O_q(D)+(D/2)p\log(1/p)$ and hence $1-p=O_q(D/N)$. This includes the case of an empty failure set. If $p=0$ the first bound is omitted and the inequality already contradicts $N\ge C_qD$ for large $C_q$.
5. **Why two groups suffice.** The successes concern disjoint blocks, independent of the main block. The modulus of their product is $|F_v|^2$ since the groups have identical conditional laws. Parseval charges the heavy-atom cutoff once and uses the remaining mass to pay $M(2v)^D$. With $x=N/D$, the log of the outer bound relative to $(2\pi k)^{-D/2}$ is at most
   $$
   -a'_q D(x-2)+aDx+D\log 2+(D/2)\log(2\pi(x-2))+2\log(1/p).
   $$
   This is $-\Omega_q(N)$ uniformly at large $x$. In the inner integral the two factors cost at most $M(v)^{2D}/p^2$. Factoring out $M(v)^N$ is valid in both regions because $M(v)\ge1$. The Fourier normalization and the Jacobian turn the local bound into $\det(2\pi k\Sigma_v)^{-1/2}$.
6. **The adaptive tilt.** The inequality holds for every fixed pair $(s,v)$, so evaluating it at a function of hidden rows is valid. For $v_0=k^{-1}\sum Y_i$ the exact fourth moment is $(\mathbb E\|Y\|^4+(k-1)(D^2+2D))/k^3$. In $\mathbb E(M(2v_0)-1)^2$ the order-$1/k$ terms cancel because $\mathbb E\|2(Y+Y')\|^2=8D$ and $\mathbb E\|2Y\|^2=4D$. The uniform Taylor remainder is $O_q(D^2/k^2)$. Thus truncation to zero on the bad event $B$ costs $O_q(D^2/k)$ in $k\mathbb E\|v\|^2$. Applying Cauchy–Schwarz separately in every unit direction gives $\|\mathbb E v\|\le\sqrt{\Pr(B)/k}$. Conditional independence now bounds the entire two-group cross term by $O_q(D^2/k^{3/2})$. The determinant comparison uses original expectation-one weights $(h^\top W)^2$ for each tilted eigenvector. Its expected linear term has the same bound since $\|b_*\|=O_q(D)$. This leaves the necessary $D/2$ nats from the likelihood term. On failure, the sum's conditional entropy exceeds or equals the main block entropy by independence. This recovers the leading term even on failure, limiting the weighted loss to $O_q(D^2/N)$.

The uniform case is related to a walk on pair signs. [Davis, Theorem 1.1](https://arxiv.org/pdf/2603.30013#page=2) counts returns to zero in a cubic regime. [Bobkov and Marsiglietti, Theorem 1.1](https://arxiv.org/pdf/1903.03666#page=1) treat entropy convergence under independent smoothing with restrictions on the smoothing characteristic function. Neither cited statement gives this uniform finite-$N$ entropy error for arbitrary mixtures dominating the cube. I make no priority claim. The [earlier literature review](../novelty-audit.md) covers precedents for the coarse collision argument.

## Removing the additive constant

Write $G_N=\tfrac12\log\det(2\pi eN\Sigma)$. For every integer $N\ge1$ the proof above yields
$$
-G_\mathrm{err}\le H(S_N)-G_N\le O_q(D/N),\qquad
G_\mathrm{err}=O_q(D^2/N).
$$
The upper bound follows immediately from the unit-box jitter and $\operatorname{tr}\Sigma^{-1}\le24D/q$. The following details are needed on the lower side.

* For $N<C_q d\log(2d)$, $N\log(2N)=O_q(D)$ and $G_N\le(D/2)\log(2\pi e N)$, so $H\ge0$ suffices. Up to a fixed $q$-dependent multiple of $D$ the coarse estimate suffices when applicable. Above that and up to any fixed $q$-dependent multiple of $D^2$, the proved additive constant is absorbed into $O_q(D^2/N)$.
* For $N\ge C'_q D^2$ with $C'_q$ sufficiently large, $aN\ge (D/2)\log D$, so every group is good and $p=1$. Replace the local integration radius by $R=k^{-1/4}$. On this ball the error from $\omega$ is at most $\exp(C_q k\|u\|^4)\le1+C''_q k\|u\|^4$. Integrating against the original $\mu$ gives $1+O_q(D^2/k)$ since $\mathbb E_\mu\|u\|^4\le D\sum_j\mathbb E_\mu u_j^4=O_q(D^2/k^2)$. The comparison for $J$ already has factor $\exp(O_q(D^2/k))$.
* The intermediate shell relative to the Gaussian integral is at most $\exp(-a'_q\sqrt{k}/2+O_q(D))=O_q(D^2/k)$ using $\det C_v\le1$ and large $C'_q$. The outer frequencies have exponentially small relative cost by step 5. Add these small errors to the main factor before taking logs. All subsequent errors in step 6, including $D\log(N/k)$, have the desired order.

## A family attaining the entropy error

For all sufficiently large $d=2^s-1$ there is a single $P\ge U/2$ with the same first four sign moments as $U$ for which
$$
G_N-H(S_N)\ \ge\ cD^2/N\qquad(N\ge D)
$$
with absolute $c>0$. The law can be chosen independently of $N$. This construction uses the classical small sample spaces for limited independence. [Alon, Babai and Itai, §6](https://web.math.princeton.edu/~nalon/PDFS/Publications2/A%20fast%20and%20simple%20randomized%20parallel%20algorithm%20for%20the%20maximal%20independent%20set%20problem.pdf#page=12) use the powers $j,j^3,\ldots$ and an extra constant bit for odd orders of independence. Here four-wise independence suffices.

Let $F$ be the field of $d+1$ elements, $\ell:F\to\mathbb F_2$ nonzero and linear over $\mathbb F_2$, and $K=(d+1)^2$. For $r=(a,b)\in F^2$ form the row $x_r$ with entries $(-1)^{\ell(ja+j^3b)}$ for $j\in F\setminus\{0\}$. All singleton labels $(j,j^3)$ and pair sums of labels are distinct and nonzero. Indeed include 0 and view singles as pairs with zero. The sum of two distinct field elements $u,v$ and the sum of their cubes determine their product by $uv=((u+v)^3+u^3+v^3)/(u+v)$, hence determine the unordered pair. Each nonzero label gives a fair sign under uniform $r$. Thus the law $P$ mixing uniform $r$ and $U$ equally has $\mathbb E\psi=0$, $C_P=I$, and every product of one through four distinct signs has mean zero.

Let $A$ have rows $\psi(x_r)^\top/\sqrt K$. Then $A^\top A=I$ by the same argument. Add independent uniform noise $B$ on $[-1/2,1/2]^D$ to $S_N$ and put
$$
Z=L^{-1}(S_N-N\mathbb E T+B)/\sqrt N,\qquad
W=AZ+(I-AA^\top)G
$$
where $G$ is an independent standard Gaussian in $\mathbb R^K$. An orthogonal change of coordinates separates $Z$ from a standard Gaussian complement. Relative entropy against a product Gaussian dominates the sum over coordinates by the chain rule. Writing $\gamma_j$ for standard Gaussian law in dimension $j$,
$$
G_N-H(S_N)+\frac{\|L^{-1}\|_{\rm F}^2}{24N}
=D_{\rm KL}(Z\|\gamma_D)=D_{\rm KL}(W\|\gamma_K)
\ge\sum_{r}D_{\rm KL}(W_r\|\gamma_1).
$$
The first identity uses $h(S_N+B)=H(S_N)$ and the noise contribution to the second moment.

For each $r$ put $\xi=\langle\psi(x_r),\psi(X)\rangle/\sqrt K$. Then $\mathbb E\xi=0$, $\mathbb E\xi^2=D/K$ and
$$
\xi=\frac{(1+x_r^\top X)^2-(d+1)}{2\sqrt K}
\ \in [-1/2,D/\sqrt K].
$$
With probability at least $1/(2K)$ the row equals $x_r$. Consequently $\mathbb E\xi^3\ge D^3/(2K^{5/2})-1/8=\Omega(\sqrt D)$ since $K\asymp D$. Also $\mathbb E|\xi|^j=O(D^{(j-2)/2})$ for $j=3,5$.

Take a fixed sufficiently small $u>0$ and let $z=\mathbb E e^{iu\xi/\sqrt N}$. The real part lies in $[1-u^2/(2N),1]$. Taylor's formula gives
$$
\Im z=-\frac{u^3\mathbb E\xi^3}{6N^{3/2}}
       +O(u^5D^{3/2}/N^{5/2}).
$$
For $N\ge D$ the remainder is at most half the leading magnitude by the choice of $u$. Thus $|z|^N$ is bounded below by an absolute constant and $N|\arg z|\asymp u^3\sqrt{D/N}$ with $N|\arg z|\le\pi/4$ after decreasing $u$. It follows that $|\Im z^N|\gtrsim\sqrt{D/N}$. The noise in $W_r$ independent of the rows has a real characteristic function bounded below at $u$ by a positive constant. The Gaussian variance is at most one, and the symmetric box contribution has variance at most $\|L^{-1}\|_{\rm F}^2/(12N)\le2D/N$. Use $\cos x\ge1-x^2/2$.

Hence $|\mathbb E\sin(uW_r)|\gtrsim\sqrt{D/N}$, whereas the standard Gaussian expectation vanishes. Total variation is at least half this difference, and Pinsker gives $D_{\rm KL}(W_r\|\gamma_1)\gtrsim D/N$. Summing over $K$ and subtracting at most $D/N$ for the noise proves the claim. This example limits the accuracy of a uniform Gaussian entropy replacement. It alone gives no lower bound on information between two table-generating laws.

## From entropy to bits

* The added $R_A$ condition holds before selecting $A$ by the overlap estimate and Markov's inequality. It can be intersected with the original good event at a cost $o(1)$, retaining the conditional mass and signal used in [the row-matching lemma](lower.tex). In $X=v+\xi$ the zero diagonal of $H$ removes potentially nonorthogonal squared-noise terms. The conditional variance gives $3\operatorname{tr}(H^2B)/8+9\|H\|_{\rm F}^2/8$, and the cross product in the random conditional mean adds $\operatorname{tr}(HBHB)/64$. Since $u^\top Ku=2\operatorname{tr}(HWHW)$ these dominate $u^\top Ku/128$. The final weight $1/16$ gives the claimed $1/2048$.
* The two cancellations serve different purposes. $\alpha=(b_1+b_2)/8$ fixes the second moments. The coefficient of $\mathcal B(M_V)$ in the fourth moment vanishes by $\sum_i(1-\gamma_i)b_i=0$. On overlapping pairs, the raw moment formula gives exactly one or $F_{kl}$. On disjoint pairs, sign reversals allow only perfect matchings through second order. Two independent bivariate blocks give their coefficients, and analyticity near identity in fixed dimension four makes the cubic error uniform. After compression by $J$, the two quadratic terms cost $\|F'\|_*^2+\|F'\|_{\rm F}^2/2=O(n^2)$. The overlap and cubic remainders cost $o(n^2)$ since $d=O(n\log n)$. The private outer product costs $O(n^2)$ by $vv^\top/n\preceq C'W$. The log determinant interpolation runs between the actual scaled covariances and their prior mean, each above $I/2048$.
* For fixed $h$ the test profile and the whole transcript are independent given $V$. For a coin report one may generate the two training experiments independently given that same $V$. The table informations add as an upper bound by conditional independence. Conditioning on both tables and independent public coins leaves at most $2b\log 2$ nats for the messages regardless of dependence on their own tables. The row-matching proof requires this information bound on the whole transcript. In the query reduction on copies, all counts are determined before copies and the good query event is uniform on underlying ordered choices. The constant uniform component is required only before copying.
* The coarse cap makes $I_*=O(d^2)$ arbitrarily small relative to $nd$ by a fixed small dimension fraction. The sharp cap gives $d^4/N\le n^2$ and $d^2/N\le n/\sqrt N$, so the fixed threshold on $D_0/n$ can be chosen after the information constants. Below that threshold, $\log(1+D_0/n)=O_c(\min(1,m/n))$ and the coarse inequality suffices. The fourth root in the cap loses only a constant inside the logarithmic order. There is no use of a monotonicity assumption in $N$.

## Three sample sizes with a fixed private sample

Keep $m\ge tr$ and $N_e=\lceil Ar\rceil$ training profiles at the encoder. Vary the size of a **single**, independent, exact empirical table offered to both parties. No previous release or population pair table is free. For each task separately and jointly the following comparisons in [entropy-review.md](entropy-review.md) pass.

1. When $N\le a_c r$ a known-law encoder in the means-only experiment could send the $mN$ bits of the table-generating sample and then the proposed message, simulating its own private sample too. Thus $mN+b\ge c'_{c}mr$. Taking $a_c<c'_c/2$ gives the lower bound. Transmitting the private sample suffices.
2. At $N=N_e$ let $Q$ be a nearest empirical law to the private empirical law $\widehat P$ among all size-$N$ realizations of the released table. The actual generating law $\widetilde P$ is in the list, so $\Delta_t(P,Q)\le2\Delta_t(P,\widehat P)+\Delta_t(P,\widetilde P)$. One realization of $Q$ is specified by $N\operatorname{rank}(H)\le N^2$ bits via the public basis. No alignment with the private rows is needed. Marginalizing a uniformly random larger query bounds every shorter error as well.
3. At $N\ge Cr^2t^\delta$ use the table-indexed cover and add its radius to the preceding triangle inequality in $\Delta$. The sample expectations are $O(\sqrt{2^t/N_e}+\sqrt{2^t/N})$, adjustable by $A$ and the cover radius. The matching lower bound allows an encoder knowing $P$, which can simulate its independent private sample.

The first and last costs exceed the middle **upper bound** by factors tending to infinity. The resulting decrease and increase compare three sizes. They do not assert monotonicity on either intervening interval. The separate cardinality improvement relying on an external counting theorem was unnecessary here and I did not certify that theorem. At the reviewed snapshot the paragraph following Corollary 3 of [feedback.tex](feedback.tex), the open-gap language in [extensions.tex](extensions.tex), and the [study summary](README.md) need updating when these results are integrated. Recovering the actual training sample uses alignment. Achieving the stated expected risks can instead use a compatible representative.

## Simulation in both directions

The two private groups in [simulation.md](simulation.md) pass the following checks.

* The local $0/1$ lattice has full span by subtracting singletons from the two-item outcomes and using the empty outcome. Equal covariance and mean give a cubic characteristic-function difference. Fourier inversion at fixed dimension 21 bounds each atom difference by $O(\ell^{-11})$. A fixed-radius central region on the $\sqrt\ell$ scale has $O_R(\ell^{21/2})$ lattice points. Chebyshev handles the complement. This proves $a_\ell\to0$. Multiple global maxima of the Poisson average cause no problem because the outermost ones are used on opposite sides.
* Each block spends probability $p_*+p_g/2\le\lambda_+/N_0$. The total for all blocks is at most $1/32$, leaving room for the common events. The two flags identify active rows in aggregate. Between blocks or between a block and a filler, a simultaneous pair of negative signs requires the all-negative event. Pairs of fillers are deterministic products equal to one. Once activation counts are given, the remaining event counts are ancillary, independent of the signs and active tables. The reconstruction in both directions makes the posterior factorization valid even though the multinomial activation counts are dependent.
* Conditional on counts, the variance of the average absolute posterior bias about the average $a_{L_j}$ is at most $1/M$. Pairwise convergence of the activation counts at bounded intensities and Markov's inequality at diverging intensity suffice for the latter average. The compactified subsequence argument covers arbitrary varying sample ratios. Conditioning on the source table and all simulator coins leaves the posterior independent across signs, so the second variance bound $1/M$ is uniform over simulators. Extend the target rule arbitrarily to tables outside its support. The event that the score exceeds $A_*-\gamma/2$ then separates the joint laws of parameter and output. Its TV bound equals the prior average in the proposition because the prior is common. This is the directed deficiency criterion up to choice of normalization, as in [On Experiments, Definition 25](https://arxiv.org/pdf/2508.08288#page=17). Here TV lies in $[0,1]$.
* The targeted request advantage follows from conditioning on activation and revealing block identity. The original prediction problem draws coordinates uniformly and weights feedback by its actual law. Neither the directed deficiencies nor the targeted hit gap by themselves establish the three-size supplementary-bit comparison.

## Independent finite checks

The base revision was `342c9a6` with uncommitted study files. SHA-256 prefixes for the snapshots were `8418b4db044a50cc` for `large.tex`, `ecc7384dcf3458c4` for `entropy-review.md`, `ce002a8bf42b2114` for `simulation.md`, `c2dce0ef95424e65` for `feedback.tex`, `065c2a31f8836e61` for `lower.tex`, `57187aa6ef6b6b46` for `upper.tex`, `c1e816ba16518009` for `extensions.tex`, and `fbc425c3b20878cf` for the root `uv.lock`. Run [verify_final.py](verify_final.py) (`6119086c7ae54bd6`) from the repository root with one allowed CPU. The inputs are synthetic. The simulation checks enumerate all possibilities at the stated sizes. There is no random seed, data split, fit or stored dataset.

~~~sh
ulimit -v 2097152
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset -c 0 uv run --locked --offline python agents/collaborative-memory/relearning/verify_final.py
~~~

| Active rows | Multisets | Tables | TV of tables | TV of full sample |
|---:|---:|---:|---:|---:|
| 1 | 64 | 64 | $1/2$ | $1/2$ |
| 2 | 2,080 | 2,080 | $1/2$ | $1/2$ |
| 3 | 45,760 | 45,760 | $11/16$ | $11/16$ |
| 4 | 766,480 | 763,680 | $11189/16384$ | $11/16$ |

The integer calculation weights every multiset by its multinomial multiplicity, then sums signed likelihood differences before taking absolute values. At four rows the table loses $75/16384$ of TV. For a separate two-block diagnostic with one filler, $p_0=1/8$ and $p_1=1/16$, the four parameter values give identical moments through order four. Across all 132 supported rows and 8,778 two-row tables the cross terms, posterior factorization and sufficiency of the decoded local observations passed exact integer checks.

For the entropy example the script checks label uniqueness exactly, then evaluates the projected sine test at frequency one in double precision via the Walsh transform and the analytic box characteristic function. At $d=511$, $D=130816$, the numerical lower certificates for $(G_N-H(S_N))N/D^2$ at $N=D,5D,17D$ were $0.00007056,0.00007337,0.00007388$. At $d=31,127$ the same certificates were negative and inconclusive after subtracting the jitter cost. These computations neither evaluate the full high-dimensional entropy nor certify a universal numerical constant.
