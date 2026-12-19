# Independent review of one empirical pair table

19 December 2026 · Second AI statistical-theory review. I checked the argument in [the candidate](large-N-candidate.md) against the model in [the manuscript](feedback.tex), including its dependencies in [the population converse](lower.tex) and [the training analysis](extensions.tex). I also checked the list, decoder-only and intermediate-sample arguments proposed in [the first review](audit-core.md). Throughout, $N$ counts training rows, $n$ counts latent rows, and $B_t=2^{t-1}$ replaces the population converse's local use of $N$. Logs in this review are natural unless marked otherwise.

**Verdict.** The proposed large-sample lower bound survives my review, including the logarithmic factor, the fair-coin task and randomized messages. It concerns one exact aggregate. The $(a,G)$ shared by the hard laws are population moments. Their sample tables are random and can differ. Side information is free, a fresh query is independent of training given the law, and the charged message has a fixed maximum alphabet size $2^b$. Giving the encoder the whole law in addition to the sample is harmless for the converse. An upper bound for an encoder relying on training still needs $N\gtrsim r$.

I found two presentational risks. Explicitly separate the internal dimension $d$ from the ambient dimension $m$ in all sample-size conditions. Also state the order of choice of the constants in the argument using (9), since no unspecified constant in a table-information bound can simply be subtracted from an unspecified lower-bound constant. I give detailed checks below. The last section develops a **new, separately reviewable** entropy bound. My verdict on the submitted derivation does not rely on that extension.

## The original entropy lemma and its application

1. The affine change to binary counts matters. The pair row of $L^{-1}$ has entries $4,-2,-2$ and squared norm 24. Hence $\operatorname{tr}\Sigma^{-1}\le 24D/q$. Also $\|\Sigma^{-1/2}(T-\mu)\|^2=(\psi-\mathbb E\psi)^\top\operatorname{Cov}(\psi)^{-1}(\psi-\mathbb E\psi)\le 4D/q$. This bound uses the full covariance along the change of basis. Using only the smallest eigenvalue of $\Sigma$ would lose a dimension factor.
2. In the second-difference estimate in (2), the four conditional expectations of the phase errors sum to **four times** the unconditional expectation under the uniform law. No pointwise control for a fixed assignment is needed. The corresponding sum for the first difference has factor two. The resulting $d$ single-frequency bounds cost $O(d^3\delta)$ in squared norm, and all pair-frequency bounds cost $O(d^2\delta)$. This also rules out an additional lattice-volume factor.
3. In (3) the Hessian of the log moment generating function is the tilted covariance. Density ratios bounded by $e^{\pm2a}$ bound variances by minimizing over the centering constants. In (4), the independent-copy difference contributes exactly twice the variance. Using $1-\cos u\ge u^2/2-u^4/24$ on the stated ball therefore yields $\beta$ as written, and integration of $|\phi|^N$ contributes $\beta^{-D/2}=\exp(O_q(1))$. Outside the ball the exponent is at least $c_qN/(d^5 D)\ge c_qN/d^7$. For $N\ge C_qd^{10}$ this dominates $(D/2)\log(2\pi N)$ uniformly, by increasing $C_q$ first. Hadamard's bound gives $\det\Sigma\le 1$.
4. At radius $\|z_s\|\le d^2$, $a\le 2\sqrt{D/q}\,d^2/\sqrt N=O_q(d^{-2})$. For iid centered isotropic rows $Y$, the exact fourth moment of the standardized sum is $\mathbb E\|Y\|^4/N+(1-1/N)(D^2+2D)$. Dividing by $d^4$ bounds the omitted second moment by $O_q(1)$. This recovers $D/2$ nats from the likelihood ratio. A bound using the central atom alone misses this term.
5. The jittered count covariance is $N\mathbb E\Sigma_V+I/12$ precisely because the mean is common. The jitter adds at most $\operatorname{tr}[(\mathbb E\Sigma_V)^{-1}]/(24N)$ to the Gaussian expression. In the log-determinant gap $2\log|\det L|$ cancels. Since every $\operatorname{Cov}_V(\psi)\succeq qI$ and has trace at most $D$, the coarser $O_q(D)$ information bound in (5) follows even if the conditional covariances have very different eigenvectors.

## Hard family, covariance and information

**Prior.** The random matrix bound really is unconditional. Before fixing $A$, the entries of $V-a_*A$ are independent and symmetric with variance $4p(1-p)$. The symmetric dilation has independent upper-triangular entries, maximum entry at most 2, variance row sum at most $4n$ and size at most $n(1+t)$. Taking a tail displacement of $\sqrt n$ suffices for an absolute $C_3$ by [Bandeira and van Handel, Corollary 3.12](https://arxiv.org/pdf/1408.6185#page=20). Restricting $A$ before using this symmetry would require another argument. The new anchor event is valid before fixing $A$. For a nonempty product of $k$ distinct coordinates, the two sets of sampled labels overlap with probability at most $4/n$. Off the overlap, centering kills the expectation over $A$ even if a label is repeated within one draw. The bound on $\mathbb E_A\|z_{R_A}\|_2^2/\sigma^2$ is $2(5/8)^t$. Thus the new exclusion costs $o(1)$ probability. The other exclusions cost at most $1/64+o(1)$, so Cauchy–Schwarz leaves $\sigma/2-\sigma/8-o(\sigma)>\sigma/3$ in the unnormalized first moment. The conditional-prior mass lower bound $1/24$ survives.

**The anchor.** With $u$ indexed by unordered pairs and $H_{ij}=u_{ij}/2$, the conditional linear term is $2v^\top H\xi$. The conditional quadratic term has variance $4\sum_{i<j}H_{ij}^2\operatorname{Var}(\xi_i)\operatorname{Var}(\xi_j)$ and is orthogonal to the linear term. Conditional variances are at least $3/4$ and $\mathbb E vv^\top=B/8$. The independent row signs give the additional variance $\operatorname{tr}(HBHB)/64$ from $a^\top Hb/8$. These lower bounds dominate

$$
\frac{1}{128}u^\top K u
=\frac{1}{64}\big(\|H\|_{\rm F}^2+2\operatorname{tr}(H^2B)+\operatorname{tr}(HBHB)\big).
$$

The anchor has no single-pair cross covariance by global sign symmetry. Its final weight $1/16$ yields the full covariance floor $\mathcal K/2048$ by total variance, including in the presence of the asymmetric spike.

**The two constraints.** In (6), $c_2=s^2/(1-s)$ and $-b_2>0$ for $0<s<1/2$, proving $F_2\succeq0$. The bound on $M_V$ gives $F_1\succeq -2sC_3^2 I$. The sine perturbation is bounded by $O(d(\log n/n)^{3/2})=o(1)$, after subtracting the diagonal in the linear term. The off-diagonal target entries are uniformly small so the principal arcsine has the required branch. The coefficient of $M_V$ in the pair means is $\alpha-(b_1+b_2)/8=0$. The coefficient of $\mathcal B(M_V)$ coming from the two Gaussian raw fourth moments is $-\sum_i(1-\gamma_i)b_i/8=0$ before the final half-weight. These are different cancellations. The uniform weight is $(5/8-\alpha)/2\ge1/4$ for small $s$. On any query the correction error relative to $\sigma$ is $O(t\sqrt{\log n/B_t})=o(1)$, uniform for fixed $c$.

**Checking (7).** At identical pairs, the first three terms give $1+2F_{jk}^2$, and the overlap terms give $-4F_{jk}^2+2F_{jk}^2$. At pairs sharing just $j$, the first two terms give $F_{kl}+2F_{jk}F_{jl}$ and the overlap term removes the product. For four distinct indices the stated expansion follows from the following scalar argument, which avoids differentiating a multivariate Gaussian density.

Take the four-coordinate Gaussian correlation matrix $R$, set $\rho=\max_{i\ne j}|R_{ij}|$, $A_0=I-R^{-1}=R-I+O(\rho^2)$, $G\sim N(0,I_4)$ and $Q=G^\top A_0G/2$. The fourth sign moment is

$$
(\det R)^{-1/2}\mathbb E\left[e^Q\prod_{i=1}^4\operatorname{sign}(G_i)\right].
$$

Use $1+Q+Q^2/2$. The remainder in absolute expectation is bounded by $\mathbb E[|Q|^3e^{|Q|}]/6=O(\rho^3)$ since $|Q|\le C\rho\|G\|^2$ in fixed dimension. Parity leaves only $G_1G_2G_3G_4$ in $Q^2/2$. Its coefficient is the sum of the three matching products of entries of $A_0$. Multiplication by $\mathbb E\prod_i|G_i|=(2/\pi)^2$ and substitution of $R_{ij}=\sin(\pi F_{ij}/2)$ yield exactly the three products of $F$ up to $O(\rho^3)$. The determinant factor is $1+O(\rho^2)$.

**Nuclear norm.** $JJ^\top=I$ makes $J$ a contraction. Each row obeys $\|T_0v\|^2\le C'n$ by the rank-one matrix inequality. Consequently the scaled row outer product has nuclear norm at most $(C'n)^2/2$. If $F'=T_0FT_0$, the scaled vector $K^{-1/2}f$ is $J\operatorname{vec}(F')/\sqrt2$. The diagonal of $F$ disappears under $S^\top$. The Kronecker term costs at most $\|F'\|_*^2$, and the vector term costs at most $\|F'\|_{\rm F}^2/2$. Since $F'$ has bounded operator norm and rank at most $2n$, the combined cost is $O(n^2)$. The overlap terms cost at most $6\|f\|^2$, because $\sum_j\|f_j\|^2=2\|f\|^2$. The disjoint remainder costs $O(d^3(\log n/n)^{3/2})=o(n^2)$ even at the cap. Centering is fixed for the full mixture, and the single-pair raw third moments are fixed at each $h$. Congruence cancels in (5). Integrating the derivative of $\log\det$ **between positive matrices**, never through the possibly indefinite common part, proves (8).

## Transcript and the three tasks

The row-matching proof applies to a random transcript by stopping at $I(V;M)$. Its first step integrates against uniform query cells, which are independent of $M$. Under the posterior draw, the high-order inner product is at least $\kappa^2\sigma^2/4$ in expectation. In the recurrence for $H_k$ the required induction inequality is $d(q-|\rho|)\ge k(q+q^{-1})$, used only for $k\le t$. Choose $\rho_*$ after fixing $c$ so $(2\rho_*)^{t/4}n=o(1)$. The cap controls $pt$, and $d\ge C_ct$ controls $pd$. The row Gram argument limits the number of candidates with correlation exceeding $\rho_*$ in absolute value, including negative matches. For the independent prior, conditional on acceptable flip counts, the entropy gap per coordinate is $H_2(p/2)-H_2(p/8)$. Its ratio to $p\log_2(1/p)$ tends to $3/8$ at zero and stays strictly positive up to $1/2$. Thus the union over signs, row indices, matched subsets and the factor 24 from conditioning are absorbed for large $C_c,t_c$. Binary data processing gives the stated positive information constant.

The reference event retains an absolute fraction $c_5$ of the unsigned mass and has a common feedback density $D_*\ge1/4$. Fix the references by averaging after the prior has been chosen. Set $\lambda=\alpha/2$. With $e$ the risk including training and with $z$ the common signed numerator on that event, $\|z-\lambda z_V\|_{1,E}=o(\sigma)$. I get the following bounds on expected wrong-orientation mass in signed-numerator units.

| Task | Bound on the reference event |
| --- | --- |
| Prediction | $\int_E(\lvert z\rvert-fz)\le 2e$ in expectation, also for a randomized action |
| Initial action | $e+\tau\sigma+8\lambda\sigma\sqrt{4e/(\tau\sigma)}+o(\sigma)$ |
| Coin | $2e+256\lambda^2\sigma^2+o(\sigma)$ |

The prediction row measures twice the loss in these units. For the initial action the density floor bounds false positives in uniform cells, and $\int_E D_*\le1$ handles missed negative margins. For the coin the two reference laws have opposite signed shifts at the *same* query. Their weighted regret difference is $\operatorname{sign}(z)\min(|z|,1/4)$. The $2e$ term comes from adding both absolute errors, and the clipping bound follows from $(|a|-1/4)_+\le4a^2$. The two algorithms may be simulated with conditionally independent sample sets for the same $V$. Their estimates need never be available together in the actual experiment.

The constants can be selected in this order. First take the absolute variance and reference-event constants. Next fix small $s$ so $\lambda$ handles clipping at every $\sigma\le1$, then $\tau,c_6,\kappa$. Choose the matching constants including $K_0$, then small $c_7$ and $\varepsilon_0$ to have $2\varepsilon\le c_6\sigma$ and $n=\lfloor c_7 B_t/\varepsilon^2\rfloor\ge B_t$. Enlarge $t_c,C_c$ as needed. The single $N$-row table or two conditionally independent tables carry at most the sum of their individual informations. Independent coins add none. Conditional on these tables and coins, the message alphabet adds at most $2b\log 2$ nats, with no independence assumption on the messages and rows.

For (9), write $x=d/n$. First choose a fixed threshold $T$ with $c_1\log(1+T/3)>2C_2$. When $D_0/n>T$, taking $d\ge D_0/2-1$ absorbs the table term. In the complementary branch $D_0=m$ eventually. Choose $0<\eta\le1$ with $C_2\eta<c_1/4$. For $d\le\eta n$, $\log(1+x)\ge x/2$, so the same absorption works. The capped dimension is then at least a constant times $\min(m,\eta n)$ and $m/n\le T$. The rate comparison constants are allowed to depend on $T,\eta$. Whenever columns are repeated, $d\gg t^2$. The chance of an extra position is at most $(t+1)/d$, and that of a repeated underlying index is $O(t^2/d)$. Conditioning on their absence preserves uniformity and costs at most a factor two in nonnegative risk. The entire repeated table is determined by the smaller one. For $m=O(t)$ there is no repetition in the small branch.

For the upper bound, the empirical distribution belongs to the family indexed by its own table. Use a deterministic cover at radius $\varepsilon/4$ or finer in the metric of [the upper bound](upper.tex). The empirical sampling term is at most $\sum_{s=0}^t\sqrt{2^{s+1}/N}=O(\sqrt{2^t/N})$, giving the result for $N\ge Cr$ with absolute $C$. I checked the key dependencies of that cover. The level indicator must stay inside the Bessel test function under the original law. In the centered tensor expansion each subset of $h$ labels has coefficient $(k)_h/(K)_h$, and the permutation sum consumes one trace factor per cycle of centered labels. In the random residual branch the variance estimate is valid before conditioning on the discrepancy cap, since the coordinate samples are fresh after selecting the hyperplane trial. The packing argument fixes the shared seed at a fixed public table. None of these steps requires that the population have the same second moments as its sample.

The stronger lower bound does not extend the noisy-copy claim in the population paper. The construction here has full support **before** deterministic column replication.

## Smaller tables and a decoder's private side information

**Conditional counting consequence.** The exact theorem needed is [Blackthorn, Theorem 3.1, p. 9](https://hexagonmath.org/pdf/2612.00850v1#page=9). I checked its statement and the following reduction. I have not certified its proof or replayed the reported formalization. The [version record](https://hexagonmath.org/2612.00850v1) describes an AI-generated preprint. Using $H=X^\top X$, choose basis columns $J$ by a rule depending only on $H$. The theorem's width is $N$, height $|J|\in[1,N]$, Gram matrix $H_{J,J}$ integral and diagonal $N$, so its row cap holds with $K=1$. It counts the integer possibilities for $X_{:,J}^\top$, hence bounds the subset of sign possibilities too. Each such realization extends to at most one full matrix via $X=X_{:,J}H_{J,J}^{-1}H_{J,:}$. No bits are needed for $J$ or for an extra choice of row permutation. Restricting to the empirical means or mapping to empirical laws cannot enlarge the list. Its log size is at most $O(\min(mN,N^2/\log(3N)))$. With $N=\lceil Ar\rceil$, the lower bound in [the training analysis](extensions.tex) at the slightly reduced tolerance ceiling then matches this order. The elementary $N|J|$ code remains available independently of this preprint.

**Independent rows and parity.** The two empirical laws can come from separate samples. If both parties know the table, the triangle inequality with the table's empirical law as a candidate gives the factor $2+1$ in the first review. With the table only at the decoder, a random parity test on the unary histogram arrays is an adaptation of [Kushilevitz, Ostrovsky and Rabani, §2](https://www.cs.princeton.edu/courses/archive/spr05/cos598E/bib/kushilevitz.pdf#page=4). A pair at average $\ell_1$ distance $x$ on $(t+1)$-coordinate marginals differs in exactly $N\binom m{t+1}x$ positions. With the stated Bernoulli probability the expected product of the two parity signs is $e^{-x/\varepsilon}$. This proves the disagreement formula. The list must be selected independently of the shared parity draws. Fix the number of tests using an upper bound $M$ uniform over the possible lists.

Changing one row changes $\Delta_t$ by at most $2/N$, so for large fixed $A$ the two distances from the truth are at most $\varepsilon/100$ except with probability $2\exp(-\Omega(N\varepsilon^2))=o(\varepsilon)$. This union bound allows dependence between samples. A candidate within $\varepsilon/50$ exists, and the disagreement probabilities there and beyond $\varepsilon/8$ have a constant gap. Hoeffding and a union bound cost $O(\log M+\log(1/\varepsilon))$ shared-randomness tests. On success the task risks are bounded by $2(\varepsilon/100+\varepsilon/8)$, with failure cost at most one after clipping. Marginalization gives the same bound at every shorter length. For real-valued population covers one must explicitly choose a fine enough cover, for example radius $\varepsilon/200$, before rounding each marginal on the common grid. Rounding by balanced integer counts gives error at most $2^{t+1}/M'$ per marginal. The large shared random array and list search are outside the bit charge. A known-law encoder can simulate the two independent samples and transmit table counts and the alleged message for the lower bound.

**Intermediate lower bound.** For $L$ uniform rows let $Z_j$ contain the sum of column $j$ and its inner products with columns $1,\ldots,j-1$. The conditioning step is

$$
H(Z_j\mid Z_{<j})\ge H(Z_j\mid X_{:,<j})
\ge -\log\mathbb E_{X_{:,<j}}\sum_z\Pr(Z_j=z\mid X_{:,<j})^2.
$$

Generate two independent current columns. The mismatch count is $h\sim\operatorname{Bin}(L,1/2)$. On each mismatch, the difference sign and that sign times each earlier sign form a uniform $j$-vector by an invertible transformation. This independence uses the average over earlier columns. Thus the quantity inside the log is the binomial average of $(2^{-h}\binom{h}{h/2})^j$, with value one at zero and zero for odd $h$. The region $h<L/4$ contributes at most $e^{-L/8}$, bounded by $L^{-j/2}$ for all $j\le d$ once $L\ge C d\log(2d)$. This gives $(j/2)\log L-O(j)$ per column.

Reveal the mixture labels and all nonuniform rows only in the conditional entropy lower bound. The unknown uniform rows are independent of them and contribute a translated copy of these counts, with $L\ge qN/2$ except with probability exponentially small in $N$. The resulting lower bound is $(D/2)\log N-O_q(D)$. The upper bound uses common means and univariate count variances at most $N$, so information is $O_q(d^2)$. Start with $d=m$ below the cap $\lfloor\gamma\min\{r,N/\log(2N)\}\rfloor$ and otherwise use the replication rule. Choosing $\gamma$ small also guarantees $d\le n$ and absorbs the table cost into $\Omega(nd)$. Since $N\gtrsim r$, the cap grows faster than $t^2$. This proves $\Omega(r\min\{m,r,N/\log(2N)\})$ without any counting preprint. It establishes order $r^2$ when $m\asymp r$ and $N\gtrsim r\log r$.

## Reproducibility of the checks

I reviewed the files below as present in the working tree. The SHA-256 prefixes identify their content independently of subsequent edits.

~~~text
1eb2dd29255031be  large-N-candidate.md
2496147e1d899c46  large-N-check.py
5c4476a51e2084cd  audit-core.md
065c2a31f8836e61  lower.tex
c1e816ba16518009  extensions.tex
57187aa6ef6b6b46  upper.tex
c2dce0ef95424e65  feedback.tex
fbc425c3b20878cf  ../../../uv.lock
~~~

From the project root at `e1f4e35` I ran the following with the locked environment. The first check uses the author's synthetic seed 20261219. The second uses complete enumeration without a random seed. Neither uses a data split.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 UV_CACHE_DIR=/tmp/uv-laud
uv run --locked --offline python agents/collaborative-memory/relearning/large-N-check.py
uv run --locked --offline python - <<'PY'
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product, combinations
from math import comb, log, pi, e, fsum

for L in range(1,7):
    columns = list(product((-1,1), repeat=L))
    for j in range(1,4):
        count=0
        for prev in product(columns, repeat=j-1):
            z=Counter((sum(x), *(sum(a*b for a,b in zip(x,u)) for u in prev)) for x in columns)
            count += sum(p*p for p in z.values())
        observed=Fraction(count,2**(L*(j+1)))
        predicted=sum(Fraction(comb(L,h),2**L)*Fraction(comb(h,h//2),2**h)**j for h in range(0,L+1,2))
        assert observed==predicted
print('18 collisions OK. L=6 j=3', observed)
cube=list(product((0,1),repeat=3))
steps=[]
for y in cube:
    feats=(*y, *(a*b for a,b in combinations(y,2)))
    v=1 if sum(y)%2 else -1
    steps.append((sum(x*13**i for i,x in enumerate(feats)),2+v,2-v))
prob={0:[1,1]}
for N in range(1,13):
    nxt=defaultdict(lambda:[0,0])
    for key,(p,q) in prob.items():
        for step,a,b in steps:
            cell=nxt[key+step]
            cell[0]+=p*a
            cell[1]+=q*b
    prob=nxt
    if N in {1,2,4,8,12}:
        def H(nums):
            nums=list(nums)
            Z=sum(nums)
            return -fsum((i/Z)*log(i/Z) for i in nums)
        assert sum(p for p,q in prob.values())==sum(q for p,q in prob.values())==16**N
        conditional=H(p for p,q in prob.values())
        assert abs(conditional-H(q for p,q in prob.values()))<1e-12
        info=H(p+q for p,q in prob.values())-conditional
        gap=3*log(2*pi*e*N)-9*log(2)+1.5*log(.75)-conditional
        print(N,len(prob), 'H', conditional, 'I',info,'G-H',gap)
print('Logdet gap term', -1.5*log(.75))
PY
~~~

The supplied script reproduced the stated anchor eigenvalues, a maximum overlap discrepancy of $5.4\cdot10^{-17}$, the maximum displayed cubic ratio 3.0880 and all five entropy gaps. In my separate enumeration all 18 collision probabilities agreed as fractions, including $15141/262144$ for $L=6,j=3$. The second loop computes the full count law for $P_\pm(x)=2^{-3}(1\pm x_1x_2x_3/2)$ with equal prior. Both laws have the same means and pairs, $\det C_\pm=(3/4)^3$, and $|\det L|=2^{-9}$. Base 13 packs the six integer counts without carries through $N=12$. At $N=12$ the 43,953 reachable count vectors gave $I(V;S_N)=0.339668$ nats and conditional Gaussian-minus-discrete entropy $0.318119$ nats. The log-determinant term in (5) alone is $0.431523$ nats. The checks exercise the algebra and entropy normalization on small instances. They cannot establish uniform bounds in growing dimension.

## A new candidate for the entropy step

This section was developed during this review. It needs an independent check before adoption. It replaces the entropy calculation only. No improvement in the sharp transition between all sample sizes is claimed.

**Claim.** Let $X_1,\dots,X_N$ be iid from $P$ on $\{-1,1\}^d$, with $P\ge qU$ for some fixed $q>0$ and the uniform law $U$. Use the single and pair counts $S_N=\sum_i T(X_i)$, row covariance $\Sigma=\operatorname{Cov}(T)$ and $D=d+\binom d2$ in [the candidate](large-N-candidate.md). For $N\ge C_q D\log(2D)$,

$$
H(S_N)\ \ge\ \frac12\log\det(2\pi e N\Sigma)-O_q(1+D^2/N).
\tag{A}
$$

In particular $N\gtrsim_q d^4$ yields bounded additive error. The proof uses the covariance of a uniform part of the sample difference to provide a Gaussian factor in the Fourier integral. The remaining cosine factors have a nonnegative Fourier representation. This gives a fourth-moment comparison at the Gaussian scale in each individual direction.

### Uniform phases on a fundamental box

Let $C=\operatorname{Cov}(\psi)$ and $Y=C^{-1/2}(\psi-\mathbb E\psi)$. Thus $\|Y\|^2\le 4D/q$ and $Y$ is centered and isotropic. The original binary-count map is $T=b+L\psi$. In Fourier inversion make the change $u=L^\top\theta$, with Jacobian factor $|\det L|^{-1}$ in the integral. Each pair frequency is in $[-\pi/4,\pi/4]$. For fixed pair frequencies each single frequency ranges over a translated interval of length $\pi$. Translating by $\pi$ in a single frequency only changes the sign of the characteristic function of $\psi$. We integrate its modulus and can thus use the box with singles in $[-\pi/2,\pi/2]$.

On that box the independent uniform sign law $U$ obeys

$$
1-|\mathbb E_Ue^{iu^\top\psi}|\ \ge\ c\min(1,\|u\|^2).
\tag{B}
$$

Write the left side as $\delta$ and write $F=u^\top\psi$. For **any** coupling of two uniform sign vectors $X,X'$,

$$
\mathbb E[1-\cos(F(X)-F(X'))]\le 4\delta
$$

by comparing both phases to the same unit complex number. Flipping coordinate $i$ therefore gives $\cos(2u_i)\prod_{j\ne i}\cos(2u_{ij})\ge1-4\delta$. All pair cosines are nonnegative. For $\delta$ small the single cosine must also be positive, so all arguments have absolute value below $\pi/2$. Using $\cos x\le e^{-x^2/2}$ there yields $r_i=u_i^2+\sum_{j\ne i}u_{ij}^2\le C_0\delta$.

Now resample just the coordinates in $I\subseteq[d]$ independently. The difference $F(X)-F(X')$ is a centered polynomial of degree at most two in independent signs. Its variance $V_I$ is twice the sum of the squared coefficients touching $I$, hence is between $\sum_{i\in I} r_i$ and $2\sum_{i\in I}r_i$. Its fourth moment is at most $81V_I^2$. Indeed for any sign polynomial $P$ one has $\|P\|_4^2\le\sum_A3^{|A|}\widehat P_A^2$ by induction. For $P=G+xH$ expand the fourth power and use Cauchy–Schwarz to obtain $\|P\|_4^2\le\|G\|_4^2+3\|H\|_4^2$. Consequently $4\delta\ge V_I/2-81V_I^2/24$.

Take $a=1/100$ and then restrict to $\delta$ sufficiently small that $C_0\delta\le a$ and $4\delta<a/4$. If the sum of all $r_i$ reaches $a$, stop adding coordinates at the first such crossing. Then $a\le V_I\le4a$ and $4\delta\ge V_I/4$, a contradiction. Otherwise take $I=[d]$ to get $V_I=2\|u\|^2$ and (B). The remaining range of $\delta$ satisfies (B) after decreasing $c$.

### A Fourier bound stable under typical tilts

For $v\in\mathbb R^D$ put $M(v)=\mathbb E e^{v^\top Y}$ and let $P_v$ give weight $e^{v^\top Y}/M(v)$ relative to $P$. For now assume

$$
\|v\|\le c_q,\qquad M(v)\le 2,
\tag{C}
$$

with $c_q$ small. Let $\phi_v$ be the characteristic function of $\psi$ under this law, $C_v=\operatorname{Cov}_v(\psi)$ and $\Sigma_v=LC_vL^\top$. Let $\Delta=\psi(X)-\psi(X')$ for two independent draws. Its law under $P_v$ contains the following positive submeasure $\omega$,

$$
\omega(B)=\left(\frac{q}{2e}\right)^2\Pr_{U\otimes U}
  (\Delta\in B,\ X,X'\in A_v),\qquad A_v=\{|v^\top Y|\le1\}.
$$

Indeed $P_v\ge qU/(2e)$ on $A_v$ by (C), and $P\ge qU$ gives $U(A_v^c)\le\|v\|^2/q$. Under $U\otimes U$, $\mathbb E(u^\top\Delta)^2=2\|u\|^2$ and $\mathbb E(u^\top\Delta)^4\le324\|u\|^4$. Cauchy–Schwarz therefore bounds the amount removed from the full uniform expectation of $1-\cos(u^\top\Delta)$ by $O(\sqrt{U(A_v^c)}\min(1,\|u\|^2))$. The same bound for $(u^\top\Delta)^2$ holds with $\|u\|^2$ replacing the minimum. By (B), $1-|\phi_U|^2\ge1-|\phi_U|\ge c\min(1,\|u\|^2)$. Thus, for small enough $c_q$,

$$
A=\frac12\int ww^\top d\omega(w)\succeq c'_q I,\qquad
|\phi_v(u)|^N\le e^{-c'_q N\min(1,\|u\|^2)}
\tag{D}
$$

on the box, using $1-|\phi_v|^2=\mathbb E_{P_v\otimes P_v}(1-\cos(u^\top\Delta))$. Constants may decrease from line to line.

Consider first $\|u\|\le R=C'_q\sqrt{D/N}$, where $C'_q$ is large and the sample-size constant makes $R\le1$. Write $\nu$ for the remaining submeasure after removing $\omega$. In particular, $C_v=A+\tfrac12\int ww^\top d\nu(w)$. Using $1-\cos x\ge x^2/2-x^4/24$ on $\omega$ alone gives

$$
|\phi_v(u)|^N\le
e^{O_q(D^2/N)} e^{-Nu^\top A u/2}g(u),\qquad
g(u)=\exp\left(-\frac N2\int(1-\cos(w^\top u))\,d\nu(w)\right).
\tag{E}
$$

The quartic exponent is bounded by $O(NR^4)$ from the uniform fourth moment. Extend the integral on the right to all of $\mathbb R^D$. Denote the integral of $e^{-Nu^\top A u/2}g(u)$ by $J$ and its normalized probability law by $\mu$.

The function $g$ is a characteristic function. Take a Poisson number of jumps of mean $N\nu(\mathbb R^D)/2$, each jump drawn from normalized $\nu$ and multiplied by an independent fair sign. The zero-mass case has $g=1$. For the sum $Z$ of these jumps one has $g(u)=\mathbb E\cos(Z^\top u)$. Hence for every $a$,

$$
\int e^{-Nu^\top A u/2}g(u+a)\,du
=\frac{(2\pi/N)^{D/2}}{\sqrt{\det A}}\,
\mathbb E\!\left[e^{-Z^\top A^{-1}Z/(2N)}\cos(Z^\top a)\right]\le J .
$$

Completing the square gives $\mathbb E_\mu e^{h^\top u}\le e^{h^\top A^{-1}h/(2N)}$. The two-sided Chernoff bound and integration of the tail now give $\mathbb E_\mu(w^\top u)^4\le C_q\|w\|^4/N^2$. Compare $J$ to the Gaussian integral using Jensen's inequality in the following direction.

$$
\begin{aligned}
\frac{(2\pi/N)^{D/2}}{\sqrt{\det C_v}\,J}
&=\mathbb E_\mu\exp\left(-\frac N2\int
 \left[\frac{(w^\top u)^2}{2}-1+\cos(w^\top u)\right]d\nu(w)\right)\\
&\ge\exp\left(-\frac N{48}\int\mathbb E_\mu(w^\top u)^4\,d\nu(w)\right)
\ge \exp(-C_qD^2/N).
\end{aligned}
$$

Here $\|w\|\le2\sqrt D$ and $\nu$ has mass at most one. This proves the required upper bound on $J$.

On $R\le\|u\|\le1$, (D) bounds the integral by $e^{-c'_q N R^2/2}(2\pi/(c'_q N))^{D/2}$, at most $(2\pi/N)^{D/2}$ by the choice of $C'_q$. Beyond radius one the contribution is at most $\pi^D e^{-c'_q N}\le(2\pi/N)^{D/2}$ for $N\ge C_q D\log(2D)$. Since $\operatorname{tr} C_v\le D$, $\det C_v\le1$. Restoring the Jacobian and the Fourier factor $(2\pi)^{-D}$ yields the pointwise bound, uniform for (C),

$$
-\log p_{v,N}(s)\ \ge\ \frac12\log\det(2\pi N\Sigma_v)-O_q(1+D^2/N).
\tag{F}
$$

### Recovering the entropy with a random tilt

Under the original law take $v=N^{-1}\sum_{i=1}^N Y_i$, determined by $S_N$. The exact likelihood ratio at the observed sum is

$$
-\log p_{0,N}(S_N)=-\log p_{v,N}(S_N)+N\|v\|^2-N\log M(v).
$$

The following estimates control exceptional tilts and the average loss. For any fixed $b$ with $\|b\|\le4\sqrt{D/q}$,

$$
\mathbb E e^{v^\top b}
=\big(\mathbb E e^{Y^\top b/N}\big)^N
=1+\frac{\|b\|^2}{2N}+O_q(D^2/N^2).
$$

Indeed $|Y^\top b|\le O_q(D)$ and $\mathbb E(Y^\top b)^2=\|b\|^2$. Taylor's remainder in a single factor is $O_q(D\|b\|^2/N^3)$ and squaring its quadratic contribution in the power costs $O_q(D^2/N^2)$. Integrate first with $b$ an independent $Y$ and then with $b$ the sum of two independent copies. This gives

$$
\mathbb E M(v)=1+\frac D{2N}+O_q(D^2/N^2),\qquad
\mathbb E M(v)^2=1+\frac DN+O_q(D^2/N^2).
$$

Thus $\mathbb E(M(v)-1)^2=O_q(D^2/N^2)$. Also $\mathbb E\|v\|^4=O_q(D^2/N^2)$ by the iid fourth moment displayed earlier. The bad event $B$ where (C) fails has probability $O_q(D^2/N^2)$. Cauchy–Schwarz gives $N\mathbb E[\|v\|^2\mathbf1_B]=O_q(D^2/N)$. Since $M(v)\ge1$, $0\le\mathbb E\log M(v)\le D/(2N)+O_q(D^2/N^2)$.

We also need the **tilted** determinant in (F). Take $W=(1,Y^\top)^\top$, so $\mathbb E WW^\top=I_{D+1}$. The Schur complement of the leading entry gives

$$
\frac{\det\Sigma_v}{\det\Sigma}
=\det\operatorname{Cov}_v(Y)
=\frac{\det\mathbb E[e^{v^\top Y}WW^\top]}{M(v)^{D+1}}.
$$

For fixed $v$ take an orthonormal eigenbasis $a_i$ of the numerator matrix. For each $i$, $(a_i^\top W)^2$ has original mean one and can weight Jensen's inequality for the logarithm of that eigenvalue. Summing gives

$$
\log\frac{\det\Sigma_v}{\det\Sigma}
\ge v^\top b_*-(D+1)\log M(v),\qquad
b_*=\mathbb E[(1+\|Y\|^2)Y].
$$

Isotropy and Cauchy–Schwarz in every unit direction give $\|b_*\|\le(\mathbb E(1+\|Y\|^2)^2)^{1/2}=O_q(D)$. The linear term averages to zero before restriction. Omitting $B$ costs at most $\|b_*\|\sqrt{\Pr(B)\mathbb E\|v\|^2}=O_q(D^2/N)$. Apply (F) at the empirical tilt off $B$ and at zero on $B$. Taking expectations therefore recovers $N\mathbb E\|v\|^2-N\mathbb E\log M(v)\ge D/2-O_q(D^2/N)$ up to the stated errors. This proves (A).

### Numerical check of the Gaussian comparison

As a check of the signs and factors of two in (E), take $d=2$, $v=0$ and masses $(1,2,2,3)/8$ in lexicographic order. At zero tilt one can use the entire $q^2 U\otimes U$ contribution with $q=1/2$, giving $A=I/4$. Terms with zero difference can be omitted. In the same locked environment as above I compared quadrature orders 48 and 64.

~~~sh
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 UV_CACHE_DIR=/tmp/uv-laud
uv run --locked --offline python - <<'PY'
import numpy as np
from itertools import product, combinations
from numpy.polynomial.hermite import hermgauss

X = np.array(list(product((-1, 1), repeat=2)))
F = np.column_stack([X, X.prod(axis=1)])
p = np.array([1, 2, 2, 3]) / 8
A, N = 0.25, 40
pairs = list(combinations(range(4), 2))
nu = [2 * (p[i] * p[j] - A / 16) for i, j in pairs]
w = np.array([F[i] - F[j] for i, j in pairs])
C = A * np.eye(3) + w.T @ np.diag(nu) @ w / 2
for order in (48, 64):
    r, weights = hermgauss(order)
    u = np.array(np.meshgrid(r, r, r)).reshape(3, -1).T * np.sqrt(2 / (N * A))
    weights = np.prod(np.meshgrid(weights, weights, weights), axis=0).ravel() / np.pi**1.5
    def g(t):
        return np.exp(-N / 2 * ((1 - np.cos(t)) @ nu))
    t = u @ w.T
    J = weights @ g(t)
    shifted = weights @ g(t + np.array([0.31, -0.23, 0.7]) @ w.T)
    log_ratio = np.log(J * np.sqrt(np.linalg.det(C) / A**3))
    bound = N / (2 * J) * (weights @ (g(t) * ((t**2 / 2 - 1 + np.cos(t)) @ nu)))
    print(order, shifted / J, log_ratio, bound)
PY
~~~

Both orders gave 0.10513043 for the shifted integral divided by the original one. The log of $J$ divided by the Gaussian integral was 0.05966719, below the Jensen upper bound 0.06637192. This example tests the integral comparison in isolation.

### Consequences if (A) is adopted

Replacing (1) by (A) in the original proof gives, at each fixed $h$,

$$
I(V;S_N)\le O_q\!\left(\min(d^2,n^2)+1+\frac{d^4}{N}\right),
\qquad N\ge C_qd^2\log(2d).
$$

For example, with $L=\min(m,rt)$, the large-sample result follows for $N\ge C\max\{r,L^2\log^2(2L)\}$. Indeed $d\le L$ and $d^4/N\lesssim d^2/\log^2(2d)$, which is $O(n^2)$ for $d\ge n$ since $d\le nt/K_0$ and $\log n\ge(t-1)\log 2$. For $d<n$ the error is $O(d^2)$. All other constants can be selected as in (9).

A different sufficient condition follows from the logarithm in the target rate. For **any fixed** $0<\delta\le1/2$, cap $d$ at $\lfloor nt^\delta\rfloor$ in place of $\lfloor nt/K_0\rfloor$. The new cap eventually obeys the old one and diverges relative to $n$. The reduction with constant threshold $T$ therefore still works, and $\log(1+\min(t^\delta,x))\ge\delta\log(1+\min(t,x))$ for $x\ge0$. Now $d^2\log(2d)=O_c(r^2 t^{1+2\delta})$ and $d^4/n^2=O(r^2 t^{4\delta})=O(r^2 t^{1+2\delta})$. Thus $N\ge C_c r^2 t^{1+2\delta}$ suffices uniformly in $m$, with a lower-bound constant allowed to depend on $\delta$. Letting $\delta$ shrink with $t$ would lose that fixed constant.
