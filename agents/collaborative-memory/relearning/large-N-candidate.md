# Candidate extension — a single very large table can cost as much as population pairs

19 December 2026. New derivation by the AI reviewer of [the initial manuscript](audit-core.md). **This result needs independent review.** It was developed after the review began and falls outside that review's verdict. It uses the population theorem's sparse-row prior, posterior matching lemma and three decision reductions in [lower.tex](lower.tex). The new work is the control of information in a large empirical table.

## Claim and scope

Use the assumptions of [Theorem 1](feedback.tex), decreasing the absolute tolerance ceiling and increasing $C_c,t_c$ if necessary. Write $r=2^t/\varepsilon^2$. The encoder receives $N$ independent profiles and the decoder receives **one** exact empirical table of all means and pairs from those profiles. Both may know the population means and pairs as well. For a sufficiently large absolute constant $C$, suppose

$$
N\ge C\max\{r,\min\{m,rt\}^{10}\}.
$$

For each of the three tasks and for all three jointly, the minimax number of supplementary bits is

$$
\Theta_c\left(r^2\log(1+\min\{t,m/r\})\right).
$$

The same lower bound holds for an encoder with access to the whole law under the weaker condition $N\ge C\min\{m,rt\}^{10}$. The upper bound follows from [the empirical training argument](extensions.tex), using $N\ge Cr$ even when $m$ grows only linearly in $t$. The exponent ten is only a sufficient condition from an elementary entropy estimate. I make no claim about the sharp transition, about access to a sequence of tables, or about computation.

At $m\ge tr$ this would recover the full population cost $\Theta_c(r^2\log t)$. At $N=\lceil Ar\rceil$ with $A$ fixed sufficiently large the elementary basis code needs at most $O_A(r^2)$ bits, and the counting result discussed in [the review](audit-core.md) would lower that to $O_A(r^2/\log r)$. The two experiments release a single aggregate at their respective sample sizes. A decoder that also sees earlier snapshots can keep the earlier code.

## Why the large dimension matters

Conditional on the hidden matrix $V$, empirical counts fluctuate about a common mean. Bounding information by a constant per cell costs $O(d^2)$ for $d$ underlying coordinates. At $d$ of order $nt$ this can exceed the lower bound that the table must leave intact, of order $n^2\log t$. Here $n=\Theta(r)$ is the hidden row count, distinct from the training size $N$.

The proof has two steps. First, for a law with a constant fraction of uniform profiles, the joint count entropy agrees with the Gaussian expression to **bounded additive error** at the displayed large sample sizes. Second, a modified hard family keeps the variation of the log determinant bounded by $O(n^2)$, while retaining the signal needed to force row agreement. A public mixture component supplies variance along the known directions of the reference rows. Two correcting components cancel a linear covariance term from pairs of products that share one coordinate.

Throughout the derivation logarithms are natural. Switching to bits only changes absolute constants.

## 1. A finite entropy bound for counts

For $x\in\{-1,1\}^d$ write $y_i=(1+x_i)/2$, $D=d+\binom d2$, and

$$
T(x)=(y_i,y_i y_j:\ i<j),\qquad
\psi(x)=(x_i,x_i x_j:\ i<j).
$$

Each vector contains all $d$ singles followed by all unordered pairs. The transformation $T=b+L\psi$ is invertible, with diagonal $1/2$ on singles and $1/4$ on pairs. The inverse linear map has at most three nonzero entries per row, all of magnitude at most four. The count vector $S_N=\sum_{\ell=1}^N T(X_\ell)$ and the empirical table determine one another for known $N$.

**Lemma.** Suppose $X$ is a mixture with weight at least $q>0$ on the independent uniform law. Put $\mu=\mathbb ET(X)$ and $\Sigma=\operatorname{Cov}(T(X))$. For $N\ge C_q d^{10}$ and independent rows,

$$
H(S_N)\ge \frac12\log\det(2\pi e N\Sigma)-O_q(1).
\tag{1}
$$

To prove this, first observe that $\operatorname{Cov}(\psi)\succeq q I$ by orthogonality under the uniform law and total covariance. Consequently the standardized row $Y=\Sigma^{-1/2}(T-\mu)$ has mean zero, covariance $I$, and $\|Y\|\le M=2\sqrt{D/q}$ because the change of coordinates is invertible. Also $\operatorname{tr}\Sigma^{-1}\le q^{-1}\|L^{-1}\|_{\mathrm F}^2=O_q(D)$.

### Off-center frequencies

For uniform binary coordinates let

$$
F_\theta(y)=\sum_i\theta_i y_i+\sum_{i<j}\theta_{ij}y_iy_j,\qquad
\delta=1-|\mathbb E e^{iF_\theta(y)}|,\qquad
\theta\in[-\pi,\pi]^D .
$$

There is a unit complex number $u$ with $\mathbb E|e^{iF_\theta}-u|^2=2\delta$. Holding all but coordinates $i,j$ fixed, the alternating product of the four phases, conjugating two of them, is $e^{i\theta_{ij}}$. Replacing the four phases by $u$ gives one. Taking expectations and applying the triangle inequality therefore gives $|1-e^{i\theta_{ij}}|\le4\sqrt{2\delta}$. Hence $|\theta_{ij}|\le C\sqrt\delta$. The first difference in coordinate $i$ likewise yields

$$
\mathbb E\left|1-\exp\left(i\theta_i+i\sum_{j\ne i}\theta_{ij}y_j\right)\right|
\le 2\sqrt{2\delta}.
$$

Removing the pair terms by the triangle inequality gives $|\theta_i|\le Cd\sqrt\delta$. Here $\theta_{ji}$ denotes $\theta_{ij}$. In particular

$$
\delta\ge c\,\|\theta\|^2/d^3.
\tag{2}
$$

This rough estimate also rules out nontrivial lattice periods.

### Uniform local upper bound under an exponential tilt

For $v\in\mathbb R^D$, let $\Lambda(v)=\log\mathbb E e^{v^\top Y}$. Give the row the tilted law with density ratio $e^{v^\top Y-\Lambda(v)}$. If $a=M\|v\|\le C_q'/d^2$ for a fixed constant $C_q'$, the ratio is between $e^{-2a}$ and $e^{2a}$. The tilted covariance in the original coordinates lies between $e^{-2a}\Sigma$ and $e^{2a}\Sigma$, by minimizing the mean squared deviation over constants in each direction. The corresponding statement in standardized coordinates, applied along the whole segment from zero to $v$, gives

$$
\Lambda(v)\le\tfrac12 e^{2a}\|v\|^2.
\tag{3}
$$

Write $\phi_v$ for the tilted characteristic function of $T$ and $p_{v,N}$ for the mass function of the sum of $N$ tilted copies. On $\|\theta\|\le1/(d\sqrt D)$ use two independent copies $T,T'$ under this law. The phase difference is at most $1/d$ in absolute value. Thus

$$
1-|\phi_v(\theta)|^2
=\mathbb E_v[1-\cos(\theta^\top(T-T'))]
\ge \beta\,\theta^\top\Sigma\theta,\qquad
\beta=(1-1/(12d^2))e^{-2a}.
$$

Fourier inversion and integration of $\exp(-N\beta\,\theta^\top\Sigma\theta/2)$ on all of $\mathbb R^D$, including the factor $(2\pi)^{-D}$, bound the local integral by

$$
(2\pi N)^{-D/2}(\det\Sigma)^{-1/2}\,\beta^{-D/2}.
$$

The last factor is $e^{O_q(1)}$. On the complementary frequencies the tilted row still contains a uniform component of weight at least $qe^{-2a}$. By (2), $|\phi_v(\theta)|^N\le\exp(-c_q N/d^7)$. For $N\ge C_q d^{10}$ this is at most $(2\pi N)^{-D/2}$ after increasing the constant, since $N/\log(2\pi N)$ is increasing there. The determinant of $\Sigma$ is at most one by the diagonal bound. Combining both regions gives, uniformly in $s$,

$$
\log p_{v,N}(s)\le-\tfrac12\log\det(2\pi N\Sigma)+O_q(1).
\tag{4}
$$

### Recovering the factor $e$ in entropy

Write $z_s=N^{-1/2}\Sigma^{-1/2}(s-N\mu)$. When $\|z_s\|\le d^2$, take $v=z_s/\sqrt N$. This has $a\le C_q'/d^2$. By the likelihood ratio and (3)–(4),

$$
\begin{aligned}
\log p_{0,N}(s)
&=\log p_{v,N}(s)-\sqrt N\,v^\top z_s+N\Lambda(v)\\
&\le-\tfrac12\log\det(2\pi N\Sigma)
-\tfrac12\|z_s\|^2+O_q(\|z_s\|^2/d^2)+O_q(1).
\end{aligned}
$$

Outside this ball use (4) at zero tilt. Under the original law $Z=z_{S_N}$ has $\mathbb E\|Z\|^2=D$ and $\mathbb E\|Z\|^4\le M^4/N+3D^2$ by expanding in independent centered rows. Therefore the omitted second moment outside radius $d^2$ is $O_q(1)$. Taking the negative expectation proves (1).

### Conditional information consequence

For any finite prior on laws indexed by $V$ with common $\mu$ and common lower bound $q$ on the uniform component, write $\Sigma_V$ for the conditional covariance and $\overline\Sigma=\mathbb E\Sigma_V$. Add independent uniform jitter on $[-1/2,1/2]^D$ to the integer counts. Its differential entropy equals the discrete entropy of the counts. Since all the conditional means agree, the jittered covariance is $N\overline\Sigma+I/12$. Gaussian maximal entropy and the inverse trace bound give

$$
H(S_N)\le \tfrac12\log\det(2\pi e N\overline\Sigma)+O_q(D/N).
$$

Combining with (1), and writing $C_V=\operatorname{Cov}_V(\psi)$ so that the common linear transformation cancels, gives

$$
I(V;S_N)
\le \tfrac12\left[\log\det\mathbb E C_V-\mathbb E\log\det C_V\right]+O_q(1).
\tag{5}
$$

The right-hand side is $O_q(d^2)$ from $C_V\succeq qI$ and $\operatorname{tr}C_V\le D$. A stronger bound for a suitable family follows below.

## 2. Modifying the hard family

Use the good matrices of [the sparse-flip argument](lower.tex). Denote the public and private row Grams by

$$
B=A^\top A/n,\qquad M_V=V^\top V/n,\qquad W=I+B .
$$

The operator bound on $V-a_* A$ gives $M_V\preceq 2a_*^2B+2C_3^2 I\preceq C'W$. Both Grams have unit diagonal and off-diagonal entries bounded by $C_4\sqrt{\log n/n}$. We use the cap $d\le nt/K_0$ and $2^{t-1}\le n\le2^{(1+2c)t}$. Constants below are fixed independently of $t,d,n$.

### A public component with variance in the reference directions

Draw two independent signed uniform rows $a,b$ of $A$. Conditional on these, draw coordinates independently with means $v_i=(a_i+b_i)/4$. Call the resulting public law $R_A$. It is symmetric under global sign reversal, has zero means and off-diagonal second moments $B_{ij}/8$.

To check its query signal, take any $k$ distinct coordinates. The squared product moment, averaged over the initial random draw of $A$, uses two independent draws of the pair of signed row labels. Unless the two pairs share a row index, the expectation over $A$ vanishes by independence of the columns and centering. The overlap probability is at most $4/n$ and the absolute product of the $2k$ means is at most $4^{-k}$. With $z$ and $\sigma$ as in [the population converse](lower.tex), Parseval gives

$$
\mathbb E_A\|z_{R_A}\|_2^2
\le\frac4n\sum_{j=0}^t\binom tj4^{-(j+1)}
=\frac{(5/4)^t}{n}=o(\sigma^2).
$$

Add $\|z_{R_A}\|_2=o(\sigma)$ to the high-probability events **before** fixing $A$, using the fourth root of the ratio to $\sigma^2$ as the relative threshold. The first-moment exclusion and choice of $A$ in the population proof still work.

Let $S$ have orthonormal columns $(e_i\otimes e_j+e_j\otimes e_i)/\sqrt2$ indexed by $i<j$, and let

$$
K=S^\top(W\otimes W)S,\qquad \mathcal K=\operatorname{diag}(I_d,K).
$$

The anchor law satisfies $\operatorname{Cov}_{R_A}(\psi)\succeq\mathcal K/128$. For singles the conditional variances are at least $3/4$, and the single-pair cross block vanishes by symmetry. To check pairs, for coefficients $u_{ij}$ let $H$ be symmetric and hollow with $H_{ij}=u_{ij}/2$. The statistic is $X^\top H X$. Write $X=v+\xi$ with conditionally centered independent entries of $\xi$. The linear and quadratic terms in $\xi$ are conditionally orthogonal because $H$ is hollow. Hence the mean conditional variance is at least

$$
3\mathbb E\|Hv\|^2+\tfrac98\|H\|_{\mathrm F}^2
=\tfrac38\operatorname{tr}(H^2 B)+\tfrac98\|H\|_{\mathrm F}^2.
$$

The conditional mean $v^\top H v$ has variance at least $\operatorname{tr}(HBHB)/64$ because the term $a^\top H b/8$ is orthogonal to both self-products. Finally $u^\top K u=2\operatorname{tr}(HWHW)$. These inequalities give the claim.

### Two small Gaussian corrections

Fix a sufficiently small positive absolute number $s$. Choose scalars

$$
\gamma_1=2s,\quad b_1=s,\qquad
\gamma_2=s,\quad b_2=-s(1-2s)/(1-s),\qquad c_i=\gamma_i+b_i .
$$

Then $b_1+b_2=s^2/(1-s)>0$ and $\sum_{i=1}^2(1-\gamma_i)b_i=0$. Put

$$
F_i=c_i B-b_i M_V,\qquad
R_i=I+\sin\!\left(\tfrac\pi2\operatorname{off}(F_i)\right)
$$

with entrywise sine. The diagonal of $F_i$ is the constant $\gamma_i$. We have $F_1=3sB-sM_V\succeq-2s C_3^2 I$ and $F_2\succeq0$. Subtracting the diagonal and choosing small $s$ makes $I+(\pi/2)\operatorname{off}(F_i)\succeq(3/4)I$. The operator norm of the sine remainder is $O(d(\log n/n)^{3/2})=o(1)$, so $R_i\succeq I/2$.

Write $W_i$ for the signs of a centered Gaussian of covariance $R_i$. These have off-diagonal correlations $(F_i)_{jk}$ by the sign formula. On every $t+1$ coordinates their joint law has total variation $O(t\sqrt{\log n/n})=o(\sigma)$ from independent fair signs, exactly as in the population converse.

Let $Q_V$ be the signed row law and $U$ the independent uniform law. Define

$$
\alpha=(b_1+b_2)/8,\quad
P'_V=\alpha Q_V+\tfrac18(W_1+W_2+R_A)+(5/8-\alpha)U,\qquad
P'_{V,h}=\tfrac12P'_V+\tfrac14\delta_{(+1)^d}+\tfrac14 U_h.
\tag{6}
$$

Here $U_h$ are the three original reference laws. The $M_V$ coefficient in the off-diagonal moments of $P'_V$ is $\alpha-(b_1+b_2)/8=0$. All laws in (6) after the final mixture have the same public singles and pairs, initial means $1/4$, and a constant uniform component. Moreover

$$
\|z_{P'_V}-\alpha z_V\|_1=o(\sigma).
$$

Thus the same reference event, density floor, orientation estimates and two-message comparison from [lower.tex](lower.tex) apply with $\lambda=\alpha/2$. The positive constant $\alpha$ can be made as small as the clipping argument needs by the choice of $s$. The absolute covariance-correction norm bound and the reference-event mass fraction are available before choosing $s$. The constants in the matching lemma and the final hidden row count may then be chosen in the original order.

## 3. An $O(n^2)$ information bound

Fix $h$ and let $C_V$ be the covariance of $\psi(X)$ under the final law $P'_{V,h}$. The anchor calculation and total variance give $C_V\succeq\mathcal K/2048$. The centering term in this covariance is independent of $V$. The singles block is also fixed, and the single-pair block is fixed because all varying components are symmetric. We will show that the pair block, after multiplication on both sides by $K^{-1/2}$, differs from a fixed matrix by nuclear norm $O(n^2)$. The fixed matrix need not be positive.

### The private signed rows

Let $T_0=W^{-1/2}$ and $J=K^{-1/2}S^\top(W^{1/2}\otimes W^{1/2})$. Then $JJ^\top=I$. A private row $v$ has pair vector $S^\top(v\otimes v)/\sqrt2$. After scaling by $K^{-1/2}$ it becomes $J(T_0v\otimes T_0v)/\sqrt2$. Since $vv^\top/n\preceq M_V\preceq C'W$, its squared norm is $O(n^2)$. Its outer product has the same nuclear norm bound. Averaging over rows proves the required bound for $Q_V$.

### The correcting components

For one correction write $F_i=F$, $\gamma_i=\gamma$, let $f$ collect the off-diagonal entries $F_{jk}$ with $j<k$, and let $f_j$ agree with $f$ on pairs containing $j$ and vanish elsewhere. Define

$$
\mathcal A(F)=S^\top(F\otimes F)S+ff^\top,\qquad
\mathcal B(F)=S^\top(F\otimes I+I\otimes F)S .
$$

The raw second moment of the pair vector under $W_i$ is

$$
\mathcal A(F)+(1-\gamma)\mathcal B(F)+(1-\gamma)^2 I
-2\sum_j f_j f_j^\top +2\operatorname{diag}(f^2)+E_i .
\tag{7}
$$

Here $f^2$ is entrywise. The remainder is zero on overlapping pairs. For two pairs sharing just $j$, say $\{j,k\},\{j,l\}$, the first term is $\gamma F_{kl}+2F_{jk}F_{jl}$, and the rest reduce the sum to $F_{kl}$. On identical pairs the displayed sum is one.

For four distinct coordinates the first term is the sum of three products $F_{jk}F_{lu}+F_{jl}F_{ku}+F_{ju}F_{kl}$. The remainder on these entries is $O((\log n/n)^{3/2})$. To see this directly, Taylor expand the four-sign expectation in the six Gaussian correlations $\rho$ about identity. In a fixed neighborhood of identity the first three derivatives of the density are bounded by an integrable polynomial times a decaying Gaussian. The constant and first-order terms vanish by parity. At second order only disjoint pairs contribute. For a matching of two disjoint pairs the coefficient is $(2/\pi)^2$, by restricting to those two independent bivariate blocks and differentiating the product of their sign correlations. Substituting $\rho_{jk}=\sin(\pi F_{jk}/2)$ gives the claimed expansion.

The linear term of (7) must be handled before any norm bound. Averaging the two corrections with their equal weights leaves a fixed linear term in $B$ because $\sum_i(1-\gamma_i)b_i=0$. The identity terms are fixed as well. For the other terms use the following estimates, with $\|\cdot\|_*$ denoting nuclear norm.

* $T_0 F T_0$ has rank at most $2n$ and bounded operator norm since $B,M_V\preceq C'W$. Multiplying $\mathcal A(F)$ on both sides by $K^{-1/2}$ gives the compression by $J$ of the Kronecker square of $T_0 F T_0$ plus half the outer product of its vectorization. Its nuclear norm is at most $\|T_0 F T_0\|_*^2+\|T_0 F T_0\|_{\mathrm F}^2/2=O(n^2)$.
* The two explicit overlap corrections have combined nuclear norm at most $6\|f\|^2=O(d^2\log n/n)$. Scaling cannot increase it since $K\succeq I$.
* The remainder has nuclear norm at most $\sqrt{\binom d2}\|E_i\|_{\mathrm F}=O(d^3(\log n/n)^{3/2})=o(n^2)$. This uses $d\le nt/K_0$ and $t=O(\log n)$.

Together with the private row calculation, this proves the required bound.

### Consequence for information

Every matrix $\mathcal K^{-1/2}C_V\mathcal K^{-1/2}$ and its mean are bounded below by $I/2048$. They differ from one common matrix by nuclear norm at most $C n^2$, hence from each other by at most $2Cn^2$. On this positive cone, the absolute difference of log determinants is at most 2048 times the nuclear norm of the difference, by integrating the trace derivative along the line segment. Congruence by the fixed matrix $\mathcal K^{-1/2}$ cancels out of (5). We obtain

$$
I(V;S_N)=O(\min\{d^2,n^2\})
\tag{8}
$$

for any prior on the good private matrices with this $A$ and for $N\ge C d^{10}$.

## 4. Completing the reduction

The posterior matching lemma applies to the entire transcript. It gives information at least $c_0 ndp\log(1/p)$ for $p=\min(1/2,n/d)$, hence at least $c_1 n^2\log(1+d/n)$ with fixed $c_1>0$. The transcript consists of a table and a supplementary message, or two such pairs for the coin comparison. In the latter case use conditionally independent sample sets, so the two tables together cost at most the sum of their informations. Shared coins are independent of these tables. If the message length is $b$ bits, (8) implies

$$
2(\log 2)b+C_2\min\{d^2,n^2\}\ \ge\ c_1 n^2\log(1+d/n).
\tag{9}
$$

In particular it is legitimate for the message to depend arbitrarily on the same sample as the table.

Take $n=\lfloor c_7 2^{t-1}/\varepsilon^2\rfloor$ as in the population proof, with constants chosen for (6), allowing a factor of two in risk for coordinate repetitions. Let $D_0=\min\{m,\lfloor nt/K_0\rfloor\}$. For a chosen cap $D_*\le m$ set $\ell=\lceil m/D_*\rceil$, $d=\lfloor m/\ell\rfloor$ and repeat columns with the same convention as in [lower.tex](lower.tex). When repeats are needed below, $d\gg t^2$. A uniform query has distinct underlying coordinates and avoids the extra positions with probability at least $1/2$. Table counts on copies are determined by the underlying counts. Thus both the risk reduction and (8) are valid.

* If $D_0/n$ exceeds a sufficiently large fixed constant, use $D_*=D_0$. Since $d\ge D_0/2-1$, the information term on the left of (9) from the table is at most half the lower bound on the right. This gives $\Omega_c(n^2\log(1+D_0/n))$ bits.
* Otherwise take $D_*=\min\{m,\lfloor\eta n\rfloor\}$ for sufficiently small fixed $\eta>0$. For large $t$, the cap $nt/K_0$ exceeds the previous fixed constant times $n$, so in this case $D_0=m$. The table term is at most $C_2d^2$, which is absorbed by the lower bound of order $nd$ for small enough $\eta$. Since $m/n$ is bounded in this case, $nd$ is at least a fixed positive multiple of $n^2\log(1+m/n)$.

As $n=\Theta(r)$ this proves the claimed rate. The full-support mixture is in the underlying dimension. Copying columns in a larger ambient dimension creates deterministic equalities. The present proof gives no separate noisy-copy result.

## 5. Checks and limitations

The script [large-N-check.py](large-N-check.py) uses synthetic signs, seed 20261219 and the root locked Python environment on base `a531263`. Run from the repository root.

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 UV_CACHE_DIR=/tmp/uv-rams uv run --locked --offline python agents/collaborative-memory/relearning/large-N-check.py
~~~

I exhaustively summed the public anchor law on all vertices in three small cases. The minimum generalized covariance eigenvalues relative to $\mathcal K$ were 0.114714, 0.091823 and 0.083714 at $(n,d)=(3,6),(4,7),(5,8)$, above $1/128$. For three perturbations per case the script checks the common pair matrix, the cancellation of the linear component, and the exact overlap formulas of (7), with maximum overlap discrepancy below $6\cdot10^{-17}$. The disjoint entries are evaluated numerically by integrating the derivative of the Gaussian sign moment along the path from identity, with quadrature orders 8 and 16. The largest ratio of error to cubed maximum off-diagonal entry was 3.0880. These small examples exercise algebra with deliberately small matrices. Their synthetic flip rate is $1/3$ and they do not implement the asymptotic prior.

As a separate diagnostic, for two binary coordinates and cell masses $(1/8,1/4,1/4,3/8)$, the three counts determine all four histogram cells. The Gaussian entropy minus the multinomial count entropy in nats was approximately 0.146011, 0.027011, 0.005833, 0.001422 and 0.000353 at $N=8,32,128,512,2048$. This checks the normalization and the factor $e$ in (1). It cannot validate the uniform high-dimensional estimate or the statistical lower bound.

A sharper crossover in $N$ remains open. The simpler collision calculation in [the review](audit-core.md) suffices for $m$ of order $r$ already at $N$ of order $r\log r$. It loses a constant times the number of effective cells in its entropy estimate, which can dominate $n^2\log t$ in the widest catalogs. The stronger claim here relies on both the tilted local estimate and the cancellation in (7).
