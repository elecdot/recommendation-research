# A sharp variance budget for a decision shared across markets

2026-12-19 · Candidate extension by the AI reviewer of [precedents](precedents.md), following the research lead's [three-sign argument](sharp.tex) and [exact cancellation](collapse.tex). The [second review](matrix-review.md) checked this argument. The [manuscript](matrix.tex) gives a stronger interior construction and a shorter upper bound. The results below are derivations for this study. The [antecedents](precedents.md) include the GKZ equations, adjoint perturbations of mixing laws, Gaussian covariance differentiation and interval decision rules.

## Claim

Use the [single-size experiment](collapse.tex). The alphabet is finite, the released feature map $\phi$ is integer-valued, and $\mathcal K$ is a compact convex subset of the simplex with nonempty interior in the full mass-one hyperplane. Given a market law $p\sim\Pi$, its $n$ rows are independent with law $p$. Markets are independent with the same mixing law. Define

$$
A p=E_p\phi,\qquad R p=E_p[\phi\phi^\top],\qquad p_* = E_\Pi p.
$$

Write $\mathcal C_h=\{\Pi:\operatorname{supp}\Pi\subseteq\mathcal K,\ E_\Pi\|Ap-Ap_*\|^2\le h^2\}$. This constrains the **population means of the released features** between markets. The coordinates used to define the Euclidean norm matter. The numbers $B,n$ both tend to infinity at arbitrary relative speed, $h=h_n$ is known, and $nh_n^2\to\tau\in(0,\infty)$.

The following sets describe the proposed limit. Here $C$ is a possible contribution from between-market variation at the scale of the sampling covariance.

$$
\begin{aligned}
\mathcal S_t &= \{C=C^\top\succeq0:\operatorname{tr} C\le t\},\\
\mathcal Z_t &= \{(Ap,Rp+C):p\in\mathcal K,\ C\in\mathcal S_t\},\\
F_t(a,D)&=\{p\in\mathcal K:Ap=a,\ D-Rp\in\mathcal S_t\}.
\end{aligned}
$$

At each $n$ take the infimum over rules based on the $B$ tables of the supremum over $\Pi\in\mathcal C_{h_n}$ of expected loss. The worst law can depend on $n$. For any fixed real function $f$ on the alphabet, the resulting minimax expected absolute error for $T=p_* f$ tends to

$$
\rho_\tau(f)=\frac12
\max_{\substack{p,q\in\mathcal K,\ Ap=Aq\\
                  Rp+C_p=Rq+C_q,\ C_p,C_q\in\mathcal S_\tau}}
  (q-p)f . \tag{1}
$$

For a **fixed known cost** $c$, pay or decline before seeing the new market. Choosing the wrong action costs $|T-c|$. With randomization allowed, the minimax expected regret tends to

$$
\max_{\text{same constraints as (1)}}
H\big((c-pf)_+,(qf-c)_+\big),\qquad
H(u,v)=\begin{cases}uv/(u+v)&u+v>0,\\0&u=v=0.\end{cases} \tag{2}
$$

For the worst known cost in the range of $pf$ this is $\rho_\tau(f)/2$. Any midpoint of a maximizing pair in (1) gives this value. For a general fixed cost the midpoint conclusion need not apply. A single rule taking $c$ as an input suffices for the worst-cost upper bound.

More generally, let actions $j=1,\ldots,J$ have continuous losses $\ell_j(p_*)$ and allow randomized rules. The limiting minimax expected loss is

$$
\max_{z\in\mathcal Z_\tau}
\min_{\delta\in\Delta_J}
\max_{p\in F_\tau(z)}\ \sum_j\delta_j\ell_j(p). \tag{3}
$$

In particular, a finite menu of fixed rules of utilities $f_j$ has regret $\ell_j(p_*)=\max_k p_* f_k-p_* f_j$ when the same rule must serve future markets. A target such as $E_\Pi\max_k p f_k$ generally depends on more than $p_*$. Equation (3) makes no assertion about that target or about equivalence of statistical experiments for arbitrary losses on $\Pi$.

All these limits are unchanged if the entire mixture law of one $n$-row table is given. In the **zero** limit $\tau=0$ the upper bounds still apply. Equations (1) and (2) then hold for every $f$ of degree at most two in $\phi$ because their right sides vanish. A counterexample for higher degrees is given at the end.

## The geometry and its dual

If the affine span of the feature values has dimension $d'$ smaller than the number of coordinates, use $\psi(x)=U^\top(\phi(x)-\phi(x_0))$ where the columns of $U$ are an orthonormal basis of the span of the differences. The table mean is reversibly recoded for known $n$ and the variance budget is unchanged. For $Ap=Aq$, the difference of the second moments in original coordinates is $U(R_\psi p-R_\psi q)U^\top$. Compress the two positive semidefinite matrices by $U^\top C U$, which can only reduce their traces, or lift them by $U C U^\top$. Thus the feasible **tuples** of points sharing a $z$ are unchanged, including for (3). Below $\phi,A,R$ can denote these reduced coordinates. Keep the original integer map for the exact operator. An arbitrary invertible rescaling would also require transforming the variance budget.

Equivalently, for two points with $Ap=Aq$ and $M=Rq-Rp$ the smallest common trace budget is

$$
\max\{\operatorname{tr}M_+,\operatorname{tr}M_-\}
  =\tfrac12(\|M\|_*+|\operatorname{tr}M|).
$$

Here $M=M_+-M_-$ is the decomposition into positive and negative spectral parts, both positive semidefinite. Projecting $M=C_p-C_q$ onto its positive and negative eigenspaces proves necessity. Choosing $C_p=M_+, C_q=M_-$ proves sufficiency for a pair.

For a symmetric $H$ put $s(H)=\max(0,\lambda_{\max}(H))-\min(0,\lambda_{\min}(H))$, and $H:D=\operatorname{tr}(H^\top D)$. With $\operatorname{osc}_{\mathcal K}$ denoting maximum minus minimum over the indicated set,

$$
2\rho_t(f)=\inf_{d,H}
\left\{
\operatorname{osc}_{p\in\mathcal K}\big[pf-d^\top A p-H:R p\big]+t\,s(H)
\right\}. \tag{4}
$$

Indeed take the compact convex set of differences of two points $(A p,R p+C,pf)$ with $C\in\mathcal S_t$. Its greatest last coordinate at first two coordinates zero equals $2\rho_t(f)$. Every functional $(-d,-H,1)$ bounds this number from above by its support value. That support value is the displayed oscillation plus the width of $H:C$ on $\mathcal S_t$, namely $t\,s(H)$. For the reverse inequality separate the point $(0,0,2\rho_t(f)+\epsilon)$ strictly from the difference set. The last coefficient must be positive since $(0,0,2\rho_t(f))$ belongs to the set. Normalize it to one and let $\epsilon\downarrow0$. The matrix terms disappear if $d'=0$.

For the [six sign features](sharp.tex), $Rp$ is affine in the six means and $\theta=pf$ for $f=X_1X_2X_3$. At fixed means the difference is $(qf-pf)P$ with $P$ swapping complementary pairs. Its eigenvalues are $\pm(qf-pf)$, each three times. Centered parity mixtures attain every $\theta\in[-1,1]$ at zero means. Thus $\rho_\tau=\min(1,\tau/6)$, and $c=0$ is a maximizing cost. In (4), $H=P/6$ gives zero residual and $s(H)=1/3$.

## Upper bound with only a second moment on the market means

The sample covariance of the latent means, multiplied by $n$, need not concentrate uniformly over $\mathcal C_h$. We use **one matrix estimate for every action**. It may retain less than the full population covariance. Only positive semidefiniteness and the trace bound are needed for the retained part.

Use independent blocks of $l=\lfloor\sqrt B\rfloor\ge2$ markets, $m=\lfloor B/l\rfloor$ blocks, discarding any remainder. Within a block write $y_i=Y_{n,i}/n$, $\mu_i=Ap_i$, $\bar p=l^{-1}\sum_i p_i$, $\bar\mu=A\bar p$ and

$$
C_l=\frac1{l-1}\sum_i(\mu_i-\bar\mu)(\mu_i-\bar\mu)^\top,\qquad
\widehat R=\frac1{l(l-1)}\sum_{i\ne j}
\left[y_i y_j^\top+\frac n2(y_i-y_j)(y_i-y_j)^\top\right].
$$

The ordered sum is symmetric. Given all the $p_i$, its expectation is $R\bar p+(n-1)C_l$. To see this, the first term averages to $l^{-1}\sum_i\mu_i\mu_i^\top-C_l$ and the second to $n C_l+l^{-1}\sum_i(Rp_i-\mu_i\mu_i^\top)$. Moreover, in Frobenius norm,

$$
E\|\widehat R-R\bar p-(n-1)C_l\|_F
\le C\sqrt{(1+nh^2)/l}. \tag{5}
$$

For detail, center each ordered-pair summand given all the $p_i$. The $y_i y_j^\top$ term has bounded conditional second moment. Each centered noise $\epsilon_i=y_i-\mu_i$ has conditional second and fourth moments $O(1/n)$ and $O(1/n^2)$ by independence and boundedness of rows. The scaled noise square in the difference hence has bounded second moment. The scaled cross terms have conditional second moment at most $C n\|\mu_i-\mu_j\|^2$, whose expectation is at most $2Cnh^2$. Disjoint pairs have zero conditional covariance. At most $O(l^3)$ pairs of summands share an index. Cauchy–Schwarz and the normalization give (5).

Let $M=m^{1/4}$ and $\alpha=\min(1,M/\|\widehat R\|_F)$, with $\alpha=1$ at zero. Multiply **the entire matrix** by the same scalar. Equation (5), boundedness of $Rp$ and $E\operatorname{tr}C_l\le h^2$ give $E\|\widehat R\|_F=O(1)$ and $E(1-\alpha)=O(1/M)$ uniformly as $nh^2$ stays bounded. Hence

$$
E[\alpha\widehat R]=Rp_*+C_{\Pi,n}+O(M^{-1}+l^{-1/2}),\qquad
C_{\Pi,n}=E[\alpha(n-1)C_l]\in\mathcal S_{t_n},\quad t_n=(n-1)h_n^2.
$$

The bound on the remainder follows by expanding $\alpha R\bar p=R\bar p-(1-\alpha)R\bar p$ and bounding the noise using (5). Independence of $\alpha$ from the noise is unnecessary. Entrywise clipping would not give the same positive semidefinite guarantee.

Average $\alpha\widehat R$ over blocks to get $\widetilde R$. Its mean norm deviation from its expectation is at most $M/\sqrt m$ by independence. Let $\widetilde a$ be the average of the $y_i$ over retained markets. Thus $\widetilde z=(\widetilde a,\widetilde R)$ differs from $(Ap_*,Rp_*+C_{\Pi,n})$ in expected norm by $O(M^{-1}+l^{-1/2}+M/\sqrt m+(ml)^{-1/2})$ uniformly. With $\epsilon_n=m^{-1/8}$, the error is at most $\epsilon_n$ except with probability $o(1)$ by Markov's inequality.

Given $\widetilde z$, use the compact convex set

$$
\widehat F=\{p\in\mathcal K:\exists C\in\mathcal S_{t_n},\quad
   \|(Ap,Rp+C)-\widetilde z\|\le\epsilon_n\}.
$$

It contains $p_*$ with probability $1-o(1)$. On an empty set use any bounded default. Otherwise take the midpoint of the range $[L,U]$ of $pf$ for estimation. Pay with probability $(U-c)/(U-L)$ if $L<c<U$, and take the weakly dominant action elsewhere, with ties arbitrary at $L=U=c$. Equalizing the two endpoint regrets gives (2) for this interval, with $H(u,v)\le(U-L)/4$ when $u=(c-L)_+,v=(U-c)_+$ and $L\le c\le U$. Outside the interval regret is zero on the coverage event. For general actions choose the minimizer of the worst expected loss on $\widehat F$. These choices are measurable since every finite experiment has finitely many outcomes.

To check the uniform limit, take any sequence of nonempty such sets. Along a subsequence the centers converge to some $z\in\mathcal Z_\tau$, by compactness and $t_n\to\tau$. Every limit of feasible $p$ belongs to $F_\tau(z)$. Thus the limsup of each fixed action mixture's worst loss is at most its worst loss on $F_\tau(z)$. Apply this to the minimizing mixture at the limit, or take subsequences of the endpoints for (1) and (2). The same argument shows that the maximum over $z$ in (3) exists. Losses are bounded, so the exceptional probability costs $o(1)$. This argument also gives the upper bounds at $\tau=0$. With the exact law one could instead calculate $E y_i$ and $E\widehat R$ directly.

## Lower bound for several endpoints with exactly the same table law

Fix $z_*=(a,D)\in\mathcal Z_\tau$ and finitely many $p_0,\dots,p_k\in F_\tau(z_*)$. We construct priors with **one common exact observable law at each sufficiently large $n$** whose barycenters approximate these points arbitrarily well. Separate pairs with different observable laws would not justify (3).

**Interior reduction.** If $d'=0$ the table is constant and arbitrary point priors already work. If $A$ is injective on the simplex the common fiber is a singleton and a point prior suffices. Otherwise write $C_i=D-Rp_i$. Contract every $p_i$ by the same fraction $0<\eta<1$ toward one interior point $p^\circ$ of $\mathcal K$. For the contracted points use $C'_i=(1-\eta)C_i+\delta I$ in the reduced feature coordinates with $0<d'\delta<\eta\tau$. The new means still agree, the new $Rp_i'+C_i'$ still agree, and the new matrices are positive definite with trace strictly below $\tau$. The common values $a,D$ may change. All target losses change uniformly little as $\eta\downarrow0$. Henceforth drop primes and assume the strict interior conditions.

**Coordinates and limiting operator.** Let $\mathcal T=\{v:\sum_x v_x=0\}$ and $\mathcal V=\ker(A|_{\mathcal T})$. Take a linear right inverse $J_0:\mathbb R^{d'}\to\mathcal T$ of $A|_{\mathcal T}$, possible by the dimension reduction. Use local coordinates

$$
p=p_0+u+n^{-1/2}J_0 z,\qquad u\in\mathcal V,\quad z=\sqrt n(Ap-a).
$$

For $v_i=p_i-p_0$, put $M_i=Rv_i=C_0-C_i$. Let $D_{i,n}$ denote the [exact operator](collapse.tex) for $v_i$ in these coordinates. It annihilates every conditional table probability, kills constants and acts on affine functions of $p$ as $\partial_{v_i}$. On each compact coordinate set its coefficients and all fixed-order derivatives converge to those of

$$
\mathcal L_i=\partial^{u}_{v_i}-\tfrac12 M_i:\nabla_z^2. \tag{6}
$$

Here is a direct check of (6). It suffices to treat an integer trade with two row lists of equal length and equal feature sum, then take fixed real linear combinations. Denote $b_x=\phi(x)-a$. The vector field $L_x$ in the product of the operators $I+L_x/(n-j)$ has components

$$
(e_x-p_0-J_0 b_x-u,\ \sqrt n\, b_x-z).
$$

After the outer factor $n$, the single-field terms give $\partial_v^u+O(n^{-1/2})$ since all denominators are $n-O(1)$ and the vertical sums cancel. Terms with $l\ge3$ fields are $O(n^{1-l/2})$ including any fixed number of coordinate derivatives, by the product rule on compacts. With two fields, derivatives hitting field coefficients have size at most $O(\sqrt n)$ before multiplication by $O(n^{-1})$. The only surviving terms are second derivatives in $z$. For one row list their coefficient tends to the sum of symmetrized $b_x b_{x'}^\top$ over unordered pairs of positions. This equals half the outer square of the sum minus half the sum of outer squares. The two lists have the same sum. The difference is $-\sum_x v_x b_x b_x^\top/2=-Rv/2$. Integrality is used in the original coordinates only, to span $\mathcal V$ by the exact trades.

**Common endpoint densities.** Take a centered smooth probability bump $\zeta$ on $\mathcal V$ supported in a ball small enough that its translates along all segments from $0$ to $v_i$ remain inside the interior of $\mathcal K$ after adding $p_0$. This is possible by convexity and compactness of the finitely many segments. Let $q_C$ be the centered Gaussian density with covariance $C$. In the coordinates $(u,z)$ set

$$
\lambda_i(u,z)=\zeta(u-v_i)q_{C_i}(z),\qquad
w_i(u,z)=\int_0^1 \zeta(u-tv_i)\,q_{C_0-tM_i}(z)\,dt .
$$

The covariance on each path stays uniformly positive definite. Differentiating the Gaussian Fourier transform gives $\partial_t q_{C_0-tM_i}=-M_i:\nabla_z^2 q_{C_0-tM_i}/2$. Thus the $t$ derivative of the integrand is exactly $\mathcal L_i^*$ acting on it, and

$$
\mathcal L_i^*w_i=\lambda_i-\lambda_0. \tag{7}
$$

In particular, the same reference endpoint $\lambda_0$ works for every segment. The adjoint is against $du\,dz$, appropriate since the affine coordinate Jacobian is constant.

**Cutting off and retaining exact equality.** Take a smooth radial cutoff $\chi_L(z)$ equal to one up to radius $L$ and zero beyond $2L$, between zero and one, with first two derivatives uniformly bounded for $L\ge1$. Normalize $\chi_L\lambda_i$ separately into probability densities $\lambda_{i,L}$. For fixed $L$ and sufficiently large $n$ all supports push forward into the interior. Define

$$
s_i=D_{i,n}^*(\chi_L w_i),\qquad
e_i=s_i-(\lambda_{i,L}-\lambda_{0,L}),\qquad s_0=e_0=0 .
$$

Each $s_i$ has zero mass and integrates every conditional table probability to zero by integration by parts. Each $e_i$ has zero mass. In the weighted norm $\|h\|_{1,2}=\int(1+\|z\|^2)|h|\,du\,dz$,

$$
\lim_{L\to\infty}\limsup_{n\to\infty}\max_i\|e_i\|_{1,2}=0. \tag{8}
$$

For fixed cutoff this follows from coefficient convergence including derivatives in (6). Removing the cutoff uses (7), Gaussian tails uniform over the finitely many compact covariance paths, and the product rule for $\nabla_z^2$. In particular the normalization constants for the endpoint densities tend to one.

To enforce simultaneous positivity put $r=\sum_{i=1}^k |e_i|$. Use the priors obtained by pushing forward

$$
\pi_i(u,z)=\frac{\lambda_{i,L}+r+e_i}{1+\int r},\qquad i=0,\ldots,k. \tag{9}
$$

Every numerator is nonnegative, and all have the same mass. Their differences from the reference prior are exactly $s_i/(1+\int r)$. Therefore all table laws agree at this finite $n$. Smooth densities are also possible by replacing each $|e_i|$ by $\sqrt{e_i^2+\epsilon^2\beta^2}$ for a smooth compactly supported nonnegative bump $\beta$ positive on a neighborhood of all error supports. Enlarge the compact supports slightly within the interior for this step. The added weighted norm tends to zero with $\epsilon$.

By (8) the barycenters approach the respective endpoints and the second moments of $z$ approach $\operatorname{tr} C_i$. Indeed the endpoint kernel in $u$ is centered at $v_i$, the cut Gaussian is centered at zero, and $u$ stays bounded. For large fixed $L$ and then all sufficiently large $n$,

$$
n E_{\pi_i}\|Ap-E_{\pi_i} Ap\|^2
\le E_{\pi_i}\|z\|^2 < n h_n^2
$$

by strict trace slack. The order of choices is contraction, bump, large cutoff, then large $n$. All endpoint errors can be made arbitrarily small in that order.

**Decision consequence.** With identical observation laws, every rule induces one common distribution over actions. For absolute estimation use the two extremal endpoints of the fiber and the triangle inequality. For a given price take its two extremal endpoints and minimize the larger of the two regrets, obtaining (2) by continuity, including at zero width. Maximizing over prices gives the midpoint value. For (3), take a finite net of the compact fiber. Uniform continuity of the finitely many losses makes the worst loss over the net approximate the full worst loss uniformly in action mixtures. Apply (9) to that net, take arbitrarily small endpoint errors and then refine the net. This proves the lower bounds even with the exact table law.

## Why zero needs separate treatment

For $f$ affine in $(1,\phi,\phi\phi^\top)$, equal $Ap,Rp$ force equal $pf$. The upper bound at $\tau=0$ therefore gives zero risk. In general, take $\phi(x)=x$ on $\{0,1,2,3\}$ and $f(x)=x^3$. The laws $(1/4,0,3/4,0)$ and $(0,3/4,0,1/4)$ both have mean $3/2$ and second moment $3$, but third moments $6$ and $15/2$. Formula (1) evaluated at zero would give at least $3/4$.

With $h_n=0$, all market means equal a common $\mu$ and the exact table law identifies the target. If $y=Y_n/n$, then $\mu=Ey$ and $T=n^2 E[(y-\mu)^3]+3\mu\,n E[(y-\mu)^2]+\mu^3$ by conditional independence. Replacing the first three raw moments of $y$ by empirical averages gives uniform error $O(n^2/\sqrt B)$ by boundedness and expansion. This tends to zero for $B/n^4\to\infty$. The strict trace slack used to smooth the lower-bound endpoints is essential.
