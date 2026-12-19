# Independent review of the finite archive guarantee

19 December 2026 · [Frozen protocol](plan.md) at `5e64b49` · [Model](../heterogeneity/collapse.tex) · [Independent checks](check_interval.py)

**Verdict.** Both one-sided bounds in the protocol are valid in the stated finite experiment. The simultaneous statement is about the old archive. On an event of probability at least 0.95, the forecast covers the conditional expected regret including the fee, with the independent audit and final randomization integrated out. A particular audit draw can cost more. A smaller forecast can still lead to a worse purchase on a particular population.

I derived the bounds below independently as an AI reviewer. The stronger constants and optional tuning in this note were obtained during review. They played no role in the frozen policy. At the time of review the first 12 SHA-256 digits of [policy.py](policy.py) and [simulate.py](simulate.py) were `dd4fd5ee9957` and `aaf553751cc5`.

## 1. What can be inferred from an aggregate

There are $B$ independent draws $p_b$ from the same arbitrary law $\Pi$. Given the draws, all rows are independent and each market has $n$ rows with common law $p_b$. For a fixed function $Z\in[-1,1]$, we need only its sum $S_b$ in each market. Write $y_b=S_b/n$, $\mu_b=E_{p_b}Z$, $r_b=E_{p_b}Z^2$ and $v_b=r_b-\mu_b^2$. The target $R=E_\Pi r_b$ averages over new markets, each with weight one. No numerical bound on variation between markets enters the procedure.

Let $a$ be a centering value, temporarily fixed given the entire vector of latent laws. For one market define
$$
 W_a=\frac{(S-(n-1)a)^2+(n-1)a^2}{n},
 \qquad E[W_a\mid p_1,\ldots,p_B]=r+(n-1)(\mu-a)^2 .
$$
The omitted subscripts denote that market. A small value is evidence for a small $R$ because heterogeneity increases the conditional mean. A mean inequality alone would not provide the proposed tail probability.

Set $a=B^{-1}\sum_b\mu_b$ and
$$
 \widehat W=\bar y^2+\frac nB\sum_b(y_b-\bar y)^2,\qquad
 \bar W_a=\widehat W+(n-1)(\bar y-a)^2.
$$
The second formula follows by completing the square. In particular,
$E[\widehat W\mid p_1,\ldots,p_B]=\bar r+(n-1)\overline{(\mu-a)^2}-(1-1/n)\bar v/B$.
The last term matters even for a common row law.

Suppose for every such choice of center and every market
$$
 E[e^{-\lambda W_a}\mid p_1,\ldots,p_B]\le 1-D r_b,\qquad 0<D<1. \tag{1}
$$
Conditional independence gives the product bound. The right side is free of $a$, so independence of the latent laws gives
$E\exp(-\lambda B\bar W_a)\le(1-D R)^B$.
Integrating a product of conditional expectations that still involved the common random center would need a separate argument.

Given the latent laws, the $nB$ row deviations have mean zero and range length at most two. Hoeffding's inequality yields $(n-1)(\bar y-a)^2\le 2(1-1/n)\log(2/\alpha)/B$ except with probability $\alpha$. Markov's inequality applied to the exponential and a union bound give
$$
 R\le \min\left\{1,
 \frac{1-\exp\{-\lambda[\widehat W+2(1-1/n)\log(2/\alpha)/B]
                  -\log(1/\beta)/B\}}{D}\right\}
 \tag{2}
$$
with probability at least $1-\alpha-\beta$. The protocol safely rounds $1-1/n$ up to one. Its uncentered test uses $a=0$ throughout, the empirical mean of $S_b^2/n$, and only the $\beta$ event.

### Original centered coefficient

Put $T=(S-n\mu)/\sqrt n$, $d=[n\mu-(n-1)a]/\sqrt n$ and $k=(n-1)a^2/n$. Then $W_a=(T+d)^2+k$. Since $|Z-\mu|\le2$,
$$
 ET^4=\frac{E(Z-\mu)^4+3(n-1)v^2}{n}\le 4v .
$$
For $0<\lambda<1/4$, Cauchy–Schwarz splits the integrand into the deterministic factor $e^{-\lambda(d^2+k)}$ and two factors bounded by
$$
 (E e^{-2\lambda T^2})^{1/2}
 \le (1-2\lambda v+2\lambda^2 ET^4)^{1/2}
 \le e^{-\lambda(1-4\lambda)v},
 \qquad
 (E e^{-4\lambda d T})^{1/2}\le e^{4\lambda^2 d^2}.
$$
The first uses the second-order Taylor upper bound at nonnegative arguments. The second uses the conditional subgaussian bound $E e^{t T}\le e^{t^2/2}$. As $v+d^2+k=r+(n-1)(\mu-a)^2$, their product including the deterministic factor is at most $e^{-\lambda(1-4\lambda)r}$. The chord over $0\le r\le1$ now gives (1) with $D=1-e^{-\lambda(1-4\lambda)}$.

## 2. A stronger centered coefficient for every bounded row law

For all $\lambda>0$ and $n\ge1$, (1) also holds with
$$
 C=3-\frac2n,\qquad D=\frac{1-e^{-\lambda C}}{C}. \tag{3}
$$
Here $C$ is the **best possible constant** in the moment inequality $r\,E W_a^2\le C(EW_a)^2$. The resulting Laplace coefficient is sharp through second order at zero. The proof does not establish optimality at every fixed $\lambda$.

For $n=1$, $W_a=Z^2\in[0,1]$ and the chord bound applies directly. For $r=0$ the statement is automatic. Otherwise take $n\ge2$ and put $\gamma=1-1/n$, $h=(n-1)(\mu-a)^2$ and $w=r+h$. The exact decomposition
$$
 W_a=\frac1n\sum_i Z_i^2+\frac2n\sum_{i<j}(Z_i-a)(Z_j-a)
$$
has a useful orthogonal expansion. After subtracting $w$, its linear part is the sum of centered copies of $Z^2+2(n-1)(\mu-a)Z$ divided by $n$. Its remainder is the sum of $2(Z_i-\mu)(Z_j-\mu)/n$ over unordered pairs. Each pair has zero conditional expectation given one of its rows, so the distinct pair terms are uncorrelated with one another and with the linear part. Thus
$$
 \operatorname{Var}(W_a)
 =\frac{\operatorname{Var}\left(Z^2+2(n-1)(\mu-a)Z\right)}{n}
   +2\gamma v^2.
$$

To control the shift term, $|\operatorname{Cov}(Z^2,Z)|\le 2\sqrt r(1-r)$. Indeed the covariance equals $E[(1-Z^2)(\mu-Z)]$. When $r<1$, the distribution weighted by $(1-Z^2)/(1-r)$ has second moment $(r-EZ^4)/(1-r)\le r$, hence absolute mean at most $\sqrt r$. Also $|\mu|\le\sqrt r$. When $r=1$ the covariance vanishes.

Using $\operatorname{Var}(Z^2)\le r(1-r)$ and $v\le r$ gives
$$
 \operatorname{Var}(W_a)
 \le\frac{r(1-r)}n +8(1-r)\sqrt{\frac{\gamma rh}{n}}
       +4\gamma rh+2\gamma r^2.
$$
Substitute $w=r+h$ and collect terms. The slack satisfies
$$
 \frac{Cw^2}{r}-EW_a^2
 \ge (1-r)\left(3\gamma r+2Ch-8\sqrt{\gamma rh/n}\right)
       +(C-r)h^2/r\ \ge\ 0 .
$$
The final inequality is arithmetic–geometric mean and $3nC\ge8$. For fair signs and $a=0$, $r=w=1$ and $EW_a^2=C$, which proves the constant claim.

Finally $f(x)=(1-e^{-\lambda x})/x=\int_0^\lambda e^{-t x}\,dt$ is decreasing and convex on $[0,\infty)$, with the continuous value at zero. Weight the law by $W_a/w$. Jensen's inequality gives
$$
 1-E e^{-\lambda W_a}
 \ge w f(EW_a^2/w)
 \ge w f(Cw/r)
 =\frac rC (1-e^{-\lambda C w/r})
 \ge rD .
$$
The fair signs also give the expansion $1-Ee^{-\lambda W_0}=\lambda-C\lambda^2/2+O(\lambda^3)$, matching (3). The frozen denominator has second-order coefficient $-9/2$. At $n=128$, $B=4096$ and $\lambda=\sqrt{\log(600)/(2B)}$, direct substitution gives $0.02451514$ for the frozen denominator and $0.02681066$ for (3).

### Optional removal of the separate centering event

For $n>1$, put $A=B(n-1)(\bar y-a)^2=\gamma(\sum_b T_b)^2/B$. The sum of centered noises divided by $\sqrt B$ has conditional subgaussian parameter one. For any $u>2\lambda\gamma$,
$$
 E e^{\lambda A/u}\le(1-2\lambda\gamma/u)^{-1/2}.
$$
To verify this, introduce a standard normal $G$ independent of the experiment, use $e^{x^2/2}=E_G e^{Gx}$ at $x=\sqrt{2\lambda\gamma/(uB)}\sum_b T_b$, apply the subgaussian inequality given $G$ and the laws, and integrate the resulting Gaussian square. This is the standard Gaussian device in [Hsu, Kakade and Zhang, proof of Theorem 1](https://arxiv.org/pdf/1110.2842#page=3).

Use Hölder on $e^{-\lambda B\widehat W/(1+u)}$ with exponents $1+u$ and $(1+u)/u$ after splitting $B\widehat W=B\bar W_a-A$. The bound on its expectation is
$$
 (1-DR)^{B/(1+u)}(1-2\lambda\gamma/u)^{-u/[2(1+u)]}.
$$
At total error $\delta$ set $\ell=\log(1/\delta)$. Markov inversion yields (2) with numerator
$$
 1-\exp\left\{-\lambda\widehat W-
 \frac{(1+u)\ell-(u/2)\log(1-2\lambda\gamma/u)}B\right\}.
$$
The penalty in the fraction is minimized at $u=2\lambda\gamma z/(z-1)$, where $z>1$ uniquely solves $z-1-\log z=2\ell$. Substitution gives $(\ell+\lambda\gamma z)/B$. For $n=1$ use $\ell/B$ directly.

For one fixed scalar statistic, take the infimum of any family of its nondecreasing upper limits, each valid at the same error level. This preserves that error level. For fixed true $R$, the failure events are nested lower intervals in that scalar. Their union is either one of them or an increasing union along a sequence approaching the supremal cutoff. Its probability is the supremum of their probabilities. This permits optimization over admissible $\lambda$ or over centering penalties for the same $\widehat W$. Centered and raw statistics, different sign pairs and different directions still require simultaneous control.

## 3. Sharp raw Laplace bound for ternary rows

Take $Z\in\{-1,0,1\}$ and $n$ even. Write $H_k$ for a sum of $k$ independent fair signs and $c_n(\lambda)=E e^{-\lambda H_n^2/n}$. For every $\lambda>0$,
$$
 E e^{-\lambda S^2/n}\le 1-R+R c_n(\lambda).
$$

Condition first on the market law and number $k$ of nonzero rows. The active signs are iid, possibly biased. With odds $e^{2t}$, the probability of absolute sum $s$ divided by its fair analogue is $\cosh(ts)/(\cosh t)^k$, nondecreasing in $s$. The mean of this ratio under the fair distribution is one. Its covariance with $e^{-\lambda s^2/n}$ is nonpositive. This proves the fair-law upper bound including degenerate biases by continuity.

For $x=\cos(\sqrt{2\lambda/n}\,G)$, the Gaussian characteristic function gives $E e^{-\lambda H_k^2/n}=E x^k$. Pointwise
$$
 x^k\le |x|^k\le1-k/n+(k/n)x^n
$$
by the weighted arithmetic–geometric mean inequality and even $n$ (take $x^0=1$). Now $E k/n=R$. This proves the claim without assuming balance in any market. For each $R\in[0,1]$, mix the all-zero market with mass $1-R$ and the fair active market with mass $R$. Equality holds for the full Laplace transform. This establishes sharpness of the transform envelope. Calibration by exponential Markov inversion can still be conservative.

**Boundaries.** For fixed ternary rows multiplied by fresh independent fair signs, start directly at $H_k$. The target conditional on fixed rows is the observed fraction $k/n$ of active rows, or its average across groups for the product bound by arithmetic–geometric mean. This calculation averages over the signs. Conditioning on a balanced realized sign vector with all rows $+1$ forces a zero sum, invalidating the claim. For odd $n$, the original coefficient can fail even with iid rows. At $n=3$, law $(.45,.10,.45)$ in increasing order and $e^{-\lambda/3}=.01$, $P(S=0)=.1225$ alone exceeds $1-R+Rc_3(\lambda)\simeq .10675$. The implementation omits the raw test for odd sizes.

## 4. From the confidence event to the purchase decision

- For each of six aggregate means $m$, the factors $1\pm(y_b-m)/2$ are nonnegative and have expectation one at the truth. Independence across markets gives a mean-one product. Invert by monotonicity in $m$ in each direction. This is a constant-stake instance of the betting tests in [Waudby-Smith and Ramdas, Section 4](https://arxiv.org/pdf/2010.09686#page=15).
- Hereafter $T=E[XYZ]$ for a fresh sign triple. With $a,b$ now denoting complementary signs, $Z_\pm=(a\pm b)/2$ are observable in sum and $E Z_\pm^2=(1\pm T)/2$. Each of the six choices uses two centered events and one raw event. Thus $12+6(2+1)=30$ events at $0.05/30$ suffice. Intersections and the necessary nonnegativity bounds from Walsh inversion use no further error. The coordinate caps maximize each atom's observable part separately over the box. This can enlarge the set compared to exact joint feasibility. The full-range fallback is safe.
- Writing $F=XYZ$, the scaled gain $g_{xy}=4E[\mathbf 1_{\{X=x,Y=y\}}(F-c)]$ expands to the formula in the protocol. It includes the mass of the cell, which can be zero. The four contributions each carry factor $1/4$ in total expected regret. No division by a cell probability is needed.
- For a crossing interval $[L,H]$, worst losses from switching with probability $p$ are $p(-L)$ and $(1-p)H$. Equalizing them gives $p=H/(H-L)$ and $r=-LH/(H-L)$. For a dominant action $r=0$. The audited sign rule can lose at most its absolute error in scaled gain, plus its numerical tie tolerance $10^{-13}$. The measured six means contribute the largest deviation of the linear part over the box. For the new bit mean, $E|\widehat T-T|\le\sqrt{(1-T^2)/M}\le M^{-1/2}$. These are conditional statements given the archive on the simultaneous coverage event. Sharing the same bit mean across four decisions is allowed by linearity of expectation.
- With $r'_j$ the audited bound in cell $j$, the conditional forecast is $\min\{\sum_j r_j/4,\ \kappa+\sum_j\min(r_j,r'_j)/4\}$. The chosen action attains the smaller upper bound. A tie skips purchase. Multiple prices can be evaluated on the same coverage event. Neither a positive lower confidence bound on actual audit value nor a guarantee about realized audit noise follows.

**Comparator qualification.** The simulated diagonal trigger clips its estimated center to $[-1,1]$ and its estimated radius to $[0,1]$ before intersecting the interval with $[-1,1]$. When the untruncated radius reaches one it can retain a nonzero center. The [adaptive sign rule](../heterogeneity/adaptive.tex) resets its center to zero there. The simulated comparison is a particular transfer of those statistics to four decisions. It has no simultaneous coverage claim.

## 5. The minimax cost of limiting purchases under indifference

I also checked the [audit game](../heterogeneity/audit-game.tex) at SHA-256 prefix `1682c7b7074f`, using the [common exact law lemma](../heterogeneity/matrix.tex), the [sign coordinates](../heterogeneity/sharp.tex) and the [adaptive estimators](../heterogeneity/adaptive.tex). The claimed frontier follows. Its procedure differs from the frozen finite confidence policy above. The cap $q$ applies to commissioning the panel, including at $\kappa=0$, at each population with all four $G_{xy}=0$. At such a population every action has zero pre-fee regret.

**Averaging over the four cells.** Write $H(a,b)=ab/(a+b)$ on the nonnegative quadrant and $H(0,0)=0$. Its Hessian off the origin is $-2(b,-a)^\top(b,-a)/(a+b)^3$, so it is concave by continuity. For each crossing interval let $a=-L,b=H_{\rm upper}$ and for each one-sided interval use $a=b=0$. Clipping both endpoints preserves their order and does not increase the length. The empirical cell masses sum to one, hence
$$
 r=\tfrac14\sum_j H(a_j,b_j)\le H(\bar a,\bar b),\quad
 \bar a+\bar b\le 2e,\quad \bar a\le 1+c,\quad \bar b\le1-c .
$$
The maximum uses $\bar a=\bar b=e$ if $e\le 1-c$. Otherwise choose $\bar b=1-c,\bar a=2e-(1-c)\le1+c$ since $e\le1$. This gives precisely $D_c(e)$. Its derivative goes from $1/2$ on the linear piece to $(1-c)^2/(2e^2)$ on the second piece. At $c=1$ the function is identically zero.

**Averaging over archives.** Given latent laws, $U,V$ have means $\bar\theta+\beta,d_*$ with $|\beta|\le d_*$ and conditional variances bounded by a constant times $(1+d_*)/B$. To see uniformity, center each ordered-pair term given both laws. Bounded row means have centered second and fourth moments of order $1/n$ and $1/n^2$. The conditional variance of a term is bounded by a constant times $1+n\|\mu_i-\mu_j\|^2$. The terms for disjoint ordered pairs are independent, and each pair has $O(B)$ overlaps. The average squared mean difference is twice the trace of the latent sample covariance. This recovers the stated bound including $B=2$ and $n=2$.

On $d_*\le2$ and $V<1$, $(|t-T|-e)_+$ is bounded by
$|U-\bar\theta-\beta|+|\bar\theta-T|+|V-d_*|$. At $V\ge1$ the reset $t=0,e=1$ eliminates the excess. On $d_*>2$, the conditional probability of $V<1$ is at most $C(1+d_*)/[B(d_*-1)^2]=O(B^{-1})$. The clipped errors are bounded. This proves
$$
 E (|t-T|-e)_+ + E|e-\min(1,d_*)|=O(B^{-1/2})
$$
without requiring $d_*$ itself to concentrate. Projection onto the estimated natural interval adds at most $(1+c)|d_j-\widehat d_j|$ to the distance, by nonexpansiveness of projection and the true natural range. The pre-fee regret as a function of $G_j$ has slopes in $[-1,1]$. Thus the actual no-panel regret is **bounded above** by $r$ plus a nonnegative error with expectation $O(B^{-1/2})$. Its absolute difference from $r$ can be large.

Commission with probability $q$ only at $r>\kappa$. This satisfies the cap even conditionally on every archive. The paid branch costs at most $\kappa$ plus the old linear-part estimation error and panel error. The conditional expectation of the latter is at most $M^{-1/2}$ by independence. Selection can only decrease the contribution of the nonnegative old error bounds. Put $F_q(x)=x-q(x-\kappa)_+$. Its slopes are $1$ and $1-q$, so $F_q\circ D_c$ is concave, nondecreasing and one-Lipschitz. Therefore
$$
 E F_q(r)\le E F_q(D_c(e))
 \le F_q\!\left(D_c(\min(1,E d_*))\right)+O(B^{-1/2}).
$$
This step uses the preceding absolute error, then Jensen for the composition with $\min(1,\cdot)$. Since $E d_*\le(n-1)h_n^2/6$, adding the two error terms gives the finite bound with coefficient one on $M^{-1/2}$.

**Why the cap binds at difficult alternatives.** For $c<1,w>0$ use $[c-w,c+w]$ if feasible, and $[1-2w,1]$ otherwise. Both contain $c$ strictly. Contract the endpoints toward $c$ by a common fraction $\epsilon\in(0,1)$ to give $t_-,t_+$, with midpoint $t_0$. Their half-width is $(1-\epsilon)w$. Choose $s$ between it and $w$. At $t\in\{t_-,c,t_+\}$ all atoms of $(1+txyz)/8$ are positive, and $sI+(t_0-t)P$ has least eigenvalue $s-|t_0-t|>0$. Its trace $6s$ is eventually below $(n-1)h_n^2$, including the case $\tau=\infty$. The three summary matrices equal $(1+s)I+t_0P$. The common-law lemma gives exactly equal archive laws with the required barycenters, so the middle population is *exactly* indifferent. Equality only of the first two archive moments would leave the lower bound unsupported.

Write $\lambda$ for the common probability of buying. Then $\lambda\le q$. Let $z$ be the average probability of both declining and switching in a cell, averaged over the four equally likely cells. This joint probability avoids conditioning on an event of probability zero at $\lambda=1$. Even if purchase eliminates all subsequent regret, endpoint risks are bounded below by
$$
 \lambda\kappa+(c-t_-)z,\qquad
 \lambda\kappa+(t_+-c)(1-\lambda-z).
$$
Minimizing their maximum over $0\le z\le1-\lambda$ gives $\lambda\kappa+(1-\lambda)(1-\epsilon)D_c(w)$. Minimization over $0\le\lambda\le q$ and then $\epsilon\downarrow0$ yield $F_q(D_c(w))$. If $w=0$ or $c=1$, nonnegative regret suffices. For $\kappa<D_c(w)$ any sequence attaining the unrestricted optimum must have its **supremal** commissioning probability over indifferent populations tend to one. The worst indifferent laws may vary with $n$. There is no pointwise assertion for every indifferent population. At $\kappa\ge D_c(w)$ this necessity disappears.

## 6. Prior results and scope

[Yu et al., Section 6.2](https://arxiv.org/pdf/1402.5902#page=5) study conditionally iid bags and the relationship between errors of predicted and observed proportions and individual binary error. Their binomial calculation imposes matched positive rates within each component. The ternary calculation above allows arbitrary imbalance within each market. It optimizes a Laplace transform over the mixture at fixed average error.

[Li et al., Section 3](https://arxiv.org/pdf/2406.00487#page=8) already use exactly $\widehat W$ as empirical debiased square loss for binary predictions and labels under common iid sampling. [Busa-Fekete et al., equations (2)–(3)](https://arxiv.org/pdf/2505.05355#page=5) give a related population-centered square loss. [Scott and Zhang, conditional sampling models](https://arxiv.org/pdf/2006.07330#page=6) treat variation of label proportions with shared class-conditional feature laws. Here neither those shared conditional laws nor a bound on between-market variation is required for the finite confidence claim.

For random signs, squared signed projections for second moments are classical. [Alon, Matias and Szegedy, second-moment algorithm](https://www.cs.swarthmore.edu/courses/CS91T/S23/hw/AMS-Frequency-Moments.pdf#page=4) use four-wise independence for their variance calculation. The exact conditional fair-sum argument above uses fully independent signs. This targeted search supports distinguishing the inferential assumptions and guarantees. It does not establish priority of the inequalities.

## 7. Reproduction

Run from the repository root. The check uses the locked project, Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. There is no external data source or training split.

```sh
cd agents/collaborative-memory/assurance
ulimit -v 2097152
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 taskset -c 0 \
uv run --locked --offline python check_interval.py
```

The check passed 2,400 exact rational moment cases on a five-point row lattice with $n=1,\dots,6$, all six fair-sign equalities, 540 raw ternary transform cases and the odd-size negative control. It compared 45 panel calculations using degenerate or interior bit laws and empirical feature vectors from single atoms or zero. It independently reconstructed replicate zero of all 14 scenarios and replicates one and two of the two rotating-pair scenarios, seeded by $[616807,i,\mathrm{rep}]$ as in the protocol.

For those 18 archives the reference calculation inverts each mean test by root finding, searches all 64 corners of the six-dimensional box, computes gains from the original eight profiles and sums over all 4,097 panel outcomes. It also derives the comparison estimates from distinct-market products and solves the maximum-entropy condition by equating products of atom probabilities. Across the 90 archive–fee combinations it matched all purchase choices (26 purchases), coverage flags, scaled decisions and reported policy and comparator regrets within the script tolerances. These checks exercise the reviewed implementation. The uniform coverage statement rests on the proof above.
