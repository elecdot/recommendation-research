# A dimension-free version for correlation clustering

25 December 2026. Research lead's extension to [the logarithmic width proof](alphabet.md), equations (1)–(18) in the version with vertex count $O(r^5\log^2(2q)/\varepsilon^2)$. This is a proposed proof for independent review.

For a fixed bounded matrix $A_{ij}$ and a probability measure $\nu$ on a finite column set, let $u_{jb}$ be real with $\sum_b|u_{jb}|\le 1$ for each $j$. Define
$$
 f_i(u)=\max_{b\in[q]}\sum_j\nu_j A_{ij}u_{jb}.
$$
I claim that for independent fair signs,
$$
 \mathbb E\sup_u\sum_i c_i\xi_i f_i(u)\le C\|c\|_2
$$
with an **absolute constant independent of the number of labels**. Unlike (1), the matrix applied to the column weights is common to all labels.

## Reduction to a band

Order labels by decreasing mass $\sum_j\nu_j|u_{jb}|$. Divide into bands $k,\ldots,2k-1$ for powers of two $k$, truncating at $q$. This permutation preserves all maxima. In one band each mass is at most $a=1/k$. Enlarge the domain by allowing independent choices in each band, while keeping the per-column bound and this mass restriction. For two real classes the width of the maximum is at most the sum of widths by $\max(x,y)=(x+y+|x-y|)/2$ and one-sided scalar contraction. Thus a width bound $C k^{-1/4}\log^C(2k)$ per band suffices.

Take one band with at most $k$ labels. Each column is a simplex vector on the positive and negative copies of these labels plus a dummy zero. All coordinates are nonnegative. The total absolute budget in a label $b$ is the sum of its positive and negative masses and is at most $a$. The matrix on the expanded alphabets sends the $b$ coordinates to rows with label $b$ only, via $A_{ij}$ or $-A_{ij}$. All other coefficients including dummy vanish. This is a closed convex restriction of the width problem in (1). Its conditional means still satisfy the restriction.

## Cost of a band

Use the minimizer and two-step comparisons in §§2–7 of the width proof. Write $L=\log(4k+2)$ and $K=k_t=2^t$ to distinguish levels from the band size $k$. Normalize $\sum c_i^2=1$. The sign-sum estimate for $f(M_0)$ and all differences uses norm bound $2a$ instead of two, including the exponentially small tail term. Early levels $K<k^{3/2}$ cost $O(a k^{3/4})=O(k^{-1/4})$ directly in (4) since all scores have magnitude at most $a$ and all gaps at most $2a$. In the optimality argument apply replacements only at later levels, summing the inequalities as in §2.1 (the $t-1$ term cancels locally as before). The plan is to replace (7) at those levels by
$$
 \sum_t\mathbb E R\left[\exp(c z_t^2/\sqrt a)-1\right]\le C L^3 .
 \tag{C1}
$$
Together with (6) and Cauchy–Schwarz this gives $O(a^{1/4} L^2)$ for the sum in (5). The flag still costs $O(L)$ since $|z_t|\le 2a$ there.

Here $\rho,\gamma$ are the coarser and refined joint column/label probabilities as in §2.2. For each real label $b$ write $B_{tb}$ for its contribution to $B_t$, summing both copies with the **nonnegative** integrand $\gamma_e\log(\gamma_e/\rho_e)-\gamma_e+\rho_e$. Write $P_{tb}=\sum_i R_{ib}$, the conditional probability of row winner $b$. We have, for $\theta=1$ or $1/2$,
$$
 \sum_t\mathbb E\sum_b P_{tb}^{\theta} B_{tb}
       \le C a L\sum_b\mathbb E(\max_t P_{tb})^\theta
       \le \begin{cases}
               C a L^2&\theta=1,\\ C\sqrt a L&\theta=1/2 .
            \end{cases}                                      \tag{C2}
$$
Indeed, on any parent atom, the conditional expectation of all future $B_{tb}$, starting at this parent, is at most $C a L$. Telescope the convex quantity $\sum_{e=(j,b,\pm)}\rho_e\log(\rho_e/\nu_j)$, which lies between $-C a L$ and zero by total mass at most $a$, since for mass $m$ the lower bound is $m\log(m/2)$. The two-step refinements cost at most twice the one-step increases. For any threshold on $P_{tb}$, charge all its exceedances to the first such parent using this conditional future bound. Integrate the threshold to get the first inequality. The bounded nonnegative martingale $P_{tb}$ has crossing probability at most $\min(1,P_{0b}/x)$ at $x$ by stopping. Integration and summing the initial probabilities gives $O(L)$ at exponent one and $O(\sqrt k)$ at exponent $1/2$.

**Spectra.** The full squared Frobenius norm in (10) is now at most $a$. The sum over levels in either estimate there is $O(a L^2)$ for every shift. In (11), the squared norm of row $(i,b)$ is at most $a R_{ib}$, and that of column $(j,b,\pm)$ is at most $P_{tb}\rho_{jb\pm}$. For the mixed term use the block diagonal structure of the weighted matrix. The truncation $Q$ in that variational inequality can be chosen block diagonal (break singular ties inside the blocks). Its block $b$ has Frobenius norm at most $\sqrt{a P_{tb}}$. Thus the cross term is at most
$$
 \sum_b\sqrt{a P_{tb}}\|\Delta\sqrt{R_b}\|_2
                   \|\Delta\sqrt{\rho_b}\|_2
 \le \tfrac12 a\sum_b\|\Delta\sqrt{R_b}\|_2^2
       +\tfrac12\sum_b P_{tb}\|\Delta\sqrt{\rho_b}\|_2^2 .
$$
The squared Hellinger terms per block are bounded by the same nonnegative divergence integrand. Use (C2) at exponent one for the one-step column drops (dominated in conditional expectation by the two-step ones). This proves the stated spectral sums.

**Group zero.** In (16) this gives $C2^{-j}a L^2$. In the Gaussian proof of (17) each row's variance is at most $a$. Replace the denominator in the exponential by $a$ and the variance budget on the right before summing by $H_{t,j}/a$. This gives $C_\eta 2^{\eta j}L^2$ after summation. Keep the rank truncations block diagonal. Neither log code size changes.

**Large ratios, squared error.** In §6.2 the high and low errors and the sums of $J_t$ now cost $O(aL^2)$. In the middle calculation denote by $m_{tb}$ the sum of positive increments in the large-ratio bins on label $b$ (both copies). Thus $m_{tb}\le a$ and $m_{tb}\le C B_{tb}$. For each middle projection, $d_{ge}\le\sqrt{P_{tb}}$ when column $e$ carries label $b$, by support of the original column. The dummy can be left out altogether. Consequently
$$
    S_t\le\sum_b m_{tb}\sqrt{P_{tb}},\qquad
    \sum_t\mathbb E S_t\le C\sqrt a L
$$
by (C2). Retain the factor $S_t$ in the last estimate of §6.2. From $S_t\le CB_t$ and $b_t^2\ge B_t$ off the flag, the bound
$C S_t^2(1+\kappa)/b_t^2+C4^{-t}$ is at most $C(S_t+J_t+4^{-t})$. Hence the sum of squared errors is at most $C\sqrt a L^2$, using $K\ge k^{3/2}$ for the rounding terms.

**Large ratios, exponential excess.** Instead of sampling all columns together in §6.1, give a code to each real label separately. Write $m_b=m_{tb}$, $m=\sum_b m_b\le1$. When $m_b>0$ set $\theta_b$ equal to its large positive increments divided by $m_b$ and $\kappa_b=\mathrm{KL}(\theta_b\Vert\rho)$ using the entire parent column law as reference. Then
$$
 m_b\kappa_b\le C B_{tb}+m_b\log(1/m_b).
$$
Apply (13) on the row coordinates for this label, taking the normalized row law within it. Labels of zero row mass are irrelevant. Choose integer coding budgets
$$
 K_b=\left\lceil K\, m_b^2(1+\kappa_b)/W\right\rceil,
       \qquad W=\sum_b m_b^2(1+\kappa_b)
$$
for positive $m_b$, with zero vector for the others. The total is at most $K+k$. Record also the budget vector and each multiplier $\sqrt K\,m_b/b_t$ on a grid of spacing $2^{-t}$. Their logarithmic cost is $O(k\log(2K))=O(K)$ on the late levels. For a fixed budget the code family from (13) is common to all targets, regardless of $\kappa_b$.

The squared scale of every label error before rounding is at most $C W/b_t^2$. Use $m_b\le a$, $m\le C B_t$ and the bound on $\kappa_b$ to obtain
$$
 W/b_t^2\le C \min\{a L,\ m(1+\log(1/m))\}.
$$
In detail, $\sum_b m_b B_{tb}\le B_t\min(a,m)$ and
$\sum_b m_b^2(1+\log(1/m_b))\le m\min(a,m)(1+\log(1/\min(a,m)))$
by monotonicity of $v(1+\log(1/v))$ on $(0,1]$. The minimum above, squared, is at most $C a m L^2$. For $m\le a$ use $m(1+\log(1/m))^2\le C a L^2$. For $m\ge a$ use the first term. The scale after dividing by $a^{1/4}$ is thus bounded, with fourth power at most $C m L^2$. Therefore (13), the power series of $\Psi$, and convexity to absorb rounding give
$$
   \sum_t\mathbb E\,R\Psi(c\,e_t^{(4)}/a^{1/4})\le C L^3 ,
$$
since the normalized row weights across the labels are $P_{tb}$ summing to one. The term from rounding is summable since $2^{-t}\le a^{3/2}$.

Apply the tail argument of §7 to $z_t/a^{1/4}$. All the bounds required there have just been shown, since $a\le\sqrt a$. This yields (C1). Summing $k^{-1/4}\log^2(4k+2)$ over dyadic bands gives the claim.

## Application to correlation clustering

Let $A$ be any symmetric zero-diagonal matrix with entries of magnitude at most one. For each $q=1,\ldots,n$ let
$$
 V_q(A)=\frac1{n^2}\max_{\pi:[n]\to[q]}\sum_{i,j} A_{ij}\mathbf1\{\pi_i=\pi_j\}.
$$
The maximum is the same on the product of simplices with dot products in place of the indicators, by separate linearity. The constraint permits **at most** $q$ groups. For a uniform subset of $s$ vertices use the same normalization by $s^2$ on the induced submatrix and the same label budget. Then
$$
 \mathbb E\max_{1\le q\le n}|V_q(A[S])-V_q(A)|
       \le C \sqrt{1/s-1/n}.
$$

Here is the small extra detail to take the maximum over all $q$ inside the expectation. In each dyadic band allow every count $1,\ldots,k$ of labels, as the last band can end early. The Rademacher supremum at a fixed count is a bounded-differences function with coordinate sensitivities $2a|c_i|$, so the expected maximum over counts costs at most $C a\sqrt{\log(2k)}\|c\|_2$ extra. For a variable number of bands, the family of maxima starting in band $k$ is contained in the pointwise maximum of two classes. The first is the class for this band alone, and the second consists of the maxima starting in band $2k$ together with the constant $-1/k$. This last option represents stopping at the current band since its scores are at least $-1/k$. The family starting at $2k$ contains zero, so including the constant adds at most $\mathbb E|\sum_i c_i\xi_i|/k\le\|c\|_2/k$ to its width. Recurse from the last band. All the added costs are summable. Thus even the union over $q$ has width at most $C\|c\|_2$.

For $s\le n\le2s$, write $w_i=1/n$ and $w'_i=\mathbf1_{\{i\in S\}}/s$. For $x_i\in w_i\Delta_q$, $y_i\in w'_i\Delta_q$, symmetry and the bound on row mass imply
$$
 |\langle y,Ay\rangle-\langle x,Ax\rangle|
 \le\frac2s\sum_i\|(A(y-x))_{i,:}\|_\infty .
$$
Thus it suffices to compare the two linear images by $A$ using Hausdorff distance in this norm. By support functions this is $(2n/s)$ times
$$
 \sup_u\left|\sum_i(w'_i-w_i)\max_{b\le q}\frac1n\sum_j A_{ij}u_{jb}\right|
$$
with $\sum_b|u_{jb}|\le1$. Take the maximum over $q$ here. Replace $w$ in the difference by an independent copy of $w'$ by Jensen, pair the symmetric difference as in §1 of [alphabet.md](alphabet.md) and apply the dimension-free width. For $n>2s$ pass through nested subsets doubling sizes from $s$ up to $n$. The sum of the one-step bounds remains $O(1/\sqrt s)$.

For a complete signed graph set $A_{ij}=1$ on positive edges and $-1$ on negative edges, zero on diagonals. The minimum number of disagreements with at most $q$ clusters is $|E^+|-n^2 V_q(A)/2$. A uniform induced sample estimates the first normalized term with expected absolute error $O(1/\sqrt s)$ by bounded differences and bias $O(1/s)$. Thus $s=O(\varepsilon^{-2})$ and $O(\varepsilon^{-4})$ queries suffice even to estimate the **entire curve of optimal costs**, including unrestricted cluster count, to simultaneous additive error $\varepsilon n^2$. Full observation truncates the bound at $O(n^2)$.

For a matching adaptive lower bound at every fixed or growing cluster allowance $q\ge2$, use [the paired graph](graphs.tex) of the sign experiment, reversing edge polarity so $A_{ij}=1-2G_{ij}$ for distinct vertices. Consider even $n$ first. Then $|E^+|=n^2/4$ and $\sum_{i<j}A_{ij}=n/2$. For any clustering,
$$
 \sum_{i<j}A_{ij}\mathbf1\{\pi_i=\pi_j\}
  \le\max_\sigma\sum_{i<j}A_{ij}\sigma_i\sigma_j
$$
by assigning one independent sign per cluster. For a cut with labels $\sigma$, the latter quadratic form is $n/2-2|\mathrm{cut}|+4\sum_{ij\in\mathrm{cut}}G_{ij}$, where $|\mathrm{cut}|$ counts all cross pairs. A direct bound that also applies to unbalanced cuts follows from the pair decomposition: every within-pair term is at most one and between distinct pairs $r,s$ the sum is $4Y_{ij}v_r v_s$ with $v_r=(\sigma_{r,+}-\sigma_{r,-})/2$. Thus the null upper bound is $O(l^2/\sqrt{q_0})$ with high probability for $l=n/2$, $q_0=\min(l,\lfloor\varepsilon^{-2}\rfloor)$ base groups, by the same union bound over group box endpoints as in the graph argument. Under the alternative take the two-cluster solution from the planted bisection, splitting every pair. Then the within-cluster signed sum equals half the total signed sum plus half the displayed quadratic, so the within-pair terms cancel and the score is at least $c a_0 l^2/\sqrt{q_0}$ with high probability for a sufficiently large fixed signal constant $a_0$. The ranges separate. An odd extra vertex changes the cost by at most $n$ and can be supplied deterministically. The transcript lower bound therefore gives $\Omega(\min(n^2,\varepsilon^{-4}))$ adaptive queries, including on exactly regular positive-edge graphs for even sizes. This gives a value bound in the unrestricted pair-query model. It does not give labels for unsampled vertices.
