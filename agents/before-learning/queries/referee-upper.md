# Referee report on dense MAX-CUT estimation

25 December 2026, local time. Internal proof and priority check. I examined the upper bound and adjacent results. I did not referee the proposed adaptive lower bound here.

**Verdict.** The quartic upper bound holds in the required worst-case pair-query model. [He, v2, Theorem 4.1](https://arxiv.org/html/2611.00682v2#S4) is usable. Two contemporaneous primary sources matter as well. [Bender and Krauthgamer, Theorems 1.1 and 2.1](https://arxiv.org/html/2611.03205v1#S2) give a fixed-size estimator with replacement. [Bei and Wu, Theorem 4 and Lemma 5.4](https://arxiv.org/html/2611.03468v1#S5.SS4) cover the maximum cut and distance to bipartiteness jointly. **Bei and Wu explicitly ask whether adaptive algorithms can beat quartic query cost** in [§8, first question](https://arxiv.org/html/2611.03468v1#S8.SS0.SSS0.Px1). Cite that question directly. Their adaptive lower bound counts vertices. He improves the lower bound on queried pairs to cubic.

## Exact comparison

Write $M$ for the maximum number of crossing edges and $D=|E|-M$ for the minimum number of deletions that make the graph bipartite. Each unordered edge counts once. A query on two distinct vertices returns one adjacency bit. The target is an estimate within $\varepsilon n^2$ with probability at least $2/3$ on **every** simple graph. Computation is unrestricted. The budget is the maximum number of distinct pairs queried over inputs and internal coins. A repeat can be simulated. Normalized distance in adjacency-matrix entries is $2D/n^2$.

| Primary source | Hypotheses and conclusion |
| --- | --- |
| [He, §§3–4](https://arxiv.org/html/2611.00682v2#S3) | Every $n\ge2$, $0<\varepsilon\le1$. For $s=\lceil C/\varepsilon^2\rceil$ inspect everything if $n\le s$. Otherwise sample each vertex independently with probability $s/n$. Abort before querying if more than $2s$ are selected. Return $n^2M(G[Q])/s^2$ on the ordinary branch. The denominator is the square of the **expected** sample size. |
| [He, §§6–7](https://arxiv.org/html/2611.00682v2#S7) | For sufficiently small $\varepsilon$ and $n\ge\lceil\varepsilon^{-2}\rceil$, lower bounds are $\Omega(\varepsilon^{-4})$ nonadaptively at success $2/3$ and $\Omega(\varepsilon^{-3})$ adaptively at $99/100$. A median of a constant number of independent runs transfers the latter to $2/3$. Remark 7.6 identifies a limitation of an arbitrary-posterior inequality. |
| [Bender and Krauthgamer, §§2, 4](https://arxiv.org/html/2611.03205v1#S4) | Uniform independent draws from all vertices work for weights in $[0,1]$ and give expected normalized absolute error at most $48/\sqrt{k}$. Thus $k=\lceil20736/\varepsilon^2\rceil$ suffices. Repeated vertices make zero-weight mutual edges and identical external rows. Query each original pair once. Their importance-sampling lower bound concerns a particular sampling scheme. Cut recovery in §3 uses additional queries. |
| [Bei and Wu, Theorem 4](https://arxiv.org/html/2611.03468v1#Thmtheorem4) | Joint estimation of $M,D$ costs $O(\varepsilon^{-4})$ nonadaptive queries. For $0<\varepsilon\le1/64$, $n\ge C\varepsilon^{-2}$, each task requires $\Omega(\varepsilon^{-4})$ nonadaptive queries and $\Omega(\varepsilon^{-2})$ examined vertices even adaptively. |

Keep partition recovery and threshold testing separate from scalar estimation on every graph. For the near-zero threshold problem see [Ghosh et al., abstract and §5](https://arxiv.org/pdf/2204.12397#page=16). Their [earlier estimation manuscript](https://arxiv.org/abs/2110.04574) was withdrawn. The $O(\varepsilon^{-4})$ upper bound pays for exact optimization on the sample and implies no polynomial running time in $1/\varepsilon$. He mentions geometric gaps in a RAM model. The query result needs no unit-cost exact geometric sampling assumption.

For transferring a proposed lower bound between $M$ and $D$, estimate $|E|$ from uniformly random unordered pairs at cost $O(\varepsilon^{-2})$ by Hoeffding. Give each estimate error $\varepsilon n^2/2$ and failure probability $\le1/6$ by constant amplification, then subtract. The extra cost is negligible at quartic scale. If a lower bound holds for all small $\varepsilon$ and all $n\ge C\varepsilon^{-2}$, smaller $n$ follow for sufficiently large $n$ by applying it at $\varepsilon'=\sqrt{C/n}\ge\varepsilon$. This gives $\Omega(n^2)$ there. Bounded $n$ can be handled separately using the complete and empty graphs for $M$ at $n\ge2$ and $D$ at $n\ge3$.

## Audit of He's proof

The [version history](https://arxiv.org/abs/2611.00682) gives 31 October 2026 for v1 and 3 November for v2. I used v2. The [author's page](https://he-songhua.github.io/) links the preprint. I found no basis for claiming peer-reviewed publication.

1. The signed quadratic formula includes the factor $1/4$ because both orientations occur. The zero diagonal justifies optimizing over the cube for the original and restricted matrices. The spectrally truncated matrix can have diagonal entries. Keeping its optimization fractional, as the paper does, is essential.
2. [Rudelson and Vershynin, Theorem 1.5 and §4.1](https://arxiv.org/pdf/math/0503442v3#page=4) use independent Bernoulli selectors and the same set on both axes. The three terms scale as $p^2,p,p^{3/2}$. Removing the residual diagonal costs at most $n/\tau$ in the full unnormalized norm, since $|R_{ii}|=|L_{ii}|\le(A^2)_{ii}/(\tau n)\le1/\tau$. The row and column norm sums are each at most $n^{3/2}$. Equation (4.2) of that source should use an upper bound when separating suprema, and the factor two in (4.4) should be retained. Both corrections preserve its absolute-constant theorem. The direct argument below bypasses this dependency.
3. For the retained part, the vectors $y_i$ in He's (17) have average squared norm $\le1$. In (22) the absolute supremum incurs a factor two before contraction. Independent resampling gives $\operatorname{Var}\Delta\le1/s$, hence $\mathbb E\Delta^2\le17/s$. The potentially dangerous gradient is evaluated at a **population** point in both directions of the comparison. There $\|Dw\|\le1$ by orthogonality. Only the quadratic remainder costs $\Delta^2/\tau$. No bound on the sampled gradient is needed.
4. At $\tau=s^{-1/2}$ the normalized expected error constant in Theorem 4.2 is $(3C_{\rm res}+29)/4$, with $C_{\rm res}=2C_{\rm RV}$. The failure bound $e^{-C/3}+C_0/\sqrt C$ uses no independence between the cutoff and the estimate. These constants depend on the unspecified absolute constant in the restriction theorem. The next section gives a separate explicit choice.
5. [He, Appendix A](https://arxiv.org/html/2611.00682v2#A1) assumes distinct triples $(f,u,v)$ with $u<v$ and Boolean $f$ on two bits. Each queried pair returns **all** its predicates. There are at most 16, and at most eight are true at any fixed input. The symmetric one-hot matrix uses half contributions. One selector controls both labels of a variable. Lemma A.3 correctly applies the restriction bound to each of the four variable-indexed blocks. The within-variable residual entries, including off-label entries, are bounded by $2B^2/\tau$ for $B=16$. In A.4 the support maximum splits into a midpoint plus an absolute difference, giving $\mathbb E\Delta\le\sqrt{10t_y/s}$ and the looser second-moment bound $17t_y/s$. With $t_y\le4B^2$ this yields A.5. Unbounded multiplicities, a growing alphabet and access to just one unknown predicate per query require their own analysis.

## A direct graph proof with explicit constants

This local derivation combines the support-function comparison in [He, §4.2](https://arxiv.org/html/2611.00682v2#S4.SS2) with the swap-invariant enlargement in [Bender and Krauthgamer, §2.4](https://arxiv.org/html/2611.03205v1#S2.SS4). The essential simplification is to measure the error of the full adjacency operator in a weighted $\ell_1$ norm. This also proves a simultaneous guarantee for both graph quantities.

Let $A$ be the symmetric zero-diagonal adjacency matrix, $\xi_i$ independent Bernoulli$(p)$, $s=np\ge1$, $P=\operatorname{diag}(\xi)$ and $Q=\{i:\xi_i=1\}$. Define

$$
 H(w)=\min_{|x_i|\le w_i}x^\top A x,\qquad
 U_w=A\prod_i[-w_i,w_i].
$$

Write $p$ for the constant vector when used as a subscript or argument. For $|x_i|\le\xi_i$, $|y_i|\le p$,

$$
 |x^\top Ax-y^\top Ay|
 \le\sum_j(p+\xi_j)|(Ax-Ay)_j|.
$$

Thus $|H(\xi)-H(p)|$ is at most the Hausdorff distance of $U_\xi,U_p$ in the displayed weighted norm. Both sets are compact convex. Testing inclusion in the other set plus a norm ball by separation expresses this distance as

$$
 \Delta=\sup_{|u_j|\le p+\xi_j}
 \left|\sum_i(\xi_i-p)|(Au)_i|\right|.
$$

Take an independent copy $\xi'$. Conditional Jensen replaces $p$ in the difference by $\xi'_i$ under the supremum. Enlarge the box to $|u_j|\le b_j=p+\max(\xi_j,\xi'_j)$. Swapping each pair independently preserves this box, so with $d_i=\xi_i-\xi'_i$ we can insert independent signs $\eta_i$ before $d_i$ in the unconditional expectation. Splitting the absolute supremum into two one-sided suprema and applying scalar Rademacher contraction gives

$$
 \mathbb E\Delta
 \le 2\mathbb E\sup_{|u_j|\le b_j}\sum_i\eta_i d_i(Au)_i
 =2\sum_j\mathbb E\left[b_j\left|\sum_i\eta_i d_i A_{ij}\right|\right].
$$

For the contraction step, freeze the other signs. Twice the average of $\sup_u(c_u+\eta|a_u|)$ is $\sup_{u,v}(c_u+c_v+|a_u|-|a_v|)$. Bound the last two terms by $|a_u-a_v|$ and exchange $u,v$ if needed to remove this absolute value. This gives the corresponding expression for $\eta a_u$. Iterate with $a_u=d_i(Au)_i$ and absorb the signs of $d_i$ into $\eta_i$.

The zero diagonal makes $b_j$ independent of the sum inside the absolute value. Its mean is $3p-p^2$, and the signed sum has second moment $2p(1-p)\sum_i A_{ij}^2$. Since $\sum_j\|A_{\cdot j}\|_2\le n^{3/2}$,

$$
 \mathbb E|H(\xi)-H(p)|\le 6\sqrt2\,s^{3/2}.
$$

The other term $T=\mathbf1^\top PAP\mathbf1$ has mean $p^2\mathbf1^\top A\mathbf1$ and variance at most $2s^2+4s^3$, by counting identical edge pairs and pairs sharing one vertex. The sampled maximum cut and deletion count are $(T-H(\xi))/4$ and $(T+H(\xi))/4$ respectively. Coordinate-wise linearity justifies the cube minima. Hence

$$
 \mathbb E\max_{V\in\{M,D\}}
 \left|\frac{V(G[Q])}{s^2}-\frac{V(G)}{n^2}\right|
 \le\frac{6\sqrt2+\sqrt6}{4\sqrt{s}} .
$$

In He's algorithm one may therefore take **$s=\lceil81/\varepsilon^2\rceil$** for joint estimation. In the sampling branch the failure probability is at most $(6\sqrt2+\sqrt6)/36+e^{-27}<1/3$, and fewer than $2s^2$ distinct pairs are queried. These are sufficient constants only.

## Cross-check on nonuniform retention

I independently obtained the integrated derivative and mixed sum $L$ of the [sampling report](referee-sampling.md) for scalar values before reading that report. I checked the extension to Euclidean output there. It gives an affirmative answer to [Bei and Wu, §8, second question](https://arxiv.org/html/2611.03468v1#S8.SS0.SSS0.Px2) under their [§1.1 assumptions](https://arxiv.org/html/2611.03468v1#S1.SS1).

The potentially problematic point is conditioning on a data-dependent norm. On the segment joining feasible block vectors $y,z$, all terms differentiated outside a fixed $(r-1)$-set $J$ contract against the *same* tensor of the undifferentiated variables. Summing those derivatives before taking norms gives the block $(B(y-z))_J$. The dual radius $a_J$ depends only on the coordinates in $J$. Conditional Jensen is valid with these radii held fixed. Enlargement to radii invariant under swaps must precede the introduction of independent signs. After contraction the random norm in each summand uses only variables outside $J$, so the expectation factors. A repeated index inside a single interaction could invalidate both arguments. Convexity is required for the projected linear images. The nonlinear image need not be convex, and replacing local sets by convex hulls need not preserve a discrete vector-valued attainable set.

Two quantitative checks follow.

* In each direction, $2(2^r-1)L/r$ may be replaced by $\sqrt{\pi}(2^r-1)L/r$. [Maurer, Theorem 3, pp. 3–4](https://arxiv.org/pdf/1605.00251#page=3) permits standard normal coordinates on the right with constant $\sqrt{\pi/2}$. Their second moments are still one. The factor $\sqrt2$ from $\mathbb E(\zeta_i-\zeta_i')^2=2\sigma_i^2$ remains. For a two-label payoff bounded by $B$ this gives expected normalized absolute error at most $6\sqrt{\pi}B/\sqrt{s}$ under uniform retention, since $\|A_{\{i,j\}}\|_F\le2B$ and $L\le 2Bs^{3/2}$. Thus $s=\lceil1600B^2/\varepsilon^2\rceil$ suffices with the same cutoff when $B\ge1$.
* The mixed sum can have the correct order even when only a single face contributes. Take $r-1$ deterministic vertices of weight one with one free sign $x$ and the other coordinates fixed to one. Attach $m$ independent Bernoulli$(1/2)$ leaves with state one, $m$ even. Each interaction consists of the common face and a leaf, with coefficient $a_i\in\{-1,1\}$ balanced across leaves. The population optimum is zero. The restricted optimum is $|\sum_i a_i\zeta_i|$, distributed as half the absolute sum of $m$ fair signs. Its mean is between $\sqrt{m}/(2\sqrt3)$ and $\sqrt{m}/2$, using the second and fourth moments $m,3m^2-2m$ of that sign sum and Hölder. Here $L=\sqrt{m}/2$. This example checks the incident variances and the placement of the square root.

For known incident energies $b_i^2=\sum_{e\ni i}\|A_e\|_F^2$, choosing independent inverse-probability weights $\zeta_i=\mathbf1_{\{i\text{ kept}\}}/q_i$ gives $p_i=1$. Cauchy–Schwarz gives $L^2\le\binom{n}{r-1}\sum_i b_i^2(1/q_i-1)$. For an expected sample count below the number of positive $b_i$, the last sum is minimized by $q_i=\min(1,\lambda b_i)$ on positive coordinates, with $\lambda$ chosen to exhaust the count. This follows by differentiation with the upper caps, and zero-energy variables can be dropped. Learning $b_i$ from an unknown input would itself cost observations.

## Priority and scope check

* The open sampling question following [Karpinski and Markó, Theorem 4.3](https://arxiv.org/pdf/1406.3514#page=27) concerns vertex samples for CSPs and ground-state energies. [Bei and Wu, Theorem 3, Corollaries 5.2 and A.5](https://arxiv.org/html/2611.03468v1#S5.SS3) already settle the fixed-arity, bounded-alphabet finite CSP sample exponent. Given this, sparsifying the induced instance to quartic many payoff-table queries is a short consequence. With $k=O(\varepsilon^{-2})$ examined variables and alphabet size $d$, estimate the average payoff of every assignment on $O(\varepsilon^{-2}(k\log d+1))$ uniform tuples by Hoeffding and a union bound over at most $d^k$ assignments. The cutoff bounds the deterministic scale factor after rescaling. Conversely, dummy variables in the construction of [Corollary A.5](https://arxiv.org/html/2611.03468v1#A1) let a table query be answered with at most one original edge query. These are fixed-parameter consequences. No claim about all graphon sampling models follows.
* Distinct model boundaries include [Garg, He and Papakonstantinou](https://arxiv.org/abs/2605.23104) on partition output or restricted memory and random queries for cost, [Huleihel](https://arxiv.org/abs/2607.17118) on nonadaptive planted subgraph detection, and [Menand, Waingarten and Woodruff, §1.4](https://arxiv.org/html/2612.02178v1#S1.SS4) on estimating the entire spectrum with Frobenius-scaled error. The latter explicitly distinguish their adaptive lower bound from the bounded-entry additive model. [Positive semidefiniteness of random submatrices, §3](https://arxiv.org/html/2611.25662v1#S3) adapts the Bender–Krauthgamer method to positive semidefinite matrices.
* I searched arXiv full text and general web results for the three November identifiers, adaptive MAX-CUT pair queries, distance to bipartiteness, dense CSP and graphon ground-state sampling, nonuniform retention and hindsight gain. The OpenAlex citing-work lookups for [He](https://api.openalex.org/works?filter=cites:W7225196400), [Bei and Wu](https://api.openalex.org/works?filter=cites:W7225178323) and [Bender and Krauthgamer](https://api.openalex.org/works?filter=cites:W7225190334) returned 0, 0 and 1 respectively on this check. The last was the positive semidefiniteness paper.
* DataCite's related-identifier searches for [He's DOI](https://api.datacite.org/dois?query=relatedIdentifiers.relatedIdentifier%3A%2210.48550%2FarXiv.2611.00682%22) and [Bei and Wu's DOI](https://api.datacite.org/dois?query=relatedIdentifiers.relatedIdentifier%3A%2210.48550%2FarXiv.2611.03468%22) returned zero. [Zenodo's identifier search](https://zenodo.org/api/records?q=%222611.00682%22) returned no hits, and a title search for MAX-CUT combined with adaptive or query complexity surfaced unrelated optimization work. The Semantic Scholar lookup was rate-limited. I found no later primary result establishing a quartic adaptive lower bound for the same scalar graph problem or settling the nonuniform question. Recent indexing is incomplete. Repeat both checks before any priority claim.
