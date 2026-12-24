# Referee report on sampling a dense tensor

25 December 2026. I checked the proposed support-function argument described in the commission, with a sample-dependent norm on all one-variable slices. The proposed extension to nonuniform weights below arose during this review and needs separate scrutiny.

**Verdict.** The proof works with the qualifications below. A directly overlapping paper changes the contribution. [Bei and Wu, Theorem 3 and Corollary A.5](https://arxiv.org/pdf/2611.03468#page=6) already give the optimal inverse-square vertex count for bounded dense Max-$r$CSP at every fixed arity and alphabet. Subsampling constraints after sampling vertices is elementary once their result is available. Their §§3–4 also use support functions, contraction and tensor projections. I would lead with the simultaneous feasible sets if needed for the application, and investigate the following answer to their explicit [nonuniform retention question, p. 32](https://arxiv.org/pdf/2611.03468#page=32).

## An extension from this review

Use [Bei and Wu's model, pp. 3–4](https://arxiv.org/pdf/2611.03468#page=3). The local sets $K_i$ are nonempty compact subsets of Euclidean unit balls in $E_i$. For each $r$-set $e$ of **distinct** indices let $A_e$ be a multilinear map on the corresponding spaces, with coefficients in a finite-dimensional Euclidean space $F$. Set
$$
 f(y)=\sum_{|e|=r} A_e(y_e),\qquad
 Z_w=\prod_i w_i\operatorname{conv}(K_i),\qquad
 M(w)=f(Z_w).
$$
Take independent nonnegative weights $\zeta_i$ with means $p_i$ and finite variances $\sigma_i^2$. Write $p_J=\prod_{j\in J}p_j$ and
$$
 L=\sum_{|J|=r-1} p_J
 \left(\sum_{i\notin J}\sigma_i^2\|A_{J\cup\{i\}}\|_F^2\right)^{1/2}.
$$
The norm on coefficients here is Frobenius, counting all input and output entries. Let $d_+(U,V)=\max_{u\in U}\min_{v\in V}\|u-v\|_2$. My bound in each direction is
$$
 \mathbb E d_+(M(\zeta),M(p))\le 2\frac{2^r-1}{r} L.
 \tag{1}
$$
It applies with the arguments exchanged. Thus the expected Hausdorff distance costs at most twice the right side. For scalar optima one direction suffices. Multiaffinity makes the maximum over each $Z_w$ equal to the original maximum by replacing local convex combinations successively. Independence gives the lower bound zero on their expected difference. Hence
$$
 0\le \mathbb E\operatorname{Val}_A(\zeta)-\operatorname{Val}_A(p)
 \le 2\frac{2^r-1}{r} L
 \le 2\frac{2^r-1}{r}
 \sqrt{\frac{r}{(r-1)!}}\,
 \|A\|_F\left(\sum_i p_i^2\right)^{(r-1)/2}\max_i\sigma_i .
 \tag{2}
$$
The last step is Cauchy–Schwarz. Each $e$ occurs $r$ times and $(r-1)!\sum_J p_J^2\le(\sum_i p_i^2)^{r-1}$. For Bernoulli weights this gives precisely the form asked for on p. 32 and retains incident coefficient information in $L$. It also handles non-Bernoulli weights. The set assertion concerns the actual image of the product of local convex hulls. For discrete vector-valued optima a further rounding step can be necessary.

### Proof

For a face $J$ of size $r-1$, let $B_{Ji}$ denote the flattening of $A_{J\cup\{i\}}$ from $E_i$ to $F\otimes\bigotimes_{j\in J}E_j$ if $i\notin J$, and zero otherwise. Use the same increasing order on $J$ for every $i$. Write $(By)_J=\sum_iB_{Ji}y_i$. Integration of the derivative along the line from $z\in Z_p$ to $y\in Z_\zeta$ gives
$$
 \|f(y)-f(z)\|_2\le \sum_J a_J\|(B(y-z))_J\|_2,\qquad
 a_J=\int_0^1\prod_{j\in J}((1-t)p_j+t\zeta_j)\,dt.
$$
Indeed, after holding $J$ fixed every differentiated variable is contracted with the same tensor of the other variables. Each derivative term occurs exactly once. This common tensor is essential to cancellation.

The images $BZ_\zeta,BZ_p$ are compact convex. The right side defines a weighted sum of block norms, with weight-zero blocks discarded. Directed distance of the images in this seminorm equals the supremum of their support difference over $\|u_J\|_2\le a_J$. This follows by testing the inclusion of one projected set in the other plus the norm ball in every linear direction. Thus the left side of (1) is bounded by
$$
 \mathbb E\sup_{\|u_J\|\le a_J}
 \sum_i(\zeta_i-p_i)h_{K_i}\left(\sum_J B_{Ji}^* u_J\right).
$$
A ghost $\zeta'$ can replace $p$ **in the difference only**, by Jensen conditional on $\zeta$. Next increase each radius to $b_J$ given by the integral defining $a_J$ with $\max(\zeta_j,\zeta'_j)$ replacing $\zeta_j$. Now independent swaps of all ghost pairs leave the feasible directions invariant. Put $d_i=\zeta_i-\zeta_i'$. Conditional on the drawn pairs, insert independent signs $\epsilon_i$ in front of $d_i$ and average over them. This preserves the unconditional expectation after enlargement.

Each $h_{K_i}$ is 1-Lipschitz. Apply [Maurer, Theorem 3](https://arxiv.org/pdf/1605.00251#page=3) to $\psi_i(u)=d_i h_{K_i}(\sum_J B_{Ji}^*u_J)$ and $\phi_i(u)=d_i\sum_J B_{Ji}^*u_J$ on a countable dense parametrization of the product of balls. For independent sign vectors $\eta_i$ in the local coordinate spaces, the conditional upper bound is
$$
 \sqrt{2}\,\mathbb E_\eta\sum_J b_J\left\|\sum_i d_i B_{Ji}\eta_i\right\|_2
 \le \sqrt{2}\sum_J b_J
 \left(\sum_{i\notin J}d_i^2\|A_{J\cup\{i\}}\|_F^2\right)^{1/2}.
$$
The first expression comes from linear maximization separately over each block, the second from the second moments of the signs. The radius $b_J$ uses only ghost pairs **in** $J$, the root only pairs **outside** $J$. Hence their expectations factor. Independence across $j$ and $\mathbb E\max(\zeta_j,\zeta'_j)\le2p_j$ give $\mathbb E b_J\le p_J\int_0^1(1+t)^{r-1}dt$. Finally $\mathbb E d_i^2=2\sigma_i^2$. Reversing the direction negates every summand before sign symmetrization, which leaves the same bound. This proves (1).

### Optional dependence on the arity

Assign each vertex independently and uniformly to one of $r$ groups. Replace $p_i$ by $\zeta_i$ one group at a time, telescoping directed distances. In a step for group $G$, condition on the grouping and the weights outside $G$. These outside coordinates are fixed, so the proof uses the same fixed values inside their factors of $b_J$. Averaging over the outside weights restores their means. The resulting bound for each $J$ in this step is
$$
 2p_J \left[\int_0^1 (1+t)^{|J\cap G|}dt\right]
 \left(\sum_{i\in G\setminus J}\sigma_i^2\|A_{J\cup\{i\}}\|_F^2\right)^{1/2}.
$$
The bracket and the root refer to disjoint random group assignments. The expected bracket is $\int_0^1(1+t/r)^{r-1}dt=(1+1/r)^r-1\le e-1$. Jensen bounds the expected root by the original root divided by $\sqrt r$. Summing all steps replaces $2(2^r-1)/r$ by $2(e-1)\sqrt r$ when useful. For unstructured label tables the coefficient norm can still grow exponentially in $r$. This does not settle the separate large-alphabet question.

### A heterogeneous family attaining the scale in (2)

Fix $r\ge2$. Let $I$ have even size $m$, let $D_1,\ldots,D_{r-1}$ each have size $N=m h^2$, and let these groups be disjoint. Take integer $h\ge 2$, retention probability $1/2$ on $I$ and $1/h$ on the other groups. Only members of $D_1$ can choose between $-1$ and $+1$. Every other local domain is $\{1\}$. The coefficient on a transversal containing $i\in I$ is $s_i\in\{-1,1\}$ with $\sum_{i\in I}s_i=0$. Other coefficients vanish.

The optimum at the mean weights is zero. In a realization it is $|\sum_{i\in I}s_i\zeta_i|\prod_k\sum_{j\in D_k}\zeta_j$ since the first group of decisions can align with the sign of the common sum. Its expectation has order $\sqrt m(mh)^{r-1}$ by independence and the absolute first moment of a Rademacher sum. In detail, twice the signed sum is distributed as a sum of $m$ independent signs. Its second moment is $m$ and fourth moment at most $3m^2$, so interpolation of the first and fourth moments gives the required $\Omega(\sqrt m)$.

Here $\|A\|_F^2=mN^{r-1}$, $\sum_i p_i^2=(r-1+1/4)m$ and $\max_i\sigma_i=1/2$. Formula (2) has the correct order up to an arity-dependent constant. The bound in Bei and Wu's Theorem 1 uses $\sum_i\mathbb E\zeta_i^2=m/2+(r-1)mh$ instead and costs a factor of order $h^{(r-1)/2}$ more on this family.

## Audit of the proposed finite-sample proof

Take $d$ fixed payoff coordinates, $q$ labels, arity $r$, entries bounded in absolute value by one, and ordered tuples normalized by the $r$th power of the number of observations. Missing tuples have payoff zero. The label is a single choice per vertex used in all roles. With a vertex law $\mu$ and a fractional assignment $x$ let
$$
 T_\ell(\mu,x)=\sum_{\mathbf a\in[q]^r}\int
 A_{\ell,\mathbf a}(i_1,\ldots,i_r)\prod_{t=1}^r x_{a_t}(i_t)\,d\mu^{\otimes r}.
$$
Keep label proportions as additional coordinates. For a sample of $s$ vertices with empirical law $\lambda$ and population law $P$, put $R=P+\lambda$. In the feature vector $\Phi(i)$ put one constant, and all slices of $A_{\ell,\mathbf a}$ at $i$ for every position. Measure slices in $L^2(R^{\otimes(r-1)})$, keeping the constant Euclidean. Write
$$
 K(\mu)=\{\mathbb E_\mu x(i)\otimes\Phi(i)\},\qquad
 \delta=d_H(K(P),K(\lambda)),\qquad
 B^2=1+drq^r3^{r-1}.
$$
The set in braces ranges over all vertex-wise simplex vectors. Both sets use the **same** norm and are compact convex. In this finite case all suprema are measurable. The distance equals $\sup_{\|v\|\le1}|(P-\lambda)g_v|$ with $g_v(i)=\max_a\langle v_a,\Phi(i)\rangle$.

1. **Ghost step.** Conditional on the sample, use Jensen to put $\lambda'$ in place of $P$ only in the signed average. The original directions are still feasible for the enlarged class based on $R'=P+\lambda+\lambda'$ in the following precise sense. Multiply each slice of $v$ by $dR^{\otimes(r-1)}/d(R')^{\otimes(r-1)}$ and leave the constant unchanged. All resulting inner products agree pointwise and the norm cannot increase because the density lies in $[0,1]$. Preserving those score functions justifies the enlargement. Now $\|\Phi(i)\|\le B$ and the new class is invariant under pair swaps.
2. **Fixed sample size without replacement.** For iid draws flip each ghost pair independently. For a uniform $s$-subset use an independent uniform $s$-subset as ghost. Conditional on the intersection and union the remaining $2k$ vertices split uniformly into two equal parts. Generate that split by a uniform perfect matching followed by independent orientations of its pairs. Only the $k$ pairs contribute. Conditional on the matching the enlarged norm does not depend on orientations. Directly swapping fixed list positions across two samples without replacement can create duplicates and is invalid.
3. **Contraction.** Split the paired Rademacher sum into its two lists. For one list, Maurer's inequality and squared-norm expansion give the one-sided bound $\sqrt{2qk}\,B$ before division by $s$. The absolute value costs at most a factor of two since zero is feasible and the signs are symmetric. Thus
$$
 \mathbb E\delta \le 4\sqrt{2q}\,B\,\frac{\sqrt{\mathbb E k}}s,\qquad
 \mathbb E k=s(1-s/n)
$$
for uniform subsets of $n$ vertices. For iid draws use $k=s$. No interpolation over sample sizes is needed.
4. **Telescope.** Match points in the two feature sets within $\delta$. In slot $t$ the changed marginal integrated against a slice is precisely that block of the feature difference for label $a_t$. Its multiplier relative to $R^{\otimes(r-1)}$ is a product of other label probabilities and densities $dP/dR$ or $d\lambda/dR$. For each fixed $t$ the sum over $\mathbf a$ of the squared $L^2$ norms of these multipliers is at most $q$. The free label $a_t$ accounts for $q$, while in every other coordinate the squared label probabilities sum to at most one and the integrated squared density is at most one. Cauchy–Schwarz across all slots and labels therefore bounds each payoff difference by $\sqrt{rq}\,\delta$. The label proportions differ in $\ell_1$ by at most $\sqrt q\,\delta$. A single match works for every payoff. Comparing the support functions of the final payoff sets directly would generally recover only their convex hulls.
5. **Integrality.** On a target of $m$ observations, independently draw a label per observation from its fractional law. The expected squared displacement in the feature space is at most $B^2/m$ by independence. Hence a deterministic rounding exists with displacement $\le B/\sqrt m$ for every fractional point, sufficient for the stated order without a union bound. Repeated iid observations are separate copies when optimizing the sample. Conditional averaging of their one-hot vectors over copies of the same vertex gives the above formula exactly for all ordered tuples. For constraints on distinct positions only, setting diagonal payoffs to zero or omitting the collisions costs at most $O_r(1/m)$ at this normalization.
6. **Quotas.** For any two integer count vectors at the two sizes whose normalized targets differ by $\alpha$ in $\ell_1$, repair a target mass mismatch $\rho$ by recoloring $m\rho/2$ vertices. After matching and independent rounding, $\rho\le\alpha+\sqrt q(\delta+B/\sqrt m)$ for a good realization. A proportion at most $r\rho/2$ of ordered tuples is affected. Each payoff changes by at most $r\rho$. This handles prescribed unrestricted label counts, including zeros. It uses the ability to move every vertex to every label. Arbitrary side constraints, forbidden moves, or a threshold with no slack on another payoff need independent arguments.

### Recovering the finite-population correction for integral sets

A simultaneous variant of [Karpinski and Markó's Lemma 5.3](https://arxiv.org/pdf/1406.3514#page=47) improves the rounding loss to $O_{r,q,d}(1/m)$. First repair fractional masses exactly to the target by transporting mass between excess and deficient labels at total average $\ell_1$ cost $\rho$, changing each payoff by at most $r\rho$. If there are at least $b=q+d+1$ fractional rows, pick $b$ of them. In each choose one direction shifting mass between two positive entries. Choose a nonzero linear combination with all $q$ mass derivatives and all $d$ payoff derivatives zero. Move to an endpoint of the feasible interval. No zero becomes positive and some positive entry vanishes.

For the actual step $\Delta$, $\sum_i\|\Delta_i\|_1\le 2b$. Expanding the multilinear form in its slots, all linear terms cancel, and terms of degree at least two cost at most $\sum_{j=2}^r\binom rj(2b/m)^j=O_{r,q,d}(m^{-2})$ per payoff. At most $mq$ steps occur. The remaining fewer than $b$ rows have integer total deficits by label and can be assigned arbitrarily to fill them for $O_{r,q,d}(1/m)$ additional error. For free masses choose a nearest feasible rounded count first.

Consequently, for $1\le s<n$ the expected Hausdorff discrepancy in the maximum norm is
$$
 O_{r,q,d}\!\left(\sqrt{1/s-1/n}\right)
$$
for integral payoff sets with label proportions, and simultaneously for all quotas rounded from common proportions within $O_q(1/m)$ at each size. Indeed $1/s\le\sqrt{2(1/s-1/n)}$. At $s=n$ use the identical assignment and identical quotas. This rate is sharp over bounded ordered tensors even for payoffs independent of the labels. Take a payoff equal to a sign attached to the first argument. Averaging independent uniform signs gives expected absolute sample-mean discrepancy at least $\sqrt{(1/s-1/n)/3}$ by the same fourth-moment calculation as above. Some deterministic sign table attains at least this expectation over the sample.

For upper tails apply bounded differences to the **final** Hausdorff error or its supremum over count targets. Replacing one selected vertex with one outside changes it by at most $2r/s$ by matching the label at that position. Reveal the smaller of the sample and its complement without replacement and couple completions for two possible next vertices by a transposition. The Doob increment has conditional range length at most $2r/s$. The upper tail above its mean by $t$ is at most $\exp[-s^2t^2/(2r^2\min(s,n-s))]$ for $s<n$.

## Query count and relation to earlier work

For fixed $r,q,d$, sample $s=\min\{n,\lceil C\varepsilon^{-2}\rceil\}$ distinct vertices. Next draw $M$ independent uniform ordered tuples of positions in that sample, querying the corresponding bounded payoff tables. Include zero entries for missing constraints. Conditional on the sampled vertices, Hoeffding and a union bound over assignments and outputs give
$$
 \Pr\!\left[\max_{\ell,x\ {\rm integral}}
 |\widehat T_\ell(x)-T_\ell(\lambda,x)|>u\mid S\right]
 \le 2d q^s\exp(-Mu^2/2).
$$
Taking $u$ proportional to $\varepsilon$ costs $O_{r,q,d}(\varepsilon^{-4})$ nonadaptive table queries at constant success probability. If $n$ is small, read all vertices but still subsample tuples when cheaper. A table can cost $q^r$ times as much in an entry oracle. Arbitrarily high multiplicities per tuple, normalization by a vanishing number of present edges, and constructing a full assignment are outside this guarantee. Optimizing the sampled instance can still take exponential time in $s$.

**Scalar prior.** [Alon, Fernandez de la Vega, Kannan and Karpinski, JCSS 2003, Theorem 1](https://www.sciencedirect.com/science/article/pii/S0022000003000084) gave $O_r(\varepsilon^{-4}\log(1/\varepsilon))$ sampled vertices for Boolean Max-$r$CSP. The [earlier draft, Theorem 1](https://web.math.princeton.edu/~nalon/PDFS/adkk8.pdf#page=3) has a different exponent. [He, v2, Theorems 1.1–1.4](https://arxiv.org/pdf/2611.00682#page=3) and [Appendix A](https://arxiv.org/pdf/2611.00682#page=42) give quartic nonadaptive queries for MaxCut and Max-2CSP, a matching nonadaptive lower bound and a cubic adaptive lower bound. [Bei and Wu, Theorems 3–4](https://arxiv.org/pdf/2611.03468#page=6) handle all fixed arities for vertex sampling and independently obtain the nonadaptive MaxCut order. Their narrower adaptive lower-bound statement is superseded by He's. [Bernasconi et al., Theorem 3.3](https://arxiv.org/pdf/2608.00203#page=3) study growing arity and alphabet, with an expected-optimum bound polynomial in arity and polylogarithmic in alphabet. Fixed-parameter constants matter for that comparison.

**How little is needed for general scalar queries.** [Bei and Wu, Theorem 3](https://arxiv.org/pdf/2611.03468#page=6) uses independent retention and rescales by the expected number $s$ of sampled vertices to power $r$. It guarantees size at most $4s$ on its success event. To apply the tuple bound above, abort when larger and multiply the empirical mean on the sampled set by $(|S|/s)^r$, accounting also for the fixed conversion factor between ordered tuples and unordered sets. This factor is bounded for fixed $r$. Use constant independent repetitions and a median to leave room for the tuple approximation error. The [dummy-variable reduction in their Corollary A.5](https://arxiv.org/pdf/2611.03468#page=35) preserves the number of oracle queries up to constants too. Hence the general scalar nonadaptive quartic order follows readily from existing results, even though Theorem 3 itself is stated in vertices. Any new adaptive lower bound needs independent justification.

**Sets and quotas.** [Borgs, Chayes, Lovász, Sós and Vesztergombi, Definition 2.5, Theorem 2.14 and Lemma 4.5](https://annals.math.princeton.edu/wp-content/uploads/annals-v176-n1-p02-p.pdf#page=9) treat Hausdorff convergence of graph quotients and transfer to prescribed masses. Their weighted quotient metric tracks block masses. Uniform recovery of densities conditional on arbitrarily small nonempty classes would require more. [Shapira and Stagni, Theorem 1.5](https://www.math.tau.ac.il/~asafico/test-partition.pdf#page=4) already match every equipartition and all block densities in both directions from a polynomial-sized graph sample. Calling the two-way comparison new would be misleading. [Karpinski and Markó, Theorems 4.4 and 5.4](https://arxiv.org/pdf/1406.3514#page=27) bound scalar generalized ground-state energy errors with and without prescribed masses, using order $\varepsilon^{-4}\log(1/\varepsilon)$ vertices at fixed $r,q$ for the stated failure probability $\varepsilon$. Our inverse-square order here is for constant failure probability. To compare at failure probability $\varepsilon$, use $O_{r,q,d}(\varepsilon^{-2}\log(1/\varepsilon))$ vertices with the tail bound above.

**Extension to their graphon setting.** For bounded measurable kernels of singleton latent variables, approximate all payoff entries on one finite measurable product partition to arbitrarily small total $L^1$ error. Each fractional population assignment on a step kernel is represented exactly by its cell averages, preserving quotas. Apply the iid proof to this finite law, retaining fractional population points. Uniform errors for replacing the population kernels by the approximations are bounded by the sum of entrywise $L^1$ errors. In the sample, use the same bound in expectation on tuples of distinct positions, and add $O_r(1/s)$ for collisions. Let the approximation error tend to zero. Closures of attainable population sets suffice. This avoids using population $L^2$ equivalence classes at randomly selected points.

If independent seeds are indexed also by larger subsets of sampled vertices, first average over those seeds conditional on the singleton seeds, as in [Karpinski and Markó, equations (4.4)–(4.5)](https://arxiv.org/pdf/1406.3514#page=28). Each seed of order $j\ge2$ affects $O_r(s^{r-j})$ ordered tuples, so for any fixed assignment the sum of squared sensitivities is $O_r(s^{-2})$. Bounded differences and a union bound over $d q^s$ choices give error $O_{r,q,d}(1/\sqrt{s})$ in expectation uniformly over integral sample assignments. This also transfers the whole attainable set. No common global latent random variable is allowed unless one conditions on it throughout.

**Search limit.** I checked the primary sources above and searched for dense CSP subsampling, graph quotient sampling, partition testing, hindsight gain, nonuniform retention, and follow-ups citing arXiv:2611.00682 or arXiv:2611.03468. I did not find a separate proof of the nonuniform bound in that search. These are recent preprints and indexing can lag. Prior work could appear under terminology outside those searches.
