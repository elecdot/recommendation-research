# Referee report on unequal retention

25 December 2026. I checked the [statements](statement.tex), [comparison](proof.tex), [pair construction](pairs.tex) and [sequential argument](adaptive.tex) against the [earlier derivation](../queries/referee-sampling.md) and the sources below.

**Verdict.** The independent upper bound, the pairwise lower bound with individual scores, and the sequential worst case hold with the stated constants. The strongest claim is the dependence on the weight laws and the prescribed interaction strengths. The minimax and ghost-sample method has a close Max-Cut predecessor. The endpoint comparison is already available for a larger class of dependent variables. I would cite both prominently. A small strengthening below gives one fixed pairwise example that works across all independent sampling designs with the same target means.

## Independent upper bound

Write $V$ for the scalar optimum and $b_i$ for the individual score vector. The following points matter for the proof.

1. For nonnegative $w$, separate affinity gives the same maximum on $Z_w=\prod_i w_i\operatorname{conv}K_i$. A zero weight collapses its block. The objective is continuous and bounded in magnitude by $\sum_i w_i\|b_i\|+\sum_e a_e\prod_{i\in e}w_i$. Independence and distinct indices make this integrable. The first-moment hypothesis concerns integrability. Computing $\mathcal L_r$ generally needs the laws beyond their means.
2. For fixed $y$, the derivative estimate bounds the difference against each $z$ by $\sup_u\langle y-z,b+B^*u\rangle$. Differentiating the monomial on $e$ once in each of its $r$ positions produces exactly the pairs $(J,i)$ with $J=e\setminus\{i\}$. Within each $J$ the remaining tensor is common, so summation precedes the norm. The domain of $u$ depends on $w,p$ alone. Both it and $Z_p$ are compact convex and the comparison is affine in each argument. [Sion, Corollary 3.3](https://msp.org/pjm/1958/8-1/pjm-v8-n1-p14-p.pdf#page=5) allows $\inf_z\sup_u=\sup_u\inf_z$. Maximizing in $y$ gives the difference of the two supports at the **same translated direction**. This calculation never interchanges extrema of the original multilinear objective.
3. The signed support comparison can be negative. Its absolute magnitude after taking the supremum is bounded by $\sum_i |w_i-p_i|(\|b_i\|+\sum_{J:i\notin J}a_{J\cup\{i\}}a_J(w,p))$. Integrability persists with the enlarged radii and ghost differences by disjointness of the indices. Parametrizing balls by scaled unit balls gives measurable maxima even at zero radii. Jensen replaces $p_i$ in the signed coefficients alone. Inserting random signs requires the enlarged radii and invariance in distribution, before conditioning on the realized lists.
4. [Maurer, Theorem 3](https://arxiv.org/pdf/1605.00251#page=3) tests increments. Thus $d_i h_i(b_i+T_i u)$ contracts against $d_iT_i u$ with the Gaussian factor $\sqrt{\pi/2}$, without any price for $b_i$. Compactness and continuity permit a countable dense set. The direct proof by averaging one sign at a time is also correct. The second moments taken here are Gaussian. No moment of order two of the weights has yet been used.
5. The enlarged radius uses only ghost pairs in $J$, the Euclidean norm only pairs outside. Their expectations factor. The norm costs at most twice the centered first-moment norm by the triangle inequality, or $\sqrt 2$ times its variance counterpart by Jensen. The factors therefore give $\sqrt{2\pi}(2^r-1)/r$ or $\sqrt\pi(2^r-1)/r$. In the grouped argument the random count $|J\cap U|$ and the restricted norm depend on disjoint group assignments. Conditional on weights the latter costs $1/\sqrt r$ by Jensen. Summing over $r$ groups gives the claimed alternative constants, including for directed distances by the directed triangle inequality.

The variance profile and Cauchy–Schwarz answer [Bei and Wu, §8, p. 32](https://arxiv.org/pdf/2611.03468#page=32). On the heterogeneous transversal example even their [refined Theorem 8](https://arxiv.org/pdf/2611.03468#page=17) loses order $h^{(r-1)/2}$. Indeed $\sum_i\operatorname{Var}(\zeta_i)\sum_{e\ni i}a_e^2=mN^{r-1}[1/4+(r-1)h^{-1}(1-h^{-1})]$ and the largest power term in their sum is $(\sum_i\mathbb E\zeta_i^2)^{(r-1)/2}$.

## Sharpness and the order of the choices

The two entries per pair have squared sum $a_{ij}^2$. Taking $b_i=(0,-\tfrac12\sum_{j\ne i}a_{ij}u_{ij}p_j)$ verifies the centering and the factor $1/(2\sqrt2)$. The row omits its own weight. The sign average is at least $1/\sqrt2$ times its Euclidean norm, giving $\mathcal L_2/4$ after averaging. The short parity proof appears in [De, Diakonikolas and Servedio, §3.1](https://arxiv.org/pdf/1207.2229#page=9). The classical constant is Szarek's, also proved in [Haagerup, Theorem 1.1](https://www.isibang.ac.in/~soumyashant/misc/collected-works-of-haagerup/1980s/1982_The_best_constants_in_the_Khintchine_inequality.pdf#page=3).

**A simultaneous witness.** Set every $u_{ij}=1$. For each row put $X_j=a_{ij}(\zeta_j-p_j)$ and take independent copies $X'_j$. Then
$$
2\mathbb E\left|\sum_jX_j\right|
\ge \mathbb E\left|\sum_j(X_j-X'_j)\right|
\ge \frac1{\sqrt2}\mathbb E\|X-X'\|_2
\ge \frac1{\sqrt2}\mathbb E\|X\|_2 .
$$
The middle step inserts independent signs by symmetry of independent differences. The last uses conditional Jensen. Thus this **one fixed instance** has gain at least $\mathcal L_2/8$ for every independent law with the given means. For any nonempty family of such designs, even the supremum over instances of the infimum over designs is at least $\inf_{\rm design}\mathcal L_2/8$. This applies if an independent design can use the payoffs when selecting its probabilities. The argument does not cover response-dependent sampling.

The individual scores matter. On a matching with no individual scores the optimum is a sum of fixed pair optima times their weight products. Its gain is always zero although $\mathcal L_2$ can be positive. Conversely, for individual scores alone the gain is zero while the expected absolute deviation can be arbitrarily large. These examples separate the claimed worst-case bias from a homogeneous lower bound and from an absolute-error bound.

## Evaluating the Bernoulli profile

The prefix proof works because $s_i=2\pi_i(1-\pi_i)\le1/2$. Here is also an exact minimization of the displayed surrogate and a constant comparison. For one face let $S$ be its original expected norm, $D_i$ independent Bernoulli of means $s_i$, $X_i=c_iD_i$, $R=\mathbb E\|X\|_2$, and $H$ the minimum in the manuscript. Symmetrization gives $S\le R\le 2S$. Writing $\sqrt v=\inf_{t>0}(t/2+v/(2t))$ gives
$$
H=\inf_{t>0}\left[\frac t2+\sum_i s_i\min\left(c_i,\frac{c_i^2}{2t}\right)\right].
$$
Hence evaluating every prefix in decreasing $c_i$ order gives the exact minimum, including an empty or a full prefix. For $R>0$, with $0/0=0$,
$$
R=\sum_i\mathbb E\frac{X_i^2}{\|X\|_2}
\ge\sum_i s_i\frac{c_i^2}{c_i+R}.
$$
For each nonzero term condition on $D_i=1$, bound the denominator by $c_i+\|X_{-i}\|_2$, and apply Jensen and independence. Taking $t=R$ uses $\min(c,c^2/(2R))\le 3c^2/(2(c+R))$. Thus $S\le R\le H\le2R\le4S$. For $R=0$ all quantities vanish. General two-part descriptions of these norms are classical. See [Montgomery-Smith, equation (1) and Theorem 1](https://arxiv.org/pdf/math/0106114#page=2) with $M=L^1$, $N=\ell_2$, including the discussion of Johnson and Schechtman.

## Sequential comparison

The completion potential proof holds under the specified conditional mean, including private randomization before selecting the next index. There is an exact prior. For every subset $T$, multiply the weights already revealed in $T$ by the target means of the remaining members of $T$. This is a martingale, so $\mathbb E\prod_{i\in T}\zeta_i=p_T$. Equivalently the centered variables form a multiplicative system, with all nonempty square-free mixed moments zero. [Karagulyan, Theorem 1.1 and Remark 1.1](https://arxiv.org/pdf/2212.05431#page=3) gives the endpoint comparison for such systems by taking $d=n$, $\mu_n=0$, and endpoints $-p_i,b_i^*-p_i$ after dropping deterministic coordinates. The paper explicitly uses separate convexity. For a globally nonnegative test function use the optimum minus the score of one fixed assignment, extending both by the same formulas to all real weights. For continuous separately convex functions on the box the result follows directly by replacing each coordinate by its affine chord. The interpolant dominates the function and is multiaffine, so its expectation equals the independent endpoint expectation. In particular, bounded variables with these mixed moments suffice without specifying an order.

For feedback-dependent inverse weights the fixed-assignment product identity is closely related to [Ahmed, Duffield, Neville and Kompella, Theorem 1(i)–(iv)](https://nesreenahmed.com/papers/ahmed-kdd14.pdf#page=3) on sequential graph edge sampling. The additional conclusion here is the size of the gain after reoptimization under deterministic caps. If the weights themselves must be endpoints, the mixed moments already determine the independent product law. Nontrivial adaptive choices arise for intermediate weights such as varying inverse probabilities.

**Why Hausdorff distance needs its own argument.** Take one varying weight $t$ of mean $1/8$ and cap one. Two other weights are one. Let the first two domains be $\{1\}$ and the third $\{-1,1\}$. Use pair coefficients $A_{13}=2$ and $A_{23}=-1$ in scalar spaces. The convexified image is $[-|2t-1|,|2t-1|]$. The distance to the mean image is $1/4$ at both endpoints. Taking $t=1/2$ with probability $1/4$ and zero otherwise gives expected distance $3/8$. This disproves endpoint domination for this distance even with a single random coordinate.

## Closest comparisons and limits of the search

- [Bender and Krauthgamer, Theorem 2.1](https://arxiv.org/pdf/2611.03205#page=7), [Lemmas 2.6–2.8](https://arxiv.org/pdf/2611.03205#page=10) and [equation (2.26)](https://arxiv.org/pdf/2611.03205#page=15) are particularly close. For $k$ iid vertex draws with law $q$, their absolute-error bound for Max-Cut has scale $k^{-1/2}\sum_v(\sum_u A_{uv}^2/q_u)^{1/2}$. This matches the variance expression for independent Poisson counts divided by $kq_u$, up to the fixed encoding of the payoff. Their actual multinomial counts are dependent. They already combine minimax matching, enlargement to a swap-invariant box, contraction and rowwise bounds. The general face argument, first-moment profile, free translations and matching pair construction are the differences to defend.
- [Rudelson and Vershynin, Theorem 1.5](https://public.websites.umich.edu/rudelson/papers/rv-random-submatrices-JACM.pdf#page=4) already give a sum of column and row lengths times $p^{3/2}$ under uniform restriction, with a constant multiplying the whole cut-norm estimate. [Alon and Naor](https://web.math.princeton.edu/~naor/homepage%20files/cutnorm.pdf#page=1) give a multiplicative approximation by Grothendieck's inequality. Such constant losses on the baseline cannot simply be subtracted to obtain a small additive gain. Mixed row norms also occur in [Pellegrino, Theorem 2.1](https://arxiv.org/pdf/1501.00965#page=3) for deterministic multilinear forms.

I checked these primary sources and searched for follow-ups by title and preprint identifiers, random submatrix norms, nonuniform vertex sampling, separately convex comparisons, multiplicative systems and adaptive product estimates. I found no previous statement of the full first-moment pair characterization in those searches. Indexing of recent preprints and terminology in adjacent fields remain limitations.
