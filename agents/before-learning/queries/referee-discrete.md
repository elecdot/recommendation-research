# Referee report on the binary prior

25 December 2026. I found no blocking gap in [the binary argument](discrete.md), including its optional proof of the small-Hessian implication. I recommend the shorter transfer below. It gives an exponential exceptional probability also under each fixed planted labeling and avoids stopping the posterior martingale. The argument in the draft with the stop flag also works.

I checked the following uncommitted files at base `a88fcf1`. Prefixes are SHA-256.

| File | Prefix |
| --- | --- |
| `discrete.md` | `318eb7e580b7` |
| `experiment.tex` | `ffa96a4d2a58` |
| `noise.tex` | `7c3f52b2620e` |
| `posterior.tex` | `721e73f85a28` |
| `transcript.tex` | `1a159db4a00a` |
| `graphs.tex` | `068a800a6c21` |
| `split.tex` | `fa9f2aa74ac4` |

## Statement and comparison to the source

For every fixed $a>0$ there are $q_0(a),c_a,C_a>0$ that work simultaneously for all $q\ge q_0(a)$, $0\le\beta\sqrt q\le a$, deterministic caps $B\le c_a q^2$ on distinct pairs and all adaptive strategies. With an independent tape included, the divergence in nats obeys
$$
D(P_1^T\Vert P_0^T)\le C_a B\beta^4.
$$
Fix the tape, cache repeats, pad after stopping, and average the resulting uniform conditional KL bound. Omitting the tape can only decrease divergence. The cap matters. Expected-budget testing lower bounds follow separately by truncation.

In [He v2, Definition 5.1, equation (35) and Lemma 5.2](https://arxiv.org/pdf/2611.00682#page=28), $n$ is the vertex count, the independent signs need no balancing, and an edge has sign $-1$. Thus $Y=1-2A$ and $\beta=\rho=40\varepsilon$ give exactly the present two laws. His query count $q$ is our $B$. The predictable-index step appears in [Lemma 7.5, equations (48)–(49)](https://arxiv.org/pdf/2611.00682#page=37). [Remark 7.6](https://arxiv.org/pdf/2611.00682#page=39) identifies the loss from bounding correlations of arbitrary posteriors by entropy. Controlling quadratic variance at the accessible prefixes overcomes that specific obstruction.

At $q=\lceil\varepsilon^{-2}\rceil$ one has $\beta\sqrt q\le40\sqrt{1+\varepsilon^2}\le41$ throughout He's range $0<\varepsilon\le1/160$. For sufficiently small $\varepsilon$, an estimator successful with probability $2/3$ on every graph gives a test with TV at least $1/3-0.024$ by the two failure probabilities in his Lemma 5.2 and the separation $>2\varepsilon q^2$. Pinsker then forces $\Omega(\varepsilon^{-4})$ queries. This direct comparison extends to $q$ between $\lceil\varepsilon^{-2}\rceil$ and $K\varepsilon^{-2}$ for each fixed $K$. [He's Theorem 7.1](https://arxiv.org/pdf/2611.00682#page=32) states a cubic lower bound for **every** larger size. For unbounded $\varepsilon\sqrt q$ the quartic worst-case claim needs a reduction such as [the paired graph](graphs.tex). Its replicated signs have a different distribution from He's original independent conditional edges on that larger graph.

In the paired graph the planted excess mean is exactly $\sum_i\binom{h_i}{2}+\beta(l^2-\sum_i h_i^2)/2$. The [table reduction](split.tex) uses $2q$ latent vertices, with planted gain $\beta/2$ in conditional expectation and $\beta=a/\sqrt{2q}$. Both reductions retain the stated variance upper bounds. The continuous prior in [experiment.tex](experiment.tex) and its curvature proof in [posterior.tex](posterior.tex) are logically separate. If integrating the binary argument, update the two statements reserving the binary case in `experiment.tex` and `related.tex`. The diagonal cancellation here comes from multilinearity on the cube.

## A shorter transfer to planted paths

Let $\mathcal B$ be the event that at least one of the two required [noise estimates](noise.tex) fails anywhere along the actual query path. The union bound gives $P_0(\mathcal B)\le e^{-cq}$ for sufficiently large $q$, with $c=c(a)>0$ obtained before the budget constant is chosen. Fix any labeling $\sigma$. The likelihood ratio of the planted prefix conditional on this labeling relative to its null law is
$$
L_t^\sigma=\prod_{s\le t\ \mathrm{fresh}}
  (1+\beta Y_s\sigma_{i_s}\sigma_{j_s}).
$$
Each next factor has conditional second moment $1+\beta^2$ on a request, and one on a dummy. This only uses predictability and the fresh fair sign. Consequently
$$
\mathbb E_0[(L_B^\sigma)^2]\le(1+\beta^2)^B,\qquad
P_1(\mathcal B\mid\sigma)
 =\mathbb E_0[L_B^\sigma\mathbf 1_{\mathcal B}]
 \le \exp\{(B\beta^2-cq)/2\}\le e^{-cq/4}
$$
after also taking $c_a\le c/(2a^2)$. This uses Cauchy–Schwarz. The same estimate holds for the mixture and is uniform down to $\beta=0$.

Use the original filtration throughout. For $A_t=\mathbb E_1[\sigma\sigma^\top\mid\mathcal F_t]$ the update in [transcript.tex](transcript.tex) gives $\|\Delta A_t\|_F\le C_a\beta$ whenever the preceding prefix satisfies the estimates. At every prefix each entry of $\Delta A_t$ has magnitude at most $2\beta$ by scalar Cauchy–Schwarz and the denominator $1-\beta\ge1/2$. Therefore
$$
\mathbb E_1\|\Delta A_t\|_F^2
 \le C_a\beta^2+4q^2\beta^2 P_1(\mathcal B)
 \le C'_a\beta^2 .
$$
This is a pointwise bound split by prefix quality and averaged afterwards. Conditioning the posterior on future survival would change the update. Orthogonality gives $\mathbb E_1\|A_B-I\|_F^2\le C'_a B\beta^2$. Conditional Jensen for a predictable fresh pair charges its squared correlation to the corresponding terminal entry. Each unordered pair is charged at most once, and summing the distinct off-diagonal entries costs half the squared Frobenius norm. Multiplying by $\beta^2$ gives the desired KL by the chain rule. No division by $\beta$ occurs.

I also checked the draft's alternative stop-flag calculation. A violation is detectable from the answers and the tape, including the answer triggering it. The predecessor of that answer is good. Common support handles $p_0=0$. In the case $2\beta q>b_0$ we have $e^{-cq/2}=O_a(\beta^2)$ and $B\beta^4/q\le c_a a^2\beta^2$. These are exactly the two terms in the upper bound for $p_1$. The smaller-$\beta$ case uses $\|J\|\le2\beta q$ directly. The bound $O_a(1/q)$ from the continuous manuscript alone would lose the claimed uniformity as $\beta\sqrt q\to0$.

## Stress tests of the posterior proof

**Adaptive support.** The probability statement in `noise.tex` is for each strategy with common constants. A simultaneous event over every strategy on one realization of a full matrix would be much stronger. The squared coefficient bound $2\gamma/\lambda$ for a light support and a flat vector is used inside the time-uniform crossing event, over deterministic nets for every candidate support. This permits the random choice of $H,R$ at the prefix. The maximum-coordinate proof also survives shared edges. The two stopped contributions at edge $ij$ have squared sum after addition at most $2r_i^2x_j^2+2r_j^2x_i^2$. Their live indicators are determined before reading the edge. Rounding down and union bounding gives $\sum_i(Z_i^*)^2\le C_0q$ outside an exponentially rare event for each fixed vector. In the square process the terms $x_i^2+x_j^2$ cancel the predictable degree increment. The remaining squared coefficients sum to at most $8\sum_i(Z_i^*)^2$. This random upper bound is used to control failure of the deterministic crossing budget $8C_0q$. Sparse nets cost $\exp(O(s\log(e/s)q))$, absorbed by choosing the cutoff small enough. The two applications of the noise lemma can use different cutoffs.

**Multilinear Hessian.** The relevant result is [Anari, Jain, Koehler, Pham and Vuong, Section 4 and Theorem 33(1)](https://arxiv.org/pdf/2307.10466v1#page=15). Full support holds at every finite $g$. For $m$ coordinates their [uniform random-coordinate resampling kernel](https://arxiv.org/pdf/2307.10466v1#page=2) is $P=m^{-1}\sum_i P_i$ where $P_i$ is orthogonal conditional expectation given all the other coordinates. Thus
$$
\langle f,(I-P)f\rangle=m^{-1}\mathcal E_\pi(f).
$$
The gap lower bound $1/[m(1+B_* b)]$ for $b\le A_*$ gives $\operatorname{Var} f\le(1+B_* b)\mathcal E_\pi(f)$. Here $A_*,B_*$ denote the absolute constants of [the theorem](https://arxiv.org/pdf/2307.10466v1#page=16). The hypothesis uses the operator norm of the multilinear Hessian at cube vertices, including the zero diagonal. No field bound or low polynomial degree is needed. An empty $H$ needs no use of this theorem.

In (4) the two uniform integrals supply exactly the factor $1/4$ in the mixed difference. The signed $Q_{ij}Q_{kj}$ factor survives negative entries. Since $\|b'''\|_\infty,\|b^{(4)}\|_\infty\le2$ for $b(t)=\log\cosh t$, one can take
$$
\|E\|\le 32La^2\sqrt\kappa+256a^4\kappa.
$$
For the linear error use $\|Q^{\circ2}\|_F\le4a^2\sqrt\kappa$, the transpose and a factor two for deleting the diagonal. The Taylor remainder per entry is bounded by $8\sum_j |Q_{ij}Q_{kj}|(Q_{ij}^2+Q_{kj}^2)\le256a^4/q$. Bounding the linear error entrywise would lose a power of $\sqrt q$. The large-field set may depend on $x,g$ since the uniform sparse bound applies on $H\cup T$. In particular $Q_{:,T}$ is a rectangular compression of that principal block. The diagonal subtraction in (1) follows exactly by subtracting $A^2$ from the $HH$ block of $J^2$. This verifies (5).

**Optional two-site proof.** The small-Hessian implication can also be made independent of the external gap theorem. With the draft's notation, full support gives a four-dimensional conditional function space. The two ranges of $I-P_i$ and $I-P_j$ share the line orthogonal to $1,x_i,x_j$. The remaining unit residuals have inner product $-\rho$ by affine regression on the binary neighbor. This gives the displayed identity for $E[r_i r_j]$. Writing $u=4t$ and $d=p_{+-}+p_{-+}$ yields
$$
h=\frac{e^u-1}{4(1+d(e^u-1))}.
$$
Indeed $\det\Sigma$ equals 16 times the sum of triple products and the odds ratio equals $e^u$. For $|u|\le1$ the denominator after removing 4 is at least $e^{-1}$, so $|h|\le e^2|t|$ and $|h-t|\le6e^2t^2$ by Taylor's theorem. Using $|\rho|=|h|\sqrt{E v_i E v_j}\le|h|$ and $E z_i^2\le E r_i^2$ conditionally gives
$$
E[r_i r_j]\ge -t E[z_i z_j]-7e^2t^2\sqrt{E r_i^2 E r_j^2}.
$$
The mixed difference $t$ is independent of the values of these two spins given the others. Apply the arithmetic mean bound to the last factor before averaging. Summing ordered pairs costs at most $7e^2 b^2\mathcal E_\pi(f)$ because the squared row norms are at most $b^2$. The signed main term costs at most $b\mathcal E_\pi(f)$ pointwise in the Hessian bound followed by expectation. Hence $b_0=1/16$, $C_0=2$ suffice by the spectral argument. These numerical constants come from this direct calculation.

**Lifting to all spins.** I checked potential losses proportional to $|H|$ in (7)–(8). For $|\Delta|\le1$,
$$
|\sinh(\Delta)\operatorname{sech}(u+\Delta)-\Delta\operatorname{sech}(u)|\le2\Delta^2
$$
uniformly in $u$. This follows by the Lipschitz bound for $\operatorname{sech}$ and the Taylor remainder for $\sinh$. For $q\ge16a^2$, $\|D\|\le 2L+32a^2$ since $\kappa\le1$. Products of the standardized independent $Z_j$ over different subsets are orthonormal even for highly biased marginals. Expanding the Hadamard powers by ordered tuples gives every distinct-index outer product once after division by $m!$. Repeated-index outer products are positive semidefinite. Compression of the tensor power bounds each norm by $\|D\|^{2m}$. Thus take
$$
G=\exp((2L+32a^2)^2)-1
$$
for the Gram norm. This is uniform in the external field and $\ell$.

The comparison with the genuine single-coordinate conditional variance is indispensable. At fixed $x_{-i}$ the denominator in $k(y)$ is the mixture $p_+\nu_+(y)+p_-\nu_-(y)$. The inverse weighting of $\nu_-^2$ therefore costs at most $1+G$ after multiplication by $w$. The other term uses $w\le p_+$ and the simultaneous Gram bound at the same $x$ after integrating over $x_{-i}$. If $J_H,J_R$ are the two partial Dirichlet sums under $\mu_g$, the resulting bound is
$$
\mathcal E_{\pi_g}(m)\le 2(1+G)J_H+2G\mathbb E_{\pi_g}\operatorname{Var}_{\nu_x} f
\le 2(1+G)J_H+2GJ_R.
$$
This uses product tensorization conditional on $x,g$. With $C_0=2$, (6) holds with $C_*=4(1+G)$, independent of $\ell$.

**Removing the field and ordering constants.** The diagonal addition to $U$ is constant on the binary cube. Completing the square yields the original spin law and $g\mid x,y\sim N(Vy,V)$. For fixed $g$ on the ball, (6) applied to linear functions of $y$ bounds the operator norm of its covariance by $C_*$. Thus the field potential has Hessian at least $I$ if $(3\ell)^{-1}\ge C_*+1$. On the closed ball its density is smooth and positive and the boundary is smooth and convex. [Kolesnikov and Milman, Theorem 3.1(1) at $1/N=0$](https://arxiv.org/pdf/1310.2526v7#page=13) gives exactly the required variance bound for $C^1$ functions without an extra boundary condition on the function. Taking a supremum after scalar Cauchy–Schwarz in $\operatorname{Cov}(f,v^\top y)$ avoids a factor $|R|$. Conditional variance decreases on average when $g$ is also revealed. This gives constant $C_*(1+C_*)$ for the spin law restricted through the ball. If the conditional ball probability is $w(\sigma)\in[1/2,1]$, the spin density ratio is $w/\mathbb E_\mu w$. Comparing the two infima for variance and each Dirichlet term costs at most $\sup w/\inf w\le2$ in total.

A noncircular order is as follows.

1. Fix $a,L,b_0,C_0$. Choose $\delta,\tau$ small in (5). Use noise tolerance $\min(\delta/(2a),\delta/(4a^2))$ for $s$.
2. Choose $0<\kappa<1/2$ and $r>0$ to meet the field-count constraint and the explicit Taylor error above. With $C_*$ fixed choose $\ell$ small for both the field Hessian and $9\ell^2+3\ell\le r^2/2$. The latter bounds the conditional second moment of $\|g\|$ by $r^2 q/2$ at each spin configuration.
3. Use a separate noise tolerance $\ell/(2a)$ for $\gamma$. Retain the first sparse cutoff. After obtaining the intersection exponent $c$, take $c_a\le\min(\gamma\kappa/2,c/(2a^2))$. The second restriction serves the shorter transfer. Finally increase $q_0(a)$ as needed.

With $C_P=2C_*(1+C_*)$, the proved heat-bath gap at every good prefix is at least $1/(qC_P)$. Sign symmetry then gives $\|\mathbb E_\mu\sigma\sigma^\top\|\le C_P$. For symmetric zero-diagonal $W$, the single-coordinate derivative of $\sigma^\top W\sigma$ is $2(W\sigma)_i$. Its quadratic variance is at most $4C_P^2\|W\|_F^2$. Symmetrizing and deleting the diagonal preserves variance and contracts Frobenius norm.

**Why the dependence on $a$ matters.** On a fully observed star absorb the observed signs into leaf labels. Given the center spin, the leaves are then independent with means $\pm\beta$. Write $\nu_\pm$ for the two leaf laws. Taking the center spin as $f$, its variance is one and
$$
\mathcal E_\mu(f)=\sum_y\frac{2\nu_+(y)\nu_-(y)}{\nu_+(y)+\nu_-(y)}
\le\sum_y\sqrt{\nu_+(y)\nu_-(y)}
=(1-\beta^2)^{(q-1)/2}.
$$
All star signings have the same prefix norms under diagonal sign conjugation. Hence the noise estimates, which hold with positive probability for this deterministic query order, hold for every such signing when $q$ is large. At $\beta=a/\sqrt q$, a uniform posterior Poincaré constant must therefore be at least $e^{a^2/2}$ in the limit. This checks a real limitation of the all-functions estimate even though the star's answer law is exactly fair.

## Finite check of the fixed-field calculation

I enumerated all $2^7$ configurations in two conditional models (2) with $A=0$, a signed $3\times4$ block $Q$ and the fields below. For each I built the symmetric heat-bath matrices from raw masses, tested the last displayed lifting inequality for **all** functions by the least eigenvalue, and compared the ratio Gram matrix with the independent-product expansion. The numbers below use the sums of the coordinate generators. Divide the last two columns by 3 and 7 respectively for discrete-time gaps. The finite-difference Hessian is evaluated up to diagonal sign conjugation, which preserves its norm.

| Field | Max multilinear norm | Max off-diagonal smooth Hessian norm | Max Gram norm | Marginal gap | Joint gap |
| --- | ---: | ---: | ---: | ---: | ---: |
| $0$ | $0$ | $0.564986$ | $42.595804$ | $1.000000$ | $0.231317$ |
| $(.020,-.011,.013,.025)$ | $0.018170$ | $0.577605$ | $44.892127$ | $0.999565$ | $0.231278$ |

These examples show the distinction between the two Hessians and the cost of lifting. All assertions passed. The checks use floating point and say nothing about the asymptotic prefix probabilities. Reproduce from the repository root with Python 3.12.16, NumPy 2.5.5 and `uv.lock` SHA-256 prefix `fbc425c3b208`. All inputs are fixed in the code. No training split or random draws enter.

```sh
sed -n '/^```python$/,/^```$/p' agents/before-learning/queries/referee-discrete.md |
  sed '1d' | sed '$d' |
  UV_CACHE_DIR=/tmp/lightgcn-uv-cache OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 uv run --locked --offline python -B -
```

```python
import itertools, sys
import numpy as np

print(sys.version.split()[0], np.__version__)
def spins(n):
    return np.array(list(itertools.product((-1, 1), repeat=n)))

def heat(w, n):
    # Symmetric representation of I-P_i in coordinates sqrt(w)*f.
    d = len(w)
    I = np.eye(d)
    for i in range(n):
        j = np.arange(d) ^ (1 << (n-i-1))
        a = w[j]/(w+w[j])
        yield a[:, None]*I - (np.sqrt(a*a[j]))[:, None]*I[j]

x, y = spins(3), spins(4)
Q = .7*np.array([[1,1,1,1], [1,-1,1,-1], [1,1,-1,-1]])
for g in (np.zeros(4), np.array([.020,-.011,.013,.025])):
    u = g+x@Q
    w = np.exp(u@y.T)
    p = w.sum(1)
    v = w/p[:, None]
    L = sum(heat(p, 3))
    H, T = np.split(np.array(list(heat(w.ravel(), 7))), [3])
    J, K = H.sum(0), T.sum(0)
    M = (np.eye(8)[:, :, None]*np.sqrt(v)[None, :, :]).reshape(8,128)
    B = G = S = 0.
    for k in range(8):
        flip = k ^ np.array([4,2,1])
        b = np.log(p)
        r = b[k]-b[flip,None]-b[flip]+b[flip[:,None]^flip^k]
        np.fill_diagonal(r, 0.)
        B = max(B, np.linalg.norm(r/4, 2))
        s = (Q/np.cosh(u[k])**2)@Q.T
        np.fill_diagonal(s, 0.)
        S = max(S, np.linalg.norm(s, 2))
        z = v[flip]/v[k]-1
        gram = (z*v[k])@z.T
        G = max(G, np.linalg.norm(gram, 2))
        D = np.sinh(u[flip]-u[k])/np.cosh(u[flip])
        gram2 = np.prod(1+D[:,None,:]*D,axis=2)-1
        assert np.allclose(gram, gram2, rtol=1e-11, atol=1e-11)
        assert np.linalg.eigvalsh(np.expm1(D@D.T)-gram)[0] > -1e-9
    assert np.linalg.eigvalsh(2*(1+G)*J+2*G*K-M.T@L@M)[0] > -1e-9
    assert B < 1/16
    print(B,S,G,np.linalg.eigvalsh(L)[1],np.linalg.eigvalsh(J+K)[1])
```
