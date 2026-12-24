# Referee report on the precision and allocation results

25 December 2026 · Independent mathematical review of the [manuscript](paper.tex). I reviewed the exchangeable model, the reduction to cycles, the learning and estimation arguments, the degree and allocation claims, and the binary certificates. I have treated the other research notes as separate work. The extensions below are derivations for this review. They require no empirical assumptions or external data.

## Assessment

I found no counterexample to the fixed-factor claims, the alternating-step degree theorem or the Gaussian replacement bound as stated for fixed alphabet size and sufficiently large catalogues. The main scientific result I would emphasize is the price of resolving a discrepancy that a smooth approximation hides. Relative error in the binary objective requires resolving a sequence of alternating jumps in its square. The common-depth and variable-depth costs then make different predictions even with exactly the same target and sampling experiment.

Three edits matter for interpretation.

- Charge every preassigned slot in **both** fixed designs, including a common depth. If a common depth could mean an uncharged ceiling, setting it to $n$ would allow every adaptive policy. Randomness used to select preassigned depths must precede the first report or outcome.
- The statement about tables far from constant reports deserves a precise version. Set $J=\lfloor c\min(n,1/\epsilon)\rfloor$ with $c$ small. Run the damped-difference lower bound on $[J+1,n-J-2]$, using the alternating run $J+1,\ldots,2J+1$. The damping remains bounded below there, the approximation error is $O(\epsilon J)$, and the long interval still has length $\Theta(n)$. Duality now gives the same degree obstruction with **both laws supported on tables having at least $J$ entries of each color**. At $\epsilon=n^{-\alpha}$ with $0<\alpha<1$, this is a growing count and can still be a vanishing fraction of the catalogue.
- Specify that the binary sample-size comparison is relative to the unknown population expectation. The fixed-depth theorem estimates an optimum over all admissible outcomes. A lower bound for estimating this optimum need not transfer to validating a particular measured outcome. In the positive-optimum construction every matched policy has the same signed expected improvement in the two worlds, since the residual outcomes are fair. Thus even disclosing the entire function of the policy giving its expected improvement does not solve that testing problem.

## Proof checks

| Portion | Independent check |
|---|---|
| [Geometry](geometry.tex) | For a repeated prefix the recoloring argument preserves exactly the paths ending at the specified item. Distinct prefixes give the transpositions generating alternation. The complete simplex boundary kills the constant columns. In the covariance proof each one-replacement entry has precisely the two deletion signs of the corresponding Gram matrix. Testing on the boundary of one face fixes the scale, including $p=1$. The tree count is injectively encoded by the nonroot child items because each selected item determines its pair and group. |
| [Decision](policy.tex) | The extra terms in the expansion of the signed rainbow vanish one prefix at a time. For a probe tuple, the tilted matrix of the $p$ indicator columns is $(I-\mathbf 1\mathbf 1^\top/m)/m$, with determinant $m^{-m}$. The final gate contributes another $1/m$. Conditioning on a fixed adaptive path before the terminal measurement fixes just the observed reports. The one-outcome condition matters here. In the shallower experiment the common latent bit and a whole missing probe group give exact equality even when all queried outcomes are visible. |
| [Moment inversion](inversion.tex) | The sandwich factor is a ratio of positive expectations, so the estimator factor must be its square root. Uniform histogram reference measures include the inactive endpoints. The leading homogeneous multiplier of a reinforcement step is $1+j/(u+m)$. Multiplying and cancelling gives the displayed spectrum. Coupling an independently prepared shuffled prefix per person is valid for interleaving with fair outcomes. |
| [Fixed depth](local.tex) | The independent masks give independent count vectors before overflow censoring, including overlap. Conditioning on a distinct tuple's inclusion adds at most its degree to the validation count. The cutoff $qM$ exceeds the degree once $K$ is chosen after the tolerance. The pilot bias bound uses the envelope after validation. Cell counting uses at most $m-1$ large coordinates when any inverse estimate is present, which is essential to the sample-size claim. |
| [Replacement](invariance.tex) | After contracting rare colors the sum over an earlier color set vanishes by exchanging its two indices. The fourth-moment induction works for fixed original indices even if one has already been allocated. The random enumeration incurs $(n)_h/(N_0)_h=O_m(1)$. With $q=h-1$ and $v$ distinct indices, the fourth-moment contribution to a derivative is $O_m(N_0^{-2h+v}(N_0/K)^{2q-v})=O_m(N_0^{-2})$. The random coefficients are independent of the independent categorical and Gaussian vectors. No uniform bound conditional on a particular realization of the coefficients is needed. |
| [Allocation](allocation.tex) | The dyadic weights partition the positive integer range. The upward tail costs a geometrically summable factorial bound and the downward tail a summable variance bound, with both converted to score bias by the second moment. In adaptive sampling, the probability of selecting a specified largest color in the pair is bounded by the probability of missing it on the first draw. Paying for both conditional coins even on their joint failure gives the stated upper bound. The accepted sample is size-biased by $\sqrt A$. Abort on cost overflow and bound the additional failure by coupling to the unrestricted process. |
| [Precision](precision.tex) | For odd $n=2a+1$, division of consecutive plateaux gives $g_{2j+2}/g_{2j}-1=(a-2j)/(j(2a+1-2j))$. The extra zero at even $n$ moves odd entries only. Squared jumps change by $O(s/n)$ near zero. The pole in the damping multiplier cancels exactly. Interpolating near an interval supremum and absorbing the remainder closes the grid-to-continuum step. The cardinal corrections are bounded also at $0,n$, needed for the subsequent uniform-reference norm. |

For the proposed sharper proxy bound take $h(x)=\sqrt{x(1-x/n)}$. On $[J,n]$ the shifted inverse-square-root Chebyshev integral has relative error $O(e^{-cJ})$ at degree $C\sqrt{nJ}$. On $0<x<J$ its numerator lies in $[0,1]$, hence multiplying by $x$ gives a value in $[0,\sqrt x]$. Form the two endpoint factors and divide by $\sqrt n$. The initial error on the first and last $J$ nodes is $O(\sqrt J)$, absorbed by cardinal damping. Choose $J$ a large multiple of $\log(1/\epsilon)$, using full interpolation once it is a fixed fraction of $n$.

For its converse use odd $J$ a small multiple of $\min(n,\log(1/\epsilon))$. On $[1,J+2]$ differentiate
$$
 h''(x)=-\tfrac14[x(1-x/n)]^{-3/2}.
$$
The two Laplace variables have integrand proportional to
$(uv)^{1/2}e^{-ux-v(1-x/n)}$. After $J-1$ more derivatives the additional factor is $(u-v/n)^{J-1}\ge0$. The rectangle $1\le u\le2$, $0\le v\le1$ gives magnitude at least $c^J$ with one sign throughout the interval. Therefore $|\Delta^{J+1}h(1)|\ge c^J$. Relative error of order $\epsilon$ perturbs this by at most $C2^{J+1}\epsilon\sqrt{J+2}$. For $Q=(P(x)-P(1))/(x-1)$ the grid bound is $O(1)$ on $[2,n-1]$ and
$\Delta^J Q(2)=\Delta^{J+1}P(1)/(J+1)$. The same higher Markov interpolation argument applies with a smaller constant in the degree cutoff. This verifies the claimed order $\min(n,\sqrt{n\log(1/\epsilon)})$.

## Binary precision with a hard total budget

Here is a derivation uniform in all sufficiently small $\epsilon>0$. It also sharpens the sample-size bounds in the initial precision draft. I rechecked the updated [precision argument](precision.tex) and [cost proof](binarycost.tex), including their Taylor remainder and combined final increment. Both give the orders below. Put $r=\min(s,n-s)$, $F=F_n$, $g=\mathbb E F$, and
$$
 G(x)=\sqrt{2n/\pi}\sqrt{(x/n)(1-x/n)}.
$$
The target is $g/(n-1)$. On active tables $F\asymp\sqrt r$ and $g\gtrsim1$. The optimal total numbers of entries have orders

| Design | Cost |
|---|---|
| One common preassigned depth, possibly randomized | $n^{3/2}/[\epsilon^2(1+\epsilon\log n)]$ |
| Unequal preassigned depths | $n/\epsilon^2$ |
| Fully adaptive allocation | $n/\epsilon^2$ |

### A residual with small norm at a common depth

Write $\lambda=(n-k)/(k\epsilon)$. Suppose $\epsilon\ge C_0/n$ and $k\ge C_1\sqrt{n/\epsilon}$ with the constants chosen so the degree below is at most $k/2$. Take the smooth cosine truncation $S$ of degree $D_0\asymp\sqrt{n/\epsilon}$ in the precision proof. At $x=n(1-\cos\theta)/2$ its error is at most
$$
 C\min\left(\frac{\sqrt n}{D_0},
             \frac{\sqrt n}{D_0^2|\sin\theta|}\right)
 \le \frac{C}{\sqrt{1+\min(x,n-x)}}.
$$
The first bound sums the absolute tail. The second uses summation by parts, since the nonconstant cosine coefficients of $|\sin\theta|$ at frequencies $2j$ are proportional to $-1/(4j^2-1)$ and partial exponential sums are bounded by $1/|\sin\theta|$.

The corrected polynomial $P$ has relative error at most $\epsilon/4$ for $F$ and degree $D=O(\sqrt{n/\epsilon})$. It also satisfies
$$
 |P(s)-G(s)|\le C/\sqrt{1+r},\qquad 0\le s\le n .
$$
Indeed on the corrected nodes use the Stirling residual and the truncation bound. Outside the cardinal grid the damping proof retains the stronger estimate $\exp(-cJ[1+\log(x/(2J))])$ for $x>2J$, by making the degree constant sufficiently large. This survives summation over $J$ nodes and is $O(1/\sqrt{1+x})$. The reflected bound handles the other end. A bound merely uniform in $x$ of order $Je^{-3J}$ would lose this norm estimate for fixed $J$ and arbitrarily large $n$.

For a $k$-sample count $t$, put $H(t)=S(nt/k)$. Let $T$ denote conditional expectation given $s$. The elementary estimates are
$$
 \mathbb E_s H^2\le C(1+r),\qquad
 |TH-G(s)|\le C(n/k)/\sqrt{1+r}.
$$
For the first use the uniform truncation error and $\mathbb E_s[(t/k)(1-t/k)]\le p(1-p)$ with $p=s/n$. For the second set $A=p(1-p)$, $B=(t/k)(1-t/k)$. When $r>0$,
$$
 \sqrt B-\sqrt A
 =\frac{B-A-(\sqrt B-\sqrt A)^2}{2\sqrt A}.
$$
Here $\mathbb E_s(B-A)=-\operatorname{Var}_s(t/k)$ and
$\mathbb E_s(\sqrt B-\sqrt A)^2\le\operatorname{Var}_s(t/k)/A\le1/k$.
After multiplying by $\sqrt{2n/\pi}$ the plug-in bias is $O(n/(k\sqrt r))$. The truncation error is $O(1/\sqrt{1+r})$ when $|t/k-p|\le r/(2n)$, and bounded by a constant elsewhere, an event of probability at most $Cn/(kr)$. At the inactive endpoints $t$ is deterministic.

Consequently $R=P-TH$ has degree at most $D$ and, under the uniform histogram reference,
$$
 \|R\|_2\le C(n/k)\sqrt{\log(n)/n}.
$$
The singular value lift $L$ with $TL=R$ satisfies
$$
 \|L\|_\infty\le \sqrt{k+1}\,\beta_D^{-1/2}\|R\|_2
 \le C(n/k)\sqrt{\log n}\,e^{C\lambda}.
$$
The statistic $H+L$ now has the desired expectation up to the relative approximation error, and its second moment is at most
$C[\sqrt n\,g+(n/k)^2\log n\,e^{C\lambda}]$.
Use $n/k\le1+\lambda$, $\log n=O(n^{1/4})$ and the arithmetic-geometric mean inequality to obtain
$$
 c\epsilon^{-2}\big(\sqrt n+e^{c\lambda}\big)
 \le N_*(k,\epsilon)
 \le C\epsilon^{-2}\big(\sqrt n+e^{C\lambda}\big).
$$
For the lower bound combine the full-record bound $\sqrt n/\epsilon^2$ with $n^{-1/2}e^{c\lambda}$ from the spectral testing pair. Their weighted geometric mean with weights $5/6,1/6$ is at least a constant times $\epsilon^{-2}e^{c\lambda/6}$ since $n\epsilon\ge1$. This gives the stronger normalization shown here.

Take $k=\lceil n/(1+c\epsilon\log n)\rceil$ for a sufficiently small $c$ when $\epsilon\log n>1$. The sample size is then $O(\sqrt n/\epsilon^2)$. For smaller $\epsilon$ take $k=n$. Both meet the common-depth upper bound.

### Common-depth necessity, including randomized depth

Split the design at $k_0=c n/(1+\epsilon\log n)$ for small $c$. Below this cutoff choose the moment pair at degree $\lfloor c'\min(n,\sqrt{n/\epsilon})\rfloor$, with value ratio greater than $(1+\epsilon)^{16}$ by taking $c'$ small. For $\epsilon\le1/n$ take $c<c'$ so the observations coincide exactly. In the remaining case, whenever $k$ exceeds that degree, one-person TV is at most
$$
 C\sqrt n\exp(-c''(n-k)/(k\epsilon)).
$$
At $k\le k_0$ this is smaller than $n^{-5}$ by choice of $c$, enough even for all $O(n^{7/2})$ people allowed by the proposed budget when $\epsilon>1/n$. Interpolating the laws yields eight hypotheses with disjoint success intervals.

Above the cutoff, a sufficiently small multiple of the claimed cost allows only a small multiple of $\sqrt n/\epsilon^2$ people. Use a mixture of a single-minority and a balanced histogram with balanced weight $(1+jC\epsilon)/\sqrt n$, $0\le j\le7$. Choose $C$ large and then the upper bound on $\epsilon$ small. The success intervals are disjoint and one full person's divergence to $j=0$ is $O(\epsilon^2/\sqrt n)$. On each event the corresponding prior has average success at most $1/8+1/20$, by comparison with a common transcript law. Since one event has probability at least $1/2$ independently of the parameter, uniform success $2/3$ is impossible.

### Unequal depths suffice without adaptation

Use successive sample sizes $1,2,4,\ldots,n$, adjoining $n$ if needed. For clarity let $\ell$ denote the larger size of a successive pair and $u\ge\ell/2$ the preceding size. Form $H_\ell=G(nt_\ell/\ell)$ on a uniform prefix. For each difference $H_\ell-H_u$ use a separate group of people and the two nested prefixes from each. Then $H_1=0$ and $H_n=G(s)$. Add the final difference $F(s)-G(s)$ on another group of complete records. The estimator telescopes without bias.

Conditionally on $s$, $\mathbb E_s H_\ell^2\le Cr$ and
$\mathbb E_s(H_\ell-G(s))^2\le Cn/\ell$ by the same square-root estimate as above. Thus
$$
 \mathbb E_s(H_\ell-H_u)^2
 \le C\min(r,n/\ell)
 \le C\sqrt{n/\ell}\,F(s).
$$
The final difference is bounded and satisfies the same bound at $\ell=n$. Use $\lceil C_2\epsilon^{-2}(n/\ell)^{3/4}\rceil$ people per difference. Geometric summation gives cost $O(n/\epsilon^2)$ and total variance at most $C\epsilon^2g/C_2$. Since $g$ is bounded below, Chebyshev's inequality gives the claim for large $C_2$.

### Adaptive necessity

Mix $s=1,3$ with probabilities of $s=3$ equal to $1/2$ and $1/2+C\epsilon$. For large $n$ the respective $F$ values approach $1$ and $3/2$, so the factor intervals separate with $C$ large. Give fair independent outcomes. Every prefix of one person has likelihood ratio $1+O(\epsilon)$ because the two mixture weights have this property componentwise. Conditional on an interleaved history, the posterior for each person depends only on that person's revealed entries, as is seen by fixing the learner's random tape.

Before $\lfloor n/2\rfloor$ reads on a person, both next-yes probabilities are bounded by $6/n$. Their ratio on common support is $1+O(\epsilon)$ by dividing the prefix likelihood ratios. The Bernoulli divergence is at most $C'\epsilon^2/n$ by the chi-squared bound, with zero cost when both probabilities vanish. At $\lfloor n/2\rfloor$ reads grant the entire count of this person. The two posterior laws have likelihood ratios $1+O(\epsilon)$, hence cost $O(\epsilon^2)$ in divergence once. Further entries are conditionally identical. This grant occurs at most $O(B/n)$ times for budget $B$. The transcript divergence is $O(B\epsilon^2/n)$, forcing $B\gtrsim n/\epsilon^2$.

## A calibration consequence of the replacement proof

For fixed $m$ suppose the second-largest color count is at least $K\ge2$ almost surely. The following asymptotic constant is uniform over mixtures satisfying that condition, even if every other color has a single item.
$$
 \frac{d\,\Phi(P)}{\sqrt n\,\mathbb E\sqrt A}
   =\frac12\sqrt{\frac2\pi}+O_m(K^{-1/6}).
$$

**Upper bound.** For $W_j=d\sqrt{n/A}\,q_{c,j}$, the covariance identity gives $\mathbb E_s W_j^2=dn\|c_j\|_2^2/m$. The proof of replacement has at least one retained frequent column. Its final Gaussian polynomial is linear and homogeneous in the independent Gaussian vector corresponding to that column. Conditioning on all other columns and using Jensen gives an absolute first moment at most $\sqrt{2/\pi}$ times its root second moment. This second moment cannot exceed the original one. Conditional on the contracted array, replacing fixed frequent counts by independent draws multiplies the second moment by $\mathbb E A(u)/A_L=(N_0)_\ell/N_0^\ell\le1$ by the same covariance identity. Independent Gaussian replacement then preserves second moments by multilinearity. The absolute-moment error is $O_m(K^{-1/6})$. Average over $j$ using $n^{-1}\sum_j\mathbb E_s W_j^2=d\|c\|_2^2\le1$.

**Lower bound.** In increasing-face coordinates let $D=\partial_m$ and $\Pi=I-D^\top D/n$, the projection onto cycles. Indeed, $D$ contracts with the all-ones vector up to sign, so in an orthonormal basis with first vector $\mathbf1/\sqrt n$, $D^\top D/n$ projects onto wedges containing the first vector. Take independent fair signs $R_F$ and $\eta=C_m\sqrt{\log n/n}$. Each entry of $DR$ is a sum of at most $n$ independent signs. A union bound gives $\|\Pi R\|_\infty\le1+\eta$ except with probability at most $n^{-4}$ for large enough $C_m$. Use $c=\Pi R/[d(1+\eta)]$ on this event and $c=0$ otherwise.

Fix a table and terminal item $j$. Before the final rescaling, the linear form against $R$ in $W_j$ has coefficient vector, up to sign,
$$
 \sqrt{n/A}\,
 \left(\bigwedge_{a\ne b}(\mathbf1_{\{X=a\}}-s_a\mathbf1/n)\right)
 \wedge(e_j-\mathbf1/n),
$$
where $b$ is any omitted color. This follows by applying $\Pi$ to the determinant test vector. The Gram determinant of the first $m-1$ columns is $A/n$, by the determinant lemma. The residual squared norm of the final column against their span is $1-1/s_{X_j}$, since adding the constant vector gives exactly the subspace of vectors constant on each color class. Thus the coefficient vector has squared norm $1-1/s_{X_j}$ and maximum entry $O_m(\sqrt{n/A})=O_m(K^{-1/2})$. Replacing the signs by independent Gaussians one at a time in the smoothed absolute value costs $O_m(\delta+\delta^{-2}K^{-1/2})$ since the sum of cubed absolute coefficients is bounded by their maximum times their squared norm. Take $\delta=K^{-1/6}$. The discarded event costs at most $n^{-2}$ by Cauchy–Schwarz. Finally
$$
 n^{-1}\sum_j\sqrt{1-1/s_{X_j}}\ge 1-m/n.
$$
Averaging the feasible random cycle over the whole population gives the lower bound with one common maximum. This conclusion does not assert that the same deterministic cycle works simultaneously for every population.

## Independent computational check

The reviewed binary implementation has SHA-256 `1f62f1596b55bb1894ba9a2c5965d79ebbf2ac26ccee417df2fe89b4bcda7aae`. I ran it from the repository root at base revision `4d582539dd4104cd993a78c01e7a4be6b6974fb3`, with the draft files still untracked. The following command reproduced [finite.json](finite.json) byte for byte, SHA-256 `b0d6c3c27e354ddca0e07de2f2f5f822dc88f924082395c40464ac6f2a9974bc`.

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --locked --offline python -B agents/before-learning/radius/exact_binary.py | sha256sum
```

I also solved the unfolded two-law linear program for every $3\le n\le36$, $0\le k\le n$. This avoids the implementation's folding, alternating support and Newton interpolation. The two nonnegative weight vectors have the same sampled count law and therefore equal total mass. Scaling the lower objective to one gives the ratio as a linear maximum. Direct enumeration agreed exactly for 629 table values. All 697 numerical optima agreed with the rational certificates to absolute error below $10^{-7}$, with a maximum observed difference of $5.53\cdot10^{-9}$. This numerical check adds evidence for the implementation. Exact primal and dual certificates carry the proof. There are no learned parameters, datasets or random splits.

```sh
OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 UV_CACHE_DIR=/tmp/lightgcn-uv-cache uv run --locked --offline python -B - <<'PY'
import sys
from pathlib import Path
from fractions import Fraction as Q
from math import comb
import numpy as np
from scipy.optimize import linprog
root = Path("agents/before-learning/radius")
sys.path.insert(0, str(root))
from exact_binary import certificate, value
def C(n,j):
    return comb(n,j) if 0 <= j <= n else 0
def direct(n,s):
    a=(n-1)//2
    u=sum(C(a,i)*C(a,j)*C(n-2*a,s-i-j)*abs(i-j)
          for i in range(a+1) for j in range(a+1))
    return Q(u,comb(n,s))
nt=nv=0
maxerr=0
for n in range(3,37):
    F=[direct(n,s) for s in range(1,n)]
    assert all(x==(n-1)*value(n,s) for s,x in enumerate(F,1))
    nv+=len(F)
    f=np.array(F,dtype=float)
    for k in range(n+1):
        H=np.array([[C(s,t)*C(n-s,k-t)/comb(n,k)
                     for s in range(1,n)] for t in range(k+1)])
        opt=linprog(np.r_[-f,np.zeros_like(f)],
            A_eq=np.block([[H,-H],[np.zeros_like(f),f]]),
            b_eq=np.r_[np.zeros(k+1),1.],method='highs',
            options={'primal_feasibility_tolerance':1e-9,
                     'dual_feasibility_tolerance':1e-9})
        assert opt.success,(n,k,opt.message)
        maxerr=max(maxerr,abs(-opt.fun-float(certificate(n,k).ratio)))
        nt+=1
print(nv,nt,maxerr)
assert maxerr<1e-7
PY
```

## Prior work and confidence

- The jump scale $\sqrt{nJ}$ parallels Paturi's theorem for symmetric Boolean functions. The damped square-increment polynomial here is bounded on an integer grid with an alternating initial segment. The manuscript gives its own degree argument and also uses that argument for exponentially small forward differences in the proxy proof. Cite the classical Boolean result for context. [Paturi, STOC 1992, Theorems 3–4](https://cseweb.ucsd.edu/~paturi/myPapers/pubs/Paturi_1992_stoc.pdf)
- For binary reports the spectral TV bound, including the $n-k$ dependence, follows directly from the exact-indistinguishability case of Williamson's result. The specific pair with multiplicatively separated values of $F_n$ and the residual lift require further arguments. [Williamson, Corollary 1.3 and Theorem 5.1](https://arxiv.org/pdf/2605.13771)
- The unequal-depth telescoping construction is multilevel Monte Carlo. The useful model-specific observation is the conditional bound by $\sqrt{n/\ell}\,F(s)$ and the exactly observed final correction. [Giles, 2008, Section 2](https://people.maths.ox.ac.uk/gilesm/files/OPRE_2008.pdf)
- Adaptive mixture information bounds have precedents in coin experiments. Here an early read has conditional rare-event probability $O(1/n)$ and after half the table the count can be granted cheaply. The finite population and objective matter. [Lee and Valiant, Lemmas 17–18](https://arxiv.org/pdf/1904.09228#page=24)

The provenance checks were targeted. They support attribution of the tools and distinctions above. They cannot establish priority. The mathematical conclusions rely on person-level exchangeability of reports, active tables, and the specified charge for reads. They are information-theoretic statements and give no evidence about the frequency of these laws in a deployed recommender.
