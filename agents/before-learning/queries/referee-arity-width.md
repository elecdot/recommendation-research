# Independent review of the weighted width argument

25 December 2026 · Internal proof audit of [arity §§5.1–5.3](arity.md)
and [alphabet §§2–7](alphabet.md) at `14d7a7a` with arity in the
working tree. The SHA-256 prefixes are `016f3803b4c9` for arity
from the §5.1 heading to just before §5.4 and `03288d0648a4` for
alphabet from §2.2 to just before §8.

**Verdict.** I found no rate-changing gap in (20)–(29). In particular
the shifted estimate (28) follows from the *construction* for
alphabet (7). The scalar width theorem in that draft by itself
would be insufficient. The proof works with the averaged budgets
in (26), a common filtration for the two functions, and a fixed
uniform bound for the initial approximation. No factor for the
number of levels, columns or components is missing. This review
stops at (27) and its proof. The particular representation of the
scores in §5.4 needs its own check.

**Clarify one quantifier in (27).** Include $\sup\|f^0\|_\mu$ over
root atoms among the fixed bounds allowed in $C$. Alternatively,
keep the extra term $C e^{-k_T}\sup\|f^0\|_\mu$ from truncation.
Mere finiteness would give a false uniform statement. With $m$ fair
signs, $c_i=m^{-1/2}$, $T=1$, $F=0$ and zero component coefficients,
let the two root atoms distinguish the all-positive event $E$ from
its complement. Set $f_i^0=2^m\mathbf1_E$. Then $e_0=1$, yet the
expected absolute signed sum equals $\sqrt m$. Bounded class centers
as proposed in §5.4 avoid this issue.

## Gaussian coding

**Duality and quantization.** For support law $p$ the directional
derivative in (21) is $p\cdot v-\min_{q\in K}q\cdot v$ for the
compact convex set $K$ of attainable winner laws. The derivative
passes under the integral by the bound $\|v\|_\infty$.
Separation proves $p\in K$ at a minimum even with ties. With
minimum price zero, the objective is at least
$\min_x p_x\max_x b_x-R\mathbb E\|H\|$, so a minimizer exists.
The later translation sets the expected Gaussian maximum to zero
and leaves every price nonnegative. Gaussian comparison uses only
pairwise squared distances. The soft maximum has Hessian
$\beta(\operatorname{diag}p-pp^\top)$ for its vector of softmax
weights, giving the stated factor $\beta/4$ after symmetrization.
For every nonempty price bin the resulting packing at radius
$C v/\sqrt k$ has log size $O(k)$. The average upper endpoint
on the covered bins, including the bin reaching zero, costs at
most $2W(X)+R e^{-k}$. One tail cell adds at most
$2 W(X)e^{-k}$ before recentering. These bounds prove (20).

**Change of law.** Put $s=a+d$, $m=\mathbb E F(G)$ and
$h=K R\sqrt s$. The sublevel enlargement in (22) is valid
simultaneously for every affine term since the penalty is
$C\sqrt s\|x\|$. The excess of $\mathbb E F_-(G)$ over
$\mathbb E F(H)$ is at most
$$
  2h e^{-2s}
  +2(1+e^d)\int_h^\infty \exp(-c v^2/R^2)\,dv
  \le C R e^{-a}.
$$
The first term integrates the CDF comparison over $[m-h,m+h]$.
Outside it use the lower tail for $H$ and the upper tail for $G$.
The estimate is uniform in all dual prices for large fixed $K$.
Using the penalized prices in the Gaussian dual therefore costs
$C\sqrt s\,\mathbb E\|X\|$, with the first moment essential in (24).

## Conditioning in (24)

The accumulated vector need not be conditionally Gaussian. In one
dimension coupling a fair two-point target to the sign of the first
Gaussian and retaining the variance at the next step leaves a
half-normal on each signed branch. This example rules out simply
restarting the Gaussian comparison after conditioning.

For a direct verification, generate each selected increment using
an independent standard normal vector $G_v$, multiplying its
coordinates by the square roots of the predictable variance
increments. For a fixed positive-probability atom $B$ at level
$u+1$, every earlier selected parent, cell and child is determined
by $B$. Given the normal seeds, the probability of that path is a
product of transition probabilities bounded by one. Thus
$$
 \Pr((G_v)_{v\le u}\in E\mid B)
 \le \gamma^{\otimes n_u}(E)/\Pr(B)
$$
for $n_u$ selected draws and standard Gaussian law $\gamma$.
Use a fixed dimension within each root, or pad with unused
coordinates. The subsequent ordinary transitions and the current
cell draw use only the path and independent randomness. Hence the
same inequality holds conditional on the current parent and cell.
Append a fresh independent seed. For this fixed history the linear
map to the standardized sum takes the product reference law to
a standard Gaussian on the positive coordinates. Pushing the
inequality through this map proves the exact domination in (24).
No price for conditioning on the current cell is needed.

The coupling kernel from (21) preserves the child's probabilities
given the parent and cell after averaging over this conditional
Gaussian history. The cell mean term has zero expected pairing
after averaging over cells conditional on the parent, even if the
conditional Gaussian history has a drift. For
$I_B=\log(1/\Pr(B))$ and $b=(2C_*+2)k_u$ the exceptional loss obeys
$$
 \mathbb E[d_C\sqrt{(I_B-b)_+}]
 \le 2\sqrt{U\,\mathbb E(I_B-b)_+}\le 2\sqrt U e^{-k_u}.
$$
This uses the global atom count and allows arbitrary dependence of
$a_t$ on $B$. The remaining coefficient is absorbed since
$2^{t-l-j}=2^{L_0}k_u$.

One should telescope the $M_t$'s in blocks under the ordinary path
law. They need not form a martingale in the enlarged history.
Each future fresh increment has mean zero given that history,
and every ordinary path increment has mean zero given the old
Gaussian history and the reached node. These identities give the
claimed terminal pairing. The exponential moment with variance
compensator in (24) follows by conditioning just before each
fresh seed. With $L_e=\lambda\langle H_{\rm end},A_{\cdot e}\rangle
-\lambda^2 a_{\rm end}/2$ this gives
$$
 \mathbb E\sum_e Z_e L_e
 \le D+\mathbb E\log\sum_e \rho_e e^{L_e}\le D .
$$
The prior must be root-known. Optimizing $\lambda$ and summing
residue classes proves (24). Iterating the quantizer from coarse
to fine gives weights $(\sqrt2\beta)^j$ on the successive budgets.
Its log size is bounded by $C\sum_{v=0}^{t-l}2^v$ independently of
$C_*$. Refining the final code by any additional indices increases
mean distance by at most a factor of two by conditional Jensen. This proves
the version of (23) needed for joining codes.

## Audit of the moving probabilities

For (28) write $s=t-l$, $K=2^s$, $B_t=\mathrm{KL}(M_{t+1}\Vert
M_{t-1})$, and $H=D+\log(2u)$. The successive entropy drops for
the columns sum to
$$
 \mathbb E\mathrm{KL}(Z\Vert\rho)
 -\mathbb E\mathrm{KL}(M_{T-1}\Vert\rho)\le D .
$$
Consequently $\sum_t\mathbb E B_t\le2D$. The analogous one-step
row sum costs at most $\log u$. The shifted bin rounds
$\sqrt{\min(B_t,K)+4^{-s}}$ upwards, so $\sum_t\mathbb E b_t^2
\le C D$ and flagged levels cost $O(D)$ in exponential excess.
I checked where a hidden dependence on the dimension or starting
index could enter the remaining estimates.

* For the spectral blocks of alphabet (10), at every fixed integer
  shift $j$, telescope the rank $2^{s+j}$ potential at one parent
  against the identical rank at the next parent. Take rank zero
  at negative indices. In (11) write $a,b$ for the two square-root
  probability distances. The expected loss is at most
  $\mathbb E(a^2+b^2+2ab)$ by the two one-sided projection bounds
  and the mixed Frobenius term. Thus the sum of block masses is
  $O(H)$ including the final mass of at most one. The matrix stays
  fixed across each such transition.
* In alphabet (17) the common packing threshold depends only on the
  parent. The expected variance sums at retained rank $2^{s+j}$
  cost $O((j+1)H)$ by the preceding telescope and geometric damping
  below $s$. The exponential coefficient is uniform in the rank
  weight parameter $\eta$, so a single packing works at all ranks
  and $\eta$ may be chosen small in the tail sum.
* For the large-ratio mass $m$, the fourth power of the scale in
  alphabet §6.1 is $O(m^2(1+\log(1/m))^2)=O(m)$. For the quadratic
  estimate the high blocks sum by $\sum_g 2^{-3g/2}$ in norm.
  The low-block Gaussian covariance cost is bounded by
  $C K\sum_{g\ge1}(10g+1)2^{-4g}$. Independent coordinates for
  distinct group and rank pairs justify adding their variances.
  The middle-block $J_t$ costs $O(H)$ on summing by
  $\sum_g 8g2^{-g}$. The target divergence satisfies
  $S\kappa\le C B_t+J_t$, so the squared reconstruction error is
  $O(B_t+J_t+4^{-s})$. Zero projected lengths contribute nothing.
* Record both large-ratio approximations, every retained-rank estimate,
  flag and scale. On any further refinement between the same neighbors
  the centering identity and conditional Jensen in alphabet (8)–(9)
  continue to hold. The small squared errors then sum to $O(H)$.
  Above squared threshold $j\ge1$ the three tails sum to at most
  $C_\eta H(2^{\eta j}e^{-c j}+2^{-j}/j+e^{-c'j})$.
  This proves (28) for sufficiently small fixed $\eta$ with
  conditional log size $O(K)$ independent of $C_*$.

Finally, integrate over roots and coordinates with weights
$\mu_i d_h^2$. Let $w$ be this measure's mass and $z$ its integral
of the initial winner probability $p_h$. Then $w\le u B^2$ and
$z\le1$. Concavity and the martingale maximal bound give total
expected running weight at most $z(1+\log(w/z))\le U$, interpreted
as zero at $z=0$. This argument uses the averaged constraint (26).
For either refined row law the expected coordinatewise divergence
$a\log(a/b)-a+b$ is bounded by the full two-step drop after
multiplication by the root-known weights. For $p'_t$ this uses
conditional Jensen between the intermediate and final child laws.
Each one-step drop occurs at most twice, giving (29).
On the large-ratio set let $\nu$ denote the restricted reference
measure and $\chi$ the weighted selected measure, of mass $M>0$.
Then $\nu(1)\le M/2$ and Jensen with $\chi/M$ gives
$$
 c\int z_t^2\,d\chi
 \le \int\log(d\chi/d\nu)\,d\chi
    +M\log\left(\frac{\int e^{c z_t^2}\,d\nu}{M}\right).
$$
This explains the denominator $M$ even for an unnormalized reference.
Use (28) and monotonicity of $x\log(1+y/x)$ for $y\ge0$ to obtain
$O(U L)$. Cauchy–Schwarz with the recorded scales yields the
large-ratio charge in (27).

The remaining replacement argument uses affine differences, so
the root intercepts cancel. The comparison of objective values
must sum over both functions before applying optimality. The two
absorption coefficients in §5.3 are positive. Joining the codes
costs $O(k_t\sum_j2^{-l_j})$ in log size, leaving room for the
parent when $C_*$ is chosen large. Apply the finite-list sign
bound unconditionally across all root atoms, since the signs
inside a root may be dependent. With one component,
$B=1$, $l=0$ and unit coefficient, this gives the claimed
$O(\sqrt{D\log(2u)[1+\log(1+D/\log(2u))]})$ width under the
boundedness hypotheses.
