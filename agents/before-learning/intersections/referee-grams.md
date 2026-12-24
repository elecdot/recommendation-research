# Independent review of the two-Gram inequality

25 December 2026 · [Question](README.md) · [Proof under review](referee-extremum.md)

Reviewed the version using the smooth split $D+G$, equations (1)–(5),
and constant $1/200$ (file SHA-256
`96acb87b02579d2adf54f6aee7935b3f661f2e10fbe64df2d9867f23a515358d`).

**Verdict.** I find the finite proof valid, including the logarithm and
the displayed constant. The study lead's private-coordinate construction
works. In fact its two objectives can both be made **exact**, with a
common optimal balanced policy and no factor-two loss for the matching
family. This gives sharp order at every sufficiently small rational target
over unrestricted finite sizes. Optimizing the matching construction gives
leading coefficient $\mathrm e$ within that subclass. I also derive a
stability bound and test the scope. These are mathematical statements
about worst cases. They say nothing about prevalence in observed tables.

## Proof audit

All norms here use the two probability measures in the proof. In
particular the ordinary matrix spectral norm is divided by $\sqrt{NM}$.
Write $D(H)=\|H\|_{\infty\to1}$, $b=D(B)>0$, $\alpha=D(A)$.

1. **Starting bound and weights.** The spectral radius of $AA^*$ is
   bounded by its $\infty\to\infty$ norm. Hence
   $b^2\le\|B\|^2=\|A\|^2\le\alpha$. In the separation argument
   the compact set and closed cone can be strictly separated. The trace
   witness must be positive semidefinite by testing arbitrarily large
   multiples of rank-one projections in the cone. If either vector family
   vanishes, the strict negative pairing is impossible. Normalizing the
   other cases gives the stated contradiction. The weighted kernel
   factorization follows on both positive supports. Deleting null-density
   rows and columns retains the original measures. Renormalizing there
   would change the proof.
2. **Opposite corners.** For positive $S,T$ define
   $h(T)=\operatorname{tr}(T-\tau^2 I)_+$. With $P_T$ any maximizing
   spectral projection of $T$,
   $$
   \lambda_{\max}(S)-\tau^2
   \le h(T+S)-h(T)
   \le \operatorname{tr}(P_{T+S}S)\le\operatorname{tr}S.
   $$
   For the lower estimate enlarge $\operatorname{ran} P_T$ by the span
   of a top eigenvector of $S$. The extra projection has rank at most
   one, contributes nonnegatively against $T$, and costs at most
   $\tau^2$. The vector need not be orthogonal to $\operatorname{ran}P_T$.
   Apply this to the two decompositions of each compression. The two
   cross blocks cancel because $h(XX^*)=h(X^*X)$ and likewise for $Y$,
   including rectangular blocks. The projection in the upper estimate
   must come from the full row restriction $PA$. A singular value equal to
   $\tau$ may be included. This proves (3).
3. **Localization.** An entrywise bound by one would be insufficient for
   the Schur multiplier in (5). The given integral provides the missing
   operator bound. For $p=1/4,3/4$ the product of the two squared
   $L^2(du/u)$ norms is $\Gamma(2p)\Gamma(2-2p)/4=\pi/8$.
   For the other piece write $h=-\log\rho\ge0$, $k=\log(\rho\eta)$.
   The larger squared weight is
   $e^{-h/2}\max(1,e^{-k/2})$, and
   $e^k/(1+e^k)^2\le e^{-|k|}$. The product is at most
   $e^{-(h+|k|)/2}\le e^{-(h+|h+k|)/4}$, as required even for
   $k<0$. The adjoint equation uses
   $(\rho^{-1/4}D\eta^{-1/4})^*\rho^{1/4}PU$.
   Both remainders use an isometry in operator norm, incurring no
   rank factor. Finally $\rho^{1/2}\le\rho^{1/4}$ on the support of
   $U$ and $\eta^{1/2}\le1$ on $Q$. These are the two restrictions
   needed to recover $\|\Pi E\|_{\rm HS}\le\delta$.
4. **Integral and constant.** Removing the two tails costs at most
   $\|B\|(t^{-1/2}+s^{-1/2})$ by testing the maximizing signs and
   splitting $B-PBQ=(I-P)B+PB(I-Q)$. Each weight integrates to eight
   against $dt/t$. The threshold interval can be empty, in which case
   its log-length has positive part zero. With $R=\alpha/b^2\ge1$,
   the proof gives
   $1+\log(1/b)\le[32(1.8)\sqrt{32/3}+3+\log(128\cdot1.8)]R<197R$.
5. **Sharp order.** In the matching family,
   $\sqrt{p_iq_i}=2\lambda$,
   $\sqrt{p_iq_{i-1}}=\lambda$ for $i\ge1$, and
   $\sqrt{p_0q_{n-1}}=p_0$.
   Thus $D(A)=2n\lambda^2$, $D(B)=(2^n+n-1)\lambda^2$.
   The ratio $D(A)/(D(B)^2\log(1/D(B)))$ tends to
   $32/(9\log 2)$. The universal lower estimate rules out a sequence
   with $D(A)=O(b^2)$ as $b\downarrow0$. The example rules out any
   larger asymptotic order. Neither gives the optimal constant.

## Exact sign lift of the matching family

Use rational entries on uniform finite base sets. Rational group weights
can first be realized by replication. Suppose $AA^*=BB^*$ and
$A^*A=B^*B$. Pick rational $\theta>0$ such that
$\theta(|A_{ij}|+|B_{ij}|)\le1$ throughout. Set
$$
L=\theta(A+B),\qquad R=\theta(A-B).
$$
Then $LR^*+RL^*=0$ and $L^*R+R^*L=0$. The proposed $\theta=1/2$
works universally. For the matching family with $n\ge2$ the nonzero
supports are disjoint, so take $\theta=1$. We apply the lift to the
nonnegative matching matrices **before** balancing.

### Small sign tables with prescribed means

For any finite list of rational means $a\in[-1,1]$ and any
$\varepsilon>0$ there are sign tables of common size $q\times q$
with every row and column mean exactly $a$ and
$\|F_a-aJ\|\le\varepsilon$, where $J$ is all ones and the norm
uses uniform probability. To see this choose a sufficiently large common
multiple $q$ of the denominators of $(1+a)/2$. Take
$F_a(x,y)=\xi_{y-x\bmod q}$. Its normalized singular values are the
moduli of the normalized discrete Fourier coefficients. For independent
signs $\xi$ of mean $a$, the event of the exact prescribed count has
probability at least $1/(q+1)$, since the integral binomial mean is
a mode. The probability of any nonconstant coefficient exceeding
$\varepsilon$ is at most $4q\exp(-q\varepsilon^2/4)$, by the bounded
independent sum inequality on real and imaginary parts. Indeed each
summand before division by $q$ has range of length at most two, hence
centered log moment generating function at most $t^2/2$ by bounding its
second derivative, a tilted variance, by one. For large $q$ the two
desired properties therefore occur together. Fix a table separately for
each mean, including zero.

### Two exact Gram identities

Use independent coordinates $(i,u,x,x')$ on rows and $(j,v,y,y')$ on
columns. Let $Z(u,v)=F_0(u,v)$, $P=(1+Z)/2$, $Q=(1-Z)/2$ entrywise,
$F=F_{L_{ij}}(x,y)$ and $G=F_{R_{ij}}(x',y')$. Form the signs
$$
X=PF+QG,\qquad Y=PF-QG
$$
with pointwise products. For two fixed rows with mask coordinates
$u,\tilde u$, integration over $v$ gives
$$
\mathbb E_v P(u,v)Q(\tilde u,v)
=\mathbb E_v Q(u,v)P(\tilde u,v)
=\frac{1-\mathbb E_v Z(u,v)Z(\tilde u,v)}4.
$$
This coefficient depends only on the two mask coordinates. For each
cross term the means factor over the independent $y,y'$ even after
conditioning on the rows. Thus the row Gram difference is twice this
coefficient times $(LR^*+RL^*)_{i,\tilde i}$. Column balance and
independence of $x,x'$ prove the column identity in the same way.
Only the symmetrized cross products have to vanish. The two individual
cross products can be nonzero, so sharing the mask across base cells
and retaining both row and column balance are important.

Every fine row and column within block $ij$ has respective table mean
$\theta A_{ij}$ or $\theta B_{ij}$. In $X$ the block residual is
$$
P(F-L_{ij})+Q(G-R_{ij})+\theta B_{ij} Z ,
$$
and in $Y$ it is
$P(F-L_{ij})-Q(G-R_{ij})+\theta A_{ij} Z$.
Each product factors as a tensor of operators on separate coordinates.
The masks $P,Q$ have norm $1/2$ by their constant margins, so each
residual has norm at most $2\varepsilon$. The same bound holds
globally by testing each block against the conditional $L^2$ norms of
the two test functions and then applying Cauchy–Schwarz on each base
set. For arbitrary signed bases this proves
$0\le D(X)-\theta D(A)\le2\varepsilon$ and similarly for $Y$.

### Why the objectives can be exact

Suppose a coarse kernel $C$ is nonnegative with every row mean at
least $d>0$ and every column mean at least $e>0$. Let $W$ be its
replication plus a residual $T$ with all within-block row and column
means zero. For signs $f,g$ write $f_0,g_0$ for conditional means
on the coarse classes. The residual pairs only the centered parts,
and $1-ab\ge[(1-a^2)+(1-b^2)]/2$ gives
$$
D(C)-\langle f_0,Cg_0\rangle
\ge\tfrac12 d\|f-f_0\|_2^2+\tfrac12 e\|g-g_0\|_2^2
\ge\sqrt{de}\,\|f-f_0\|_2\|g-g_0\|_2.
$$
Thus $\|T\|\le\sqrt{de}$ forces $D(W)=D(C)$, attained by constant
signs. Both matching matrices have strictly positive margins, so one
sufficiently small choice of $\varepsilon$ works for both. The
argument also applies after multiplying rows and columns by signs
to make the coarse matrix nonnegative, provided the residual still
has the stated cancellation.

Double each side with independent signs $s,t$ and set
$X'=stX$, $Y'=stY$. Both now have zero margins and the same two
Grams as each other. Sign objectives are preserved because testing the
doubled signs induces tests in the original cubes, and opposite copies
realize any original signs. The specific balanced policy
$f=s,g=t$ is optimal for **both**. The binary tables
$U=(J+X')/2$, $V=(J+Y')/2$ are half-regular and have exactly equal
ordinary row and column Grams, since the linear cross terms vanish.
For a balanced same-group recommendation the gain above the half
baseline is $D(X')/2$ or $D(Y')/2$. The unrestricted sign norm of
the raw nonnegative table is simply its density and cannot exhibit
this contrast.

For any rational $0<b\le9/64$, choose
$n=\lfloor\log_2(9/(16b))\rfloor\ge2$ and scale both matching
matrices by $b/b_n\le1$ before lifting. This produces
$D(Y')=b$ exactly and $D(X')=O(b^2(1+\log(1/b)))$. For larger
rational $b\le1$ the same order follows by taking the two tables
equal, using the single coarse entry $b$ and a sufficiently accurate
$F_b$, then doubling. A finite sign objective cannot equal an
irrational target. Small-target examples are distinct and
non-isomorphic because their optima differ.

For general zero-margin matrices of even dimensions, let $D_0$ restrict
both signs to be balanced. To see $D_0\le D\le4D_0$, replace each
maximizing sign vector $x$ by $(x-\bar x)/2$ and use that the
mean-zero slice of the cube is the convex hull of balanced signs.
At a vertex at most one coordinate is fractional, and parity rules
that out. Since $b^2(1+\log(1/b))$ increases on $(0,1]$, the lower
bound transfers to $D_0$ with a factor four loss. In the examples
$D_0=D$ exactly.

## Best leading constant within the matching construction

The geometric example can be improved. For the subclass consisting of
two matching matrices on the same row and column groups, the best
asymptotic coefficient of $b^2\log(1/b)$ is $\mathrm e$. The lift carries
the improved upper bound to binary tables. The subclass lower bound
does not settle the universal coefficient.

For the lower estimate, in normalized group indicators write $A$ as
diagonal with positive values $\lambda_i$ and $B$ as the permuted
matching with the same row values. The column Gram identity makes
$\lambda_i$ constant on each cycle of the permutation $\pi$. Put
$$
s_i=\sqrt{p_iq_i}/\lambda_i,\qquad
t_i=\sqrt{p_iq_{\pi(i)}}/\lambda_i.
$$
Entry bounds give $s_i,t_i\ge1$. Signs on occupied blocks can be
absorbed into the rows for each objective. Thus
$\alpha=\sum\lambda_i^2s_i$, $b=\sum\lambda_i^2t_i$ and
$\sum\lambda_i t_i\le1$ by Cauchy–Schwarz. On each cycle the two
products of the $s_i$ and $t_i$ agree.

Consider a sequence with $\alpha=O(b^2\log(1/b))$ and put
$h=\log(1/b)$. Terms with $t_i<1/(bh^2)$ contribute at most
$\alpha/(bh^2)=o(b)$ to $b$. Among the others some
$\lambda_i\ge(1-o(1))b$, by $\sum\lambda_i t_i\le1$. In its cycle
$C$, using $x\ge\mathrm e\log x$,
$$
\alpha\ge\lambda_i^2\sum_{j\in C}s_j
\ge\mathrm e\,\lambda_i^2\sum_{j\in C}\log t_j
\ge\mathrm e\,\lambda_i^2(h-2\log h).
$$
Any subsequence violating the claimed asymptotic lower estimate
would satisfy the assumed big-O bound.

For attainment choose rational ratios $r_1,\ldots,r_n\ge1$ with
$r_i=r_{n+1-i}$. Define
$$
p_i=p_0(r_1\cdots r_i)^{-2},\quad q_i=p_{n-1-i}
\quad(0\le i<n),\qquad
\lambda=p_0/(r_1\cdots r_n),
$$
with $p_0$ normalizing the masses and empty product one. Use the
same cyclic matching as in the reviewed proof. Now
$\sqrt{p_iq_i}=\lambda r_{i+1}$ and
$\sqrt{p_iq_{i-1}}=\lambda$ for $i\ge1$. The two values are
$\lambda^2\sum r_i$ and $b'=p_0\lambda+(n-1)\lambda^2$.
Take $n=\lfloor h\rfloor$, $r_1=r_n=\lceil\sqrt n\rceil$, and
all interior ratios equal, chosen rational so their common value
makes the full product lie between
$(1-2/\sqrt n)/b$ and $(1-1/\sqrt n)/b$. This is possible for large
$n$ by continuity and density. The interior ratios tend to $\mathrm e$,
so $p_0=1-O(1/n)$ by a geometric sum. Hence $b'\ge b$ eventually
and $\lambda/b,b'/b\to1$. Scale both matrices by $b/b'$. Since
$\sum r_i=(\mathrm e+o(1))h$, the resulting value of $\alpha$ is
$(\mathrm e+o(1))b^2h$. Rational $b$ permits exact sign lifting.

## Stability and passage to graphons

This is an additional deduction from the reviewed proof. Set
$T=1+\log(1/b)$, $\Delta_r=BB^*-AA^*$,
$\Delta_c=B^*B-A^*A$. The same conclusion
$\alpha\ge b^2T/200$ holds on finite probability spaces if either
$$
\|\Delta_r\|_{S_1}+\|\Delta_c\|_{S_1}\le b^2/256
\quad\text{or}\quad
\max(\|\Delta_r\|,\|\Delta_c\|)\le b^2/(256T^2).
$$
Here $S_1$ denotes the sum of singular values, with probability
normalization. These thresholds suffice. I have no optimality result
for the error dependence.

To prove this assume $\alpha<b^2T/200$. Let $e$ be the maximum
operator error, $R=(\alpha+e)/b^2\ge1$. Replace each density in
(1) by $0.995$ times itself plus $0.005$, so both are strictly
positive and one may take $K=1.8$ since
$\pi/(2\operatorname{arsinh}(1))<0.995\cdot1.8$.
Use $L=(8KRb)^{-2}$ throughout. The localization estimates still hold
because $K\alpha\sqrt L\le\tau/2$, and
$\|B\|\le\sqrt{\alpha+e}$ suffices for the tail step.

Write $M_A,N_A$ and $M_B,N_B$ for the two pairs of compressions in
the corner proof. The extra cost on the right of (3) is bounded by
$$
[h(M_B)-h(M_A)]+[h(N_A)-h(N_B)].
$$
Indeed the original proof bounds $h(M_A)-h(N_A)$ from above and
$h(M_B)-h(N_B)$ from below. Taking maximizing projections for
$M_B,N_A$ bounds this cost by the trace-norm sum, or by $e$ times
the sum of their ranks. In the second case these ranks are each at
most the number of singular values of $A$ at least
$z=\tau/\sqrt2$, by compression and $e\le\tau^2/2$.

For any $z>0$ that count is at most $K^2\alpha^2/z^4$. To see it,
repeat the $D+G$ split with product of thresholds
$L'=(z/(K\alpha))^2$. The multiplier at $p=1/2$ has norm at most
$1/2$, giving $\|D\|\le z/2$. Since
$v^2/(1+v)^2\le v/4$ for $v\ge0$,
$\|G\|_{\rm HS}^2\le1/(4L')$. Each right singular vector above
threshold has image under $G$ of norm at least $z/2$. For the
chosen $z$ the sum of the two rank bounds is therefore at most
$2048 K^2\alpha^2/b^4<T^2$. In either case the extra corner cost is
at most $b^2/256$.

Replacing $3/16$ by $47/256$ in the threshold integration gives
$$
T\le\left[32(1.8)\sqrt{512/47}+3+\log(128\cdot1.8)\right]R
<199R.
$$
But $\alpha=Rb^2-e\ge(255/256)Rb^2$ and
$199\cdot256/255<200$, a contradiction.

In particular the **exact** bound extends to measurable bounded kernels
on two probability spaces, including graphons. Approximate both by
conditional expectations on common finite product partitions in
$L^2$. The objectives converge by the $L^2$ bound and the two
operator Gram errors go to zero by continuity of multiplication in
operator norm. For $b>0$ the second tolerance eventually holds, so
the finite weighted proof passes to the limit. Simply assuming Gram
equality of the step averages would have left a gap.

## Boundary cases and a graph consequence

* **One Gram.** For rational $0<b<1$ take $A$ equal to the indicator of
  a row strip of mass $b^2$ and $B\equiv b$. Then $A^*A=B^*B$,
  $D(A)=b^2$ and $D(B)=b$. Transpose for the other side. Doubling
  gives zero margins. Even in signs one can use $\theta=1/2$ and
  $\varepsilon=o(b^2)$ above since the relevant Gram identity lifts
  independently. A logarithmic improvement requires more than a
  shared spectral norm, or even one full Gram.
* **Value versus action.** The sharp family permits the same optimal
  action on both inputs. It directly obstructs uniform value
  estimation from the Grams, even with this action revealed. A
  guarantee about learning an action requires a separate argument.

**A certificate for small distortion.** Compare
[Conlon and Zhao, Theorem 2.2](https://arxiv.org/pdf/1603.03025#page=6)
on vertex-transitive matrices. Let the top singular value $\lambda$
have multiplicity $r$ and use paired singular functions $u_i,v_i$
normalized in the two probability spaces. The Grams determine
$a(x)=r^{-1}\sum_{i=1}^r u_i(x)^2$ and
$c(y)=r^{-1}\sum_{i=1}^r v_i(y)^2$ via the two spectral projections.
Testing the vector Grothendieck inequality with the row vectors
$(u_i(x))_i/\sqrt{r\max a}$ and the corresponding column vectors
gives
$$
\frac{\lambda}{K\sqrt{\max a\max c}}\le D(A),D(B)\le\lambda .
$$
Both functions average to one. In particular, separate transitive
permutation symmetries of the two Grams suffice for a factor $K$
bound, since both projections then have constant diagonal. The two
actions need not be coordinated. Equal degrees alone leave the sharp
family possible.

Here is a consequence for **simple regular undirected graphs**.
Start with the square sign examples $H=X',Y'$ of order $N$ and
take a common balanced symmetric sign table $Z$ of order $k$ with
diagonal $-1$ and arbitrarily small normalized operator norm.
Explicitly, for $a,b\in\mathbb F_2^{2m}$, $s,t\in\{\pm1\}$, set
$Z_{(a,s),(b,t)}=-st(-1)^{\omega(a,b)}$ using the nondegenerate
alternating form $\omega(a,b)=\sum_{i=1}^m(a_i b_{i+m}+a_{i+m}b_i)$.
Character orthogonality gives norm $2^{-m}$. With $J_l$ all ones form
$$
C_H=\begin{pmatrix}
J_N\otimes Z & H\otimes J_k\\
H^\top\otimes J_k & J_N\otimes Z
\end{pmatrix},\qquad G_H=(J_{2Nk}+C_H)/2.
$$
These are adjacency matrices $G_H$ of degree $Nk$ on $2Nk$ vertices.
The two $G_H^2$ agree entry for entry by $ZJ_k=J_kZ=0$ and the two
Grams of $H$. To evaluate $D(C_H)$ conjugate by the signs used in
doubling $H$. The coarse matrix is zero in the two diagonal blocks
and has the nonnegative matching matrix and its transpose across
blocks. Every coarse margin is at least half the original minimum.
The transformed diagonal terms have zero row and column means
within each coarse block since the conjugating signs are independent
of the new $Z$ coordinates. The cross-block residuals still have
this cancellation after conjugation removes the doubling signs.
The total residual has norm at most
$(\|Z\|+2\varepsilon)/2$. Taking both errors small enough, the
exactness argument gives $D(C_H)=D(H)/2$. Thus the order is sharp
even for centered half-regular simple graphs with equal squares.
For the stationary uniform random walk $P_H=G_H/(Nk)$ this says that
the full two-step matrices coincide while
$$
\max_{S,T}|\Pr(V_0\in S,V_1\in T)-\Pr(V_0\in S)\Pr(V_1\in T)|
= D(C_H)/4.
$$
This follows by expanding two signs as $2\mathbf1_S-1,2\mathbf1_T-1$.
The measured quantity is one-step event dependence. There is no
claimed lower bound on the ratio of mixing times.

**Do not substitute MaxCut for the two independent signs.** For
even $l\ge4$ take $J=J_l$, $I=I_l$ and $P$ a perfect-matching
permutation matrix. The two simple $l$-regular graphs
$$
G_+=\begin{pmatrix}J-I&I\\I&J-I\end{pmatrix},\qquad
G_-=\begin{pmatrix}P&J-P\\J-P&P\end{pmatrix}
$$
have identical squares, with diagonal blocks $(l-2)J+2I$ and
off-diagonal blocks $2(J-I)$. On vectors $(x,x)$ both act by $J$.
On $(x,-x)$ they act by $J-2I$ and $2P-J$, respectively.
Their smallest eigenvalues are $-2$ and $-(l-2)$, attained by sign
vectors with $x$ balanced and with $x$ constant respectively.
Consequently their maximum cut fractions are $1/2+1/l$ and
$1-1/l$ by expanding the cut quadratic form. Both optima are
balanced bisections. Thus the analogous lower bound for the
one-sided gain above half fails even among regular simple graphs.

## Closest sources and remaining priority risk

I checked dual projections, incidence matrices and both hypergraph
expansions, common-neighbor squares, graphon spectra and cut norms,
stochastic roots, converse mixing estimates and diagonal factorization.
The distinctions below are my reading of the cited passages.

* [Everett and Borgatti, *Social Networks* 2013, introduction and
  projection section](https://doi.org/10.1016/j.socnet.2012.05.004)
  motivate joint use of the projections. [Kirkland, *Journal of
  Complex Networks* 2018, Corollary 1.1.1 and §2](https://server.math.umanitoba.ca/~kirkland/actor_event_paper_revised.pdf#page=4)
  studies collisions of two independently uniform binary tables and
  develops an algebraic construction. [Kim and Kirkland, *LAA* 2022,
  Corollary 3.10, Example 3.14 and §§4–6](https://arxiv.org/pdf/2304.07868#page=8)
  separate singular-value sign changes from general Gram mates.
  For $n\ge3$ the matching construction uses a cyclic rotation on a
  repeated singular space. Undoing the doubling signs and compressing
  the lifted sign cross products to the block constants recovers this
  nonsymmetric rotation up to scale.
  Treating all mates as sign changes would exclude these examples.
* A direct precedent for a downstream quantity distinguishing exact
  mates is [Aksoy, Amburg and Young, *SIMODS* 2024, §4.2.3,
  Fig. 7 and p. 499](https://sinanaksoy.com/publication/aksoy-2023-scalable/aksoy-2023-scalable.pdf#page=18).
  Their tensor centralities differ. [LaRock and Lambiotte, Definition
  1.3 and Fig. 4(g,h)](https://arxiv.org/pdf/2506.01479#page=3)
  focus on one-projection families and also enumerate exact and
  isomorphic mate pairs within them. Thus the contribution to defend is
  an extremal law for an objective with two free partitions, beyond
  the existence of a task that detects data loss.
* [Hacquard, *TMLR* 2025, pp. 3–4](https://arxiv.org/pdf/2412.15695#page=4)
  infers negligible practical loss from Kirkland's collision estimate.
  A low chance that a second independent draw hits the same fiber gives
  no such conclusion by itself. For example, a uniform partition of
  $2m$ inputs into $m$ pairs has collision probability $1/m$ although
  every input has a distinct mate. Conversely, this worst-case theorem
  cannot show practical loss is common either.
* [Azogagh et al., §4.2 and Fig. 3](https://arxiv.org/pdf/2412.02329#page=6)
  use the term *co-square* for graphs with the same labeled adjacency
  square. [Higham and Lin, *LAA* 2011, §§2 and 4](https://www.maths.manchester.ac.uk/~higham/papers/hili11.pdf)
  study existence, multiplicity and types of stochastic roots. A
  positive semidefinite self-adjoint root would be unique. The graph
  construction above allows negative eigenvalues.
* [Borgs et al., *Annals of Mathematics* 2012, §6.3](https://annals.math.princeton.edu/wp-content/uploads/annals-v176-n1-p02-p.pdf#page=62)
  address spectral convergence and give a counterexample to a
  converse. [Nikiforov, Theorem 3](https://arxiv.org/pdf/0912.0336#page=3)
  and [Janson, Lemma E.6](https://arxiv.org/pdf/1009.2376#page=63)
  give the one-kernel spectral versus cut estimates behind the
  elementary quadratic comparison. The logarithm in
  [Bilu and Linial, Corollary 5.1](https://arxiv.org/pdf/math/0312022#page=21)
  concerns discrepancy divided by $\sqrt{|S||T|}$. Here the
  normalization is by the ambient product and both labeled Grams
  constrain the comparison. The finite diagonal factorization itself
  is classical, as stated in [Tropp, Theorem 5.3](https://arxiv.org/pdf/0806.4404#page=8).
* The [survey certificate](survey-design.md) is related to the walk
  matrix reconstruction in [Liu and Siemons](https://arxiv.org/pdf/1911.00062#page=1).
  Here if $H=X^\top X$ and $K=XX^\top$, then
  $XH^j\mathbf1=K^j\operatorname{diag}(K)$ for binary $X$.
  Thus the data fix the action on the span of the positive powers,
  and $X$ vanishes on $\ker H$. The proposed rank test follows
  directly. A random simple graph result for an ordinary adjacency
  walk matrix would require a separate argument for rectangular
  fixed-row-weight incidence tables.

I did not locate a two-Gram extremal comparison for this normalization
in those sources. The terms *Gram mates* and *co-square* cover only
some of the relevant literature. An operator inequality phrased in
terms of equal left and right absolute values, or a result on
dependence coefficients of self-adjoint roots, could still overlap.
This review does not establish priority.

## Small reproducible checks

Root uv lock at `a654dde`. All data below are deterministic integer
arrays, with no split or training. The tiny lift checks exact algebra,
including a nonsymmetric cross product. Its chosen tables need not
have small norm. The cut check enumerates all signs for the final
counterexample at $l=4,6,8$. The maximum cut fractions were
$(3/4,3/4)$, $(2/3,5/6)$ and $(5/8,7/8)$, respectively.

```bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --locked python - <<'PY'
from itertools import product
import numpy as np

for l in (4, 6, 8):
    J = np.ones((l, l), dtype=np.int64)
    I = np.eye(l, dtype=np.int64)
    P = I[np.arange(l) ^ 1]
    A = np.block([[J-I, I], [I, J-I]])
    B = np.block([[P, J-P], [J-P, P]])
    assert np.array_equal(A @ A, B @ B)
    x = np.array(list(product((-1, 1), repeat=2*l)))
    assert [((x @ G)*x).sum(1).min() for G in (A, B)] == [-4*l, -2*l*(l-2)]

q = 4
i, u, x, r = np.indices((3, q, q, q)).reshape(4, -1)
A = np.eye(3, dtype=np.int64)
B = np.roll(A, 1, axis=1)
def table(d, v):
    # Each row and column mean is d/2.
    return np.where((v[None, :]-v[:, None]) % q < 2+d, 1, -1)
Z = table(0, u)
F = table((A+B)[np.ix_(i, i)], x)
G = table((A-B)[np.ix_(i, i)], r)
X = np.where(Z == 1, F, G)
Y = np.where(Z == 1, F, -G)
assert not np.array_equal(X @ Y.T, Y @ X.T)
for C, H in ((A, X), (B, Y)):
    W = H.reshape(3, q**3, 3, q**3)
    assert np.all(2*W.mean(3) == C[:, None, :])
    assert np.all(2*W.mean(1) == C[:, :, None])
def lift(H):
    return (1 + np.kron([[1, -1], [-1, 1]], H)) // 2
U, V = lift(X), lift(Y)
for S, T in ((X, Y), (U, V)):
    assert np.array_equal(S @ S.T, T @ T.T)
    assert np.array_equal(S.T @ S, T.T @ T)
assert all((H.sum(a) == 192).all() for H in (U, V) for a in (0, 1))
PY
```
