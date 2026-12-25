# How many orders of labeled intersections suffice?

25 December 2026 · [Question](README.md) · [Earlier two-Gram proof](paper.pdf) · Theory and synthetic checks only

For a binary table on even-sized sets of users and items, write $\Delta$
for its maximum absolute improvement over uniform recommendations
using two balanced groups on each axis, in the normalization of
[the earlier study](paper.tex). Opposite group names give the same
policy. A labeled intersection of order $j$ specifies the number of
items approved by a particular set of $j$ users, or the number of
users approving a particular set of $j$ items. We keep the identity
of each set in the observation. Knowing all these counts through
order $t$ is equivalent by expansion to knowing all joint binary
histograms through that order on the specified axis. Dimensions
are always known.

**Result.** Let $t\ge2$, $d=\lfloor t/2\rfloor$. If two tables $X,Y$
have equal intersections through order $t$ for just the item sets,
then
\[
 |\Delta(X)-\Delta(Y)|\le \frac{4}{\pi(2d+1)}.
\]
For every such $t$ there are square binary tables $X_+,X_-$, with
all row and column means $1/2$, having equal intersections through
order $t$ **on both axes**, for which
\[
 \Delta(X_+)-\Delta(X_-)> \frac{1}{576t},\qquad
 \Delta(X_+)>(1+2/63)\Delta(X_-).
\]
Both values have order $1/t$. They even have the same unique
maximizing split, up to simultaneous reversal. Each side needs
at most $\exp(C t)$ vertices for an absolute constant $C$. Conversely
each side must have at least $2^t$ vertices if the values differ
under both summaries.

All constants here are sufficient. The additive order and the
order of the logarithm of the smallest possible side length are
sharp. The factor comparison concerns the existence of a fixed
relative ambiguity at arbitrarily high orders. The worst relative
ambiguity at each $t\ge4$ is a separate question.

**Bounded deterministic errors.** If every joint histogram cell
probability is within $\delta$ individually, observing every order
still leaves minimax absolute error $\Theta(1/\log(1/\delta))$.
If instead each entire histogram through order $R$ is within
$\delta$ in total variation, the error has order
$\delta+1/R+1/\sqrt{R\log(1/\delta)}$. These are uniform results
over unrestricted finite input sizes. The lower bounds apply
when both axes and a common unique optimum are given.

## Why the additive upper bound needs only one axis

With balanced item signs $y$ and $M$ items let
$Z_i=M^{-1}\sum_j X_{ij}y_j$. These numbers lie in
$[-1/2,1/2]$. The optimum over balanced user signs equals
$\min_{|c|\le1/2}\mathbb E_i|Z_i-c|$. Assign the positive signs
to the top half and take any median. The first $t$ moments of
$Z$ are known for every fixed $y$. Repeated indices in the moment
expansion reduce by binarity.

Truncating the cosine series
\[
 |\cos u|=\frac{2}{\pi}+\frac4\pi
           \sum_{j\ge1}\frac{(-1)^{j-1}\cos(2ju)}{4j^2-1}
\]
at $j=d$ gives a degree $2d$ polynomial in $\cos u$ approximating
absolute value on $[-1,1]$ within $2/[\pi(2d+1)]$. The coefficients
follow by product-to-sum integration on $[0,\pi/2]$. The series
converges absolutely and the tail estimate follows from a telescoping
sum. Apply the polynomial to $Z-c$. Its expectation agrees on the
two tables, so the two absolute-deviation functions differ by at
most twice the approximation error. Taking the minimum over $c$
and maximum over $y$ preserves that bound.

## A positive mean whose hidden sign survives

Set $h=d-1$, $L=64d$, $g=1/(32d)$. Use $d+1$ distinct positive
nodes
\[
 z_0=1/32,\qquad z_1=1/4,\qquad z_{k+1}=k\quad(1\le k\le h).
\]
Take signed weights
\[
 w_i=\frac{z_0\prod_{j\ne0}(z_0^2-z_j^2)}
             {z_i\prod_{j\ne i}(z_i^2-z_j^2)},\qquad w_0=1 .
\]
For any polynomial $P$ of degree at most $d-1$, Lagrange
interpolation on the $z_i^2$ and comparison of the degree $d$
coefficients give $\sum_i w_i z_iP(z_i^2)=0$.
Select $i$ with probability proportional to $|w_i|$. Put
$S=z_i/d$, $\kappa=\operatorname{sign} w_i$. Then
\[
 S\ge g,\quad \mathbb E[\kappa S^j]=0\quad
      (j \text{ odd},\, 1\le j\le t-1),\quad
 \mathbb E S<3g,\qquad \mathbb E\kappa>2/3.                 \tag{1}
\]
For odd $t=2d+1$ the largest relevant odd power is $2d-1$.
All means are realizable by sign words of length $L$, since
$L(1+S)/2=32d+32z_i$ is integral.

For the quantitative assertions,
\[
 |w_1|\le \tfrac18\exp\!\left(\sum_{k=1}^h(15k^2)^{-1}\right)
              <1/6,\qquad
 |w_{k+1}|\le \frac{2}{32\cdot15\,k^3}.
\]
In the second bound separate the two small nodes and use
\[
 \prod_{\substack{1\le l\le h\\l\ne k}}
 \frac{l^2}{|l^2-k^2|}
 =\frac{2(h!)^2}{(h-k)!(h+k)!}\le2.
\]
Thus $\sum_{i>0}|w_i|<1/6+1/120=7/40$ and
$\sum_i z_i|w_i|<1/32+1/24+1/120<3/32$.
Equation (1) follows.

## Blocks with exact margins

Every space below is finite with rational probability masses.
The draws described here specify a uniform list after replication.
Both tables use exactly the same spaces, names and multiplicities.
All operator norms use the probability $L^2$ convention of the
earlier study.

**A word spread across many positions.** Given $S$ choose a sign word
$W$ uniformly among all words of length $L$ and mean $S$.
Choose $B=\lceil16/[g^2(L-1)]\rceil$ block indices. Independently
of $W,S$ use pairwise independent uniform cyclic shifts $s_b$
modulo $L$. For instance, represent the $B$ names by distinct
binary strings $b$ of length $a=\lceil\log_2 B\rceil$ and put
\[
 s_b=v_0+\sum_{j=1}^a b_j v_j\pmod L
\]
with independent uniform residues $v_0,\ldots,v_a$. Any two names
differ at some coordinate with coefficient difference $\pm1$, so
their pair of shifts is uniform even for composite $L$.

Define the random sign at position $q=(b,j)$ by
$Z_q=W(j+s_b)$. For each realization its average over uniform
positions equals $S$, while for each fixed $q$ its conditional
expectation given $S$ also equals $S$. The kernel from realizations
to positions with entries $Z_q-S$ has zero margins and operator norm
at most $1/\sqrt{B(L-1)}\le g/4$. Indeed, conditional on $S$, one
block has covariance
\[
 (1-S^2)\frac{L}{L-1}\left(I-\frac{\mathbf1\mathbf1^\top}{L}\right)
\]
by exchangeability and exact mean. Distinct blocks have zero
cross covariance by pairwise independence of shifts given the
base word. The squared operator norm is the norm of the mean
covariance divided by $BL$.

For every fixed odd list of positions $q_1,\ldots,q_j$, $j\le t-1$,
\[
                      \mathbb E[\kappa Z_{q_1}\cdots Z_{q_j}]=0 .      \tag{2}
\]
Condition first on all shifts. The product reduces to an odd number
$r\le j$ of distinct base word positions. Given $S$, its expectation
is a polynomial of degree at most $r$ in $S$. For instance with
$P=L(1+S)/2$ this is
\[
       \left(\binom Lr\right)^{-1}\sum_{\ell=0}^r
       (-1)^{r-\ell}\binom P\ell\binom{L-P}{r-\ell}.
\]
It is odd by interchanging the two signs. Apply (1). The repeated use
of the same base word keeps the alphabet of realizations small. The
pairwise independent shifts need no higher independence.

**A regular sign matrix.** For each side take
$u=(a,x)$ uniform on $(\mathbb Z/L)^{r+1}$ with
$r=\lceil2\log_2(4/g)\rceil$. With $s$ a fixed sign word of mean
$g$ on $\mathbb Z/L$, put
\[
                F((a,x),(b,y))=s(a+b+\langle x,y\rangle).
\]
It has row and column means $g$ and $\|F-g\|_{2\to2}\le g/4$.
Expand $s$ in cyclic characters. Each nonconstant mode $k$ acts
between its own two orthogonal frequency spaces on the first
coordinate, with Fourier coefficient of magnitude at most one.
On the remaining $r$ coordinates its kernel is
$\exp(2\pi\mathrm i k\langle x,y\rangle/L)$. Multiplying by the
adjoint yields the indicator of $x=x'$ modulo $L/\gcd(k,L)$ in
each coordinate, because the average character is zero unless the
frequency vanishes. This positive block kernel has row mean
$(\gcd(k,L)/L)^r\le2^{-r}$. Taking square roots and the maximum
over nonzero modes gives the stated norm.

## The two tables

On each axis take an anchor of mass $3/4$, carrying a uniform
position $q$, and a special part of mass $1/4$, carrying a word
realization $(S,\kappa,W,(s_b)_b)$ as above. Every point on either
side also carries an independent coordinate for the regular sign
matrix. Use identical coordinates and supports for both versions.
With $u,v$ denoting the respective regular coordinates the sign
kernel $A_\pm$ has blocks
\[
\begin{array}{c|cc}
 &\text{anchor }q' & \text{special } (S',\kappa',Z')\\ \hline
\text{anchor }q       & F(u,v)     & Z'_q\\
\text{special } (S,\kappa,Z)& Z_{q'} & \pm\kappa\kappa'F(u,v).
\end{array}                                                        \tag{3}
\]
Double each row and column by independent orientations
$\eta,\tau\in\{-1,1\}$ of equal mass. The binary entries are
\[
                X_\pm((i,\eta),(j,\tau))
                  =\tfrac12(1+\eta\tau A_\pm(i,j)).
\]
Every row and column is now exactly half ones.

**Matching all stated observations.** Fix a list of at most $t$
labeled columns and average the product of their centered signs
$2X_\pm-1$ over rows. Odd lists vanish by the random row orientation.
For even lists row orientation disappears and the chosen column
orientations give a common sign. Anchor rows see no difference.
On special rows the switch can matter only if the number of
special columns is odd. Then the number of anchor columns is
also odd, between one and $t-1$. The product on these rows is a
common function of fixed column coordinates and the independent
regular row coordinate, times $\pm\kappa$ and the odd list of
anchor-position signs. Equation (2) makes its average zero.
Exchanging rows and columns gives the same proof, since $F$ is
symmetric and the axes have identical laws. All joint histograms
through order $t$ agree, by expanding products of their individual
binary indicators. This argument permits repeated coordinates,
including points replicated to clear rational masses.

**The optimum and uniqueness.** Replace each $F$ in (3) by $g$
and each $Z$ by $S$, obtaining a kernel $P_\pm$. The residual
$T_\pm=A_\pm-P_\pm$ has zero row and column means in each block
and operator norm at most $g/4$. Indeed its four conditional
block norms have this bound, by the preceding constructions.
The factors $\kappa,\kappa'$ have magnitude one. Extra independent
coordinates can be averaged out in any test by Jensen. Summing
each conditional bound times the two block masses times the
conditional $L^2$ norms on the two sides, followed by
Cauchy--Schwarz, gives the claimed global bound.

Take any row and column signs $f,h$ on the undoubled lists.
Their disagreement mass is
$D=\Pr\{f(i)\ne h(j)\}$ under independent uniform draws. Write
$D_{aa},D_{as},D_{sa},D_{ss}$ for its four contributions, already
weighted by the block masses. Then
\[
        D_{ss}\le \tfrac13(D_{as}+D_{sa})+\tfrac19 D_{aa}
                 \le\tfrac13(D-D_{ss}).
\]
In fact compare the two special signs by passing through a fresh
anchor column sign and a fresh anchor row sign. At least one of
the three comparisons must fail if the endpoints disagree. Apply
the union bound conditional on the endpoints being special and
multiply by $1/16$.

Since $P_\pm$ is at least $g$ outside the last block and at least
$-g$ inside, the loss from departing from constant positive signs
on this kernel is at least $2g(D-2D_{ss})\ge gD$. For the residual
write $p=\Pr(f=-1)$ and $q=\Pr(h=-1)$. Then
\[
 |\langle f,T_\pm h\rangle|
 \le 4\|T_\pm\|\sqrt{p(1-p)q(1-q)}
 \le 2\|T_\pm\|D\le gD/2
\]
by centering both signs and $D=p(1-q)+q(1-p)$. The loss is
strict whenever $D>0$. Thus only the simultaneous constant signs
achieve the maximum. Independent row and column draws with full
support justify the implication from $D=0$ to constancy.

For any two balanced sign assignments on the doubled binary table,
their gain equals half the undoubled sign form evaluated at the
two half-differences of their labels on opposite copies. These
half-differences belong to the two unit boxes. They can be realized
as the expectations of independent random sign vectors on the
two sides. If they attain the maximum, the product of their supports
must lie in the two simultaneous constant pairs. Such a product
can contain only one pair. Conversely the two orientation assignments
and their simultaneous reversal are balanced and realize those two
pairs. Thus the optimal split including all copies is common and
unique up to reversal.

Taking the block mean in (3) yields exactly
\[
               \Delta(X_\pm)=
               \frac{9g+6\mathbb E S\ \pm g(\mathbb E\kappa)^2}{32}.
\]
Both values are positive and at most $7g/8$. Their difference is
$g(\mathbb E\kappa)^2/16>g/36\ge 1/(576t)$, proving both stated
comparisons. The ambiguity concerns the **value** when the best
split has even been disclosed. This pair itself requires no choice
between its optimal policies.

## Finite side lengths

**Necessary size.** A nonzero signed measure on a Boolean cube with
zero joint moments through order $t$ has support size at least
$2^{t+1}$. At order zero it has total mass zero, so at least two
points. Split on any coordinate varying on the support. Both slices
are nonzero and vanish through order $t-1$ on the remaining
coordinates, by multiplying tests by the coordinate or its
complement. Induct. Applied to the difference of the two empirical
row distributions, this forces at least $2^t$ rows on either
table whenever that difference is nonzero. Identical distributions
amount to a row permutation and force identical optima. The
transpose gives the analogous item bound. This also provides the
exact-recovery implication for the value when either side is
strictly smaller than $2^t$ and both summaries are available.

**Sufficient size.** Here is a bound that accounts for rational
multiplicities. Set $\ell_i=32z_i$, integers $1,8,32,64,\ldots,32h$,
and
\[
 U=\operatorname{lcm}(1,\ldots,L),\qquad
 R_i=\ell_i\prod_{j\ne i}|\ell_i^2-\ell_j^2|,\qquad
 C=32^{2h}(h!)^2 U^7 .
\]
The elementary bound $\log U=O(L)$ follows by dyadic doubling.
Indeed the least common multiple through $2n$ divides the one
through $n$ times $\binom{2n}n$. Every new prime power in
$(n,2n]$ contributes one in the factorial valuation formula,
and at most one new power per prime occurs at a step. Also
$\binom Lk\mid U$ for every $k$, since each prime power in
the valuation formula contributes at most one.

All $R_i$ divide $C$. For each progression $\ell_i\pm32k$,
$1\le k\le h$, omit the matching index when present and take
absolute values. For odd primes $p$, at most
$\lfloor h/p^e\rfloor+1$ terms are divisible by $p^e$ for each
$p^e\le L$. Larger powers cannot divide a nonzero term.
Thus the valuation of this product is at most that in $h!U$.
For $p=2$, if $32\mid\ell_i$ first take out $32$ from each
term and use the same argument on the residual progression of
step one. If $\ell_i$ is $1$ or $8$, the power of two in each
term is at most eight. The two progressions therefore divide
$32^{2h}(h!)^2 U^2$ jointly. The factor $\ell_i$ and the at
most four sums and differences from the two small nodes divide
$U^5$ jointly. This proves the claim, including $h=0$.

Consequently $C/R_i$ are positive integers with ratios to the
first equal to $|w_i|$. Since
$R_0\ge63\cdot31^{2h}(h!)^2$ and $\sum_i|w_i|<2$, their sum
is at most $2(32/31)^{2h} U^7/63=\exp(O(t))$.
For each selected node, represent the uniform word slice by $U$
slots, repeating every word equally often. Generating the shifts
uses $L^{a+1}$ slots and the regular matrix uses $L^{r+1}$.
Both are $\exp(O(\log^2(2t)))$ since $B=O(t)$ and $r=O(\log t)$.
The anchor part uses $BL$ choices of position in addition to the
regular coordinate. Taking common multiples by a product suffices
to make its size three times the special size. Doubling the final
lists costs another factor two. Both axes have the same size
$\exp(O(t))$ as asserted.

## Finite precision, even with every order available

Here the reported number for each **cell** of every labeled joint
histogram on both axes, including arbitrarily large orders, has a
deterministic additive error at most $\delta$ in probability units.
The entire histogram need not have total variation error $\delta$.
Allow any dimensions and unlimited computation. The minimax absolute
error for estimating $\Delta$ is of order $1/\log(1/\delta)$ as
$\delta\downarrow0$. This remains true if we only receive the
all-ones intersection probabilities on one axis, or even if we
receive a common unique optimal split along with all the two-sided
noisy histograms. For the latter, the upper bound ignores the split.
Throughout the precision results, the error criterion is a uniform
absolute guarantee on any compatible table. The two-input lower
bounds work also for worst expected absolute error of randomized
procedures.

**Upper bound.** Retain the polynomial for $|Z-c|$ above with any
$d\ge1$. In the Boolean variables of one row the linear form $Z-c$
has coefficient absolute sum at most $3/2$. For the Chebyshev
polynomials $T_j$, the coefficient absolute sum of $T_j(Z-c)$ is at
most $4^j$ by the recurrence $T_{j+1}=2T_1T_j-T_{j-1}$. Reducing
powers of Boolean variables cannot increase this sum. The absolute
cosine coefficients, including the constant, sum to $4/\pi<2$.
Thus substituting supplied intersection probabilities for the means
of every monomial costs at most $2\delta 16^d$ in addition to
$2/[\pi(2d+1)]$ in approximation error. These bounds are uniform
over balanced item signs and permitted centers $c$, so minimizing
and maximizing the resulting expression gives the same error
bound. Take $d=\lfloor\log(1/\delta)/(2\log16)\rfloor$ for
sufficiently small $\delta$. Repeated indices never require a set
larger than the item universe.

**Lower bound.** Use (3) at $t=2d$. The probabilities of any
particular pattern on any subset of columns differ by at most
$\exp(-d/8)$ between the two tables. To see this, condition on a
special row, all shifts and its regular coordinate. Anchor rows are
already identical. If no special column is present, the two tables
are still identical. Otherwise the special columns either impose
inconsistent demands in both versions or prescribe just one
condition $\pm\eta\kappa=\rho$ with $\rho$ fixed given the
conditioning and the desired pattern. The anchor columns likewise
give inconsistent demands or prescribe
$\eta W_{j_l}=\rho_l$ at $r$ distinct base word positions, with
all $\rho_l$ fixed.

If $r\le2d-1$, subtract the probabilities of the two versions and
average over the uniform row orientation. The required difference
is
\[
 \rho\,\mathbb E\left[
     \eta\kappa\prod_{l=1}^r(1+\rho_l\eta W_{j_l})/2^r\right].
\]
Averaging the orientation kills all except odd subsets of the word
positions. These terms vanish by (1) and the conditional polynomial
argument proving (2).

If $r\ge2d$, consider only the first $2d$ word constraints and fix
the orientation. Whenever $S\le1/2$, the probability of each
successive prescribed sign, with a fixed-size slice sampled without
replacement, is at most $(3L/4)/(L-2d)=24/31$. The probability of
$S>1/2$ is at most $\exp(-d/8)/120$. Indeed in the bound on
$|w_{k+1}|$ we can keep the factorial ratio
\[
 \frac{(h!)^2}{(h-k)!(h+k)!}
     =\prod_{j=1}^k(1-k/(h+j))
     \le \exp(-k^2/(h+k))\le\exp(-d/8)
                       \quad(k>d/2).
\]
For $d=1$ this tail is empty. Thus each version assigns conditional
probability at most $(24/31)^{2d}+\exp(-d/8)/120$ to the pattern.
The special mass $1/4$ gives the stated unconditional bound for
their absolute difference. Transposition handles the other axis.

Taking $d=\lceil8\log(1/\delta)\rceil$, the exact report of the plus table
is valid for either input under the stated error model. The two
optima differ by more than $1/(1152d)$, and their optimal splits
are identical. At least half the difference is unavoidable under
absolute error. The side lengths here are at most a fixed power of
$1/\delta$ by the preceding counting argument. Dimensions matter.
If $\delta$ is less than half an individual count in probability
units, rounding can recover that exact count.

**First separating order for the constructed family.** More
precisely, intersections agree through order $2d+1$ after doubling.
To distinguish the pair at order $2d+2$, choose $2d+1$ distinct
anchor positions within one shift block, and one special column.
Use all positive column orientations. The switched part of the
centered joint moment is proportional to
$\mathbb E[\kappa W_{j_1}\cdots W_{j_{2d+1}}]$ with nonzero
multiplier because the regular coordinate has mean $g$ against
a fixed regular column. The conditional product is an odd
polynomial with leading coefficient $L^{2d+1}/(L)_{2d+1}$,
where $(L)_r=L(L-1)\cdots(L-r+1)$. This follows by expanding the
hypergeometric formula above. The lower odd terms cancel and
$\mathbb E\kappa S^{2d+1}\ne0$ by interpolation of the degree $d$
monomial on the squared nodes. Hence this particular moment
differs, and so does its all-ones intersection since all
lower-order moments agree.

## Total variation error on each histogram

This section changes the error model. Assume we get a probability
distribution within $\delta$ in total variation of **each entire
joint histogram** through order $R$, $R\ge2$, $0<\delta\le1/4$.
We count every distinct set up to that size. No consistency assumptions on supplied distributions are needed
for the estimator. Every lower bound permits using as observed data
the exact histograms of one of the two candidate tables. Thus these
adversarial errors can respect all integer counts and consistency
conditions of a single table.

The uniform minimax order for estimating $\Delta$ over arbitrary
finite tables is
\[
             \delta+\frac1R+\frac1{\sqrt{R\log(1/\delta)}} .          \tag{4}
\]
The upper bound uses only item sets. The lower bound applies on
half-regular square binary tables even with both axes and the same
unique optimal split given. This also gives order $\delta$ under
the stronger model supplying **every** histogram in total variation.
For that assertion the upper bound may take $R$ as large as desired
by repeating indices, and the first construction below works at
all orders. The model is deterministic bounded error. In particular
there is no assumption of independent noise across the histograms.

### Upper bound by a known transformation of each supplied histogram

Fix balanced $y$ and $|c|\le1/2$. Draw $R$ independent uniform item
indices with replacement. Draw one pattern of responses on their
distinct set using the supplied distribution. For each index $j$
and its response $x$, make a fresh sign of conditional mean
$y_j(x-1/2)-c\in[-1,1]$, using the same response but new randomness
at repeated indices. With the true distributions this is equivalent
to first choosing one uniform row $i$, then generating $R$
independent signs of common mean $Z_i-c$ using independent indices.
This uses $\sum_j y_j=0$. With supplied distributions the count of
positive signs has a law within $\delta$ in TV of this mixture of
binomials by contraction and averaging. The calculation may take
an exact expectation over all randomizations.

For $0\le j\le R/2$, write $T_j(2p-1)$ in the degree-$R$ Bernstein
basis, that is, as $\mathbb E_p b_j(K)$ with $K\sim\mathrm{Bin}(R,p)$.
There is an absolute constant $C$ with
\[
                        \max_k |b_j(k)|\le C\exp(2j^2/R).               \tag{5}
\]
For completeness the coefficients are the degree-$k$ coefficients
of $(1+z)^R T_j((z-1)/(z+1))$ divided by $\binom Rk$.
The endpoints are immediate. For $0<k<R$, take
$p=k/R$, $\rho=p/(1-p)$, $z=\rho\exp(\mathrm i\theta)$.
The identity
\[
 (1+z)^j T_j((z-1)/(z+1))
             =\tfrac12[(\sqrt z+\mathrm i)^{2j}
                          +(\sqrt z-\mathrm i)^{2j}]
\]
follows from the cosine formula or the Chebyshev recurrence.
With $\nu=2\sqrt{p(1-p)}|\sin(\theta/2)|$, the polynomial whose
coefficient we seek has magnitude, divided by $(1+\rho)^R$,
bounded by
\[
     (1-\nu^2)^{(R-j)/2}(1+\nu)^j
                  \le \exp(-R\nu^2/8+2j^2/R).
\]
Its average absolute bound on the circle is therefore at most
$C\exp(2j^2/R)/\sqrt{1+Rp(1-p)}$, in the same units, since
$|\sin(\theta/2)|\ge|\theta|/\pi$ on $[-\pi,\pi]$.
Apply Cauchy's coefficient formula. The remaining denominator
$\binom Rk\rho^k/(1+\rho)^R$ is the binomial probability at its
integer mean, at least $c_0/\sqrt{1+Rp(1-p)}$ for an absolute
$c_0>0$. Indeed that point is a mode, and Chebyshev's inequality
puts at least $3/4$ of the mass within two standard deviations
of it. This proves (5).

Use the polynomial for absolute value through degree $2d\le R/2$.
Its Bernstein coefficients have maximum absolute value
\[
        O\!\left(1+\frac{\exp(8d^2/R)}{\sqrt R}\right).
\]
To see this, apply (5) to the terms of index $j\le\sqrt R$
in the Chebyshev basis and sum their absolutely summable
coefficients. All larger indices together have coefficient
absolute sum $O(1/\sqrt R)$ before the change of basis.
The error in estimating the absolute deviation is therefore at
most
\[
        O\!\left(\frac1d+\delta+
                       \frac{\delta\exp(8d^2/R)}{\sqrt R}\right).
\]
Take $d$ to be the integer part of
$\min(R/4,\sqrt{R\log(1/\delta)}/4)$. If this is zero, the
trivial bound suffices since the integer $R$ is then bounded.
Otherwise the final term is at most $O(\sqrt{\delta/R})$,
absorbed in (4). Take the minimum over centers and maximum over
balanced signs. The preceding bound was uniform, giving the upper
bound in (4) without any dependence on dimension.

### Two lower bounds

The exact construction already gives the $1/R$ term.
To see the $\delta$ term independently of $R$, take
$n=\lceil1/\delta\rceil$, $h=\lfloor n/4\rfloor$. Use undoubled
sign arrays on $0,\ldots,n-1$ with
\[
  A(i,j)=1-2\mathbf1\{i+j<h\},\qquad
  B(i,j)=1-2\mathbf1\{i+j<h-1\}.
\]
Then double by orientations as before. The entire empirical row
distributions are within $1/n$ in TV, because row $i$ of $B$
equals row $i+1$ of $A$ for $i<n-1$ before doubling and can be
paired with the same orientation after doubling. By symmetry the
same holds for columns. Projection gives this bound at every order.
All negative entries before doubling lie in the first $h$ rows
and columns, each a set of mass at most $1/4$. The disagreement
argument for (3) with these as special sets, $g=1$ and no
residual, proves common unique optimality. Their gains differ by
$h/n^2\gtrsim\delta$. The exact report of $A$ is permitted for either
table.

### An analytic estimate for the remaining lower bound

Suppose $f$ takes values in $[-1,1]$ on $R$ signs. Let $P(s)$
be its expectation on independent signs of mean $s$. For integer
$\sqrt R\le d\le R/2$ there exists a polynomial $Q$ of degree
at most $2d-1$ with
\[
        \max_{-1\le s\le1}|P(s)-Q(s)|\le 5\exp(-d^2/(2R)).             \tag{6}
\]
If $P$ is odd we can take $Q$ odd. Here the constants have no
polynomial prefactor in $R$, important around degree $\sqrt R$.

To prove (6), consider the finite Fourier series
$H(u)=P(\cos u)$. At real $u,v$, summing the moduli of the sign
probabilities gives
\[
 |H(u+\mathrm i v)|\le
 \left(\frac{|1+\cos(u+\mathrm i v)|+
                 |1-\cos(u+\mathrm i v)|}{2}\right)^R
            =(\cosh v)^R\le\exp(Rv^2/2).
\]
The equality uses the half-angle formulas. For positive frequencies
let $a_j=\min(1,(j-d)_+/d)$. Keep the fraction $1-a_{|j|}$ of
each nonzero Fourier coefficient, and keep the constant unchanged.
The result is an even trigonometric polynomial of degree at most
$2d-1$, hence a polynomial in $\cos u$. For $v=d/R$ the discarded
positive frequencies are given by convolving $H(u-\mathrm i v)$
with the kernel
\[
 \sum_{j\ge1} a_j z^j
            =\frac{z^{d+1}(1-z^d)}{d(1-z)^2},\qquad
                          z=\exp(-v+\mathrm i u).
\]
The kernel's mean absolute value is at most
$2e^{-(d+1)v}/[d(1-e^{-2v})]$ by integrating the geometric
series for $|1-z|^{-2}$. Since $0<v\le1/2$,
$1-e^{-2v}\ge v$, and $dv=d^2/R\ge1$, this is at most
$2e^{-dv}$. Use the reflected shift for negative frequencies.
The two discarded parts have total norm at most
$4e^{-dv+Rv^2/2}$, giving (6). Taking the odd part preserves the
bound for an odd target.

### Lifting the noisy mixture test to both axes

Set $d=\lceil\sqrt{2R\log(20/\delta)}\rceil$. If $d>R/2$ the
$1/R$ example already suffices for the last term of (4), up to
an absolute constant. Otherwise take the nodes and weights in
(1) for $t=2d$. Replace the word construction by a single uniform
fixed-mean slice of length $L'$ a multiple of $L$ satisfying
\[
                  L'\ge 1+64/g^2+8R^2/\delta .
\]
Use only this one block, and keep the original regular matrix.
The mixed-block residual has norm at most $1/\sqrt{L'-1}\le g/8$
by the same covariance computation. Word means and the weight
law are unchanged. Thus (3) gives exactly the same gains and the
same force for uniqueness.

Consider an arbitrary event on the answers to a fixed set of at
most $R$ columns. If the row is special, condition on its regular
coordinate. Its special-column responses are deterministic
functions of the single sign $\pm\eta\kappa$ under the two
versions. Its anchor-column responses are deterministic functions
of $\eta W$ on at most $R$ distinct word positions. Hence the event
has an indicator of the form $f(\eta W,\pm\eta\kappa)$ on the
selected bits. Define $H(w)=f(w,1)-f(w,-1)$. The difference of
probabilities after averaging $\eta$ is
\[
                      \mathbb E\big[\kappa\,
                           (H(W)-H(-W))/2\big].                          \tag{7}
\]
The expectation remaining here averages $S,\kappa$ and the selected
word positions. The function multiplying $\kappa$ has magnitude at
most one and is odd under global sign reversal.

Given $S$, sampling at most $R$ distinct positions in a uniform
slice differs in TV by at most $\binom R2/L'$ from independent
signs of mean $S$. Couple sampling with and without replacement
until the first repeat. The expectation in (7) changes by at most
$R^2/L'\le\delta/8$. Under the independent law the conditional
expectation of the odd function is an odd polynomial in $S$.
Use (6), padding by ignored signs as necessary. Its approximant
vanishes after multiplication by $\kappa$ and averaging, by (1).
The error is at most $5\exp(-d^2/(2R))\le\delta/4$. This holds
for each conditioning, and the anchor part is identical. Therefore
the TV distance on every such joint histogram is at most
$3\delta/8$ on either axis. Reporting the exact plus histograms makes a gain
difference of order $1/d$ undetectable under the stated error.
This finishes (4).

**Optional bound on size for the last term.** The uniform slice
of length $L'$ above could be enormous. In the regime $d\le R/2$
of the construction, one may take side lengths $\exp(O(R))$.
Choose the smallest allowed multiple $L'$ so $\log L'=O(R)$.
Fix $\xi=\min(\delta/16,g^2/256)$. For each node $S$ choose a
common number $N_0$ of words independently from its own slice.
There exist lists whose empirical laws on every ordered selection
of at most $R$ distinct positions approximate the corresponding
slice laws in TV within $\xi$ simultaneously. Indeed there are at
most $R(L')^R2^{2^R}$ tests per node including all events. For a
fixed test the chance of exceeding the tolerance is at most
$2\exp(-2N_0\xi^2)$ by the bounded Bernoulli tail bound. Taking
\[
 N_0=\left\lceil C_0\xi^{-2}
        (2^R+R\log L'+\log((d+1)R))\right\rceil
\]
with $C_0$ large proves existence, and $\log N_0=O(R)$.
Use the uniform mixture of all cyclic shifts of each list. It
preserves the TV bound by permutation invariance of the full
slice, and each coordinate now has exact mean $S$. Each conditional
covariance entry changes by at most $2\xi$ since $R\ge2$.
The operator norm of this entrywise error, after normalization by
$L'$, is at most $2\xi$ by the Frobenius norm bound. Thus the
mixed-block residual norm remains at most
$\sqrt{1/(L'-1)+2\xi}<g/4$. Each event probability in each version
changes by at most $\xi$ in the comparison with the full slice,
for **any fixed queried column types**. Those types may be
restricted to the sampled lists because every such type already
belonged to the original construction. This leaves the two-sided
TV estimate below $\delta$. Use the same lists on both axes.
The rational node multiplicities, the additional $L'$ shifts, the
anchor positions, and the original regular matrix all cost at most
$\exp(O(R))$ slots in total by the previous bounds. No random
testing assumption is involved in this size observation. The
choice of a short list was by existence.

## A small example preserving every four-way and five-way count

Both sides have $35$ anchors, seven copies of each position
$j\in\{1,2,3,4,5\}$, and the $16$ words
$z\in\{\pm1\}^5$ with positive coordinate sum, each once.
Set $\kappa(z)=\prod_j z_j$. Use (3) with $F=1$ and mixed
entries $z_j$. Doubling by opposite orientations gives two
$102\times102$ binary tables. Their gains are
\[
                   \frac{1681}{5202},\qquad \frac{1609}{5202}.
\]
The same unique policy attains both gains. They differ by $4/289$,
about $1.384$ percentage points.

For the intersection test, a product of an odd list of at most
three word positions times $\kappa$ is invariant under flipping
all five coordinates. Its average on the majority-positive words
therefore equals its average on the whole cube, which is zero
because at least one coordinate remains to an odd power. This is
exactly the needed cancellation (2) at orders through five. At
order six, use the five distinct anchor positions and the all-positive
word, each with positive orientation. Then the product of
$\kappa$ and all five positions is one, so the two moments differ.

Here is a direct proof of the optima using unnormalized undoubled
sums. Constant positive labels give
$35^2+2\cdot7\cdot30\pm6^2=1681,1609$.
If both anchor sums have magnitude at most $16$, the anchor block
contributes at most $16^2$ and the special block at most $16^2$.
For a mixed block write $a_j$ for the sum of the seven anchor signs
at position $j$. Its contribution is at most
$\sum_z|\sum_j a_jz_j|\le16\|a\|_2\le16\cdot 7\sqrt5$ by
Cauchy--Schwarz. Pair products of distinct coordinates average to
zero on the majority-positive half by sign symmetry. Thus the total
is less than $1609$. At any optimum one anchor sum must have
magnitude larger than $16$, forcing every opposite anchor to
choose its sign and then every original anchor to agree. Fix their
common sign to be positive.

Words with zero or one negative coordinate now have anchor field
at least $21$, forcing their labels positive since the other
block has size $16$. Let $a,b$ be the counts of negative labels
on the remaining ten words on the two sides. Those words all have
$\kappa=1$. Compared with constant signs the loss equals
\[
                14(a+b)\ \pm [12(a+b)-4ab].
\]
For the minus version this is at least $2(a+b)$. For the plus
version it is at least $6(a+b)$ because $ab\le5(a+b)$.
Both optima are unique up to simultaneous reversal. The earlier
doubling argument gives the claimed gains and uniqueness.

### Synthetic checks

These deterministic checks use the repo environment at `147127f`
with the script below. Root `uv.lock` SHA-256 prefix `fbc425c3b208`,
CPython 3.12.16 and NumPy 2.5.5. The small witness uses seven
copies per anchor position after trying multiplicities one to
seventeen and then proving the chosen case directly. No training,
data split or random draws. The weighted type calculation reduces
repeated labels to multiplicities. Splitting the copies by a test
assignment could only produce a fractional type label, which the
product-support argument above also covers.

The checks passed for $64$ sets of weights, $2{,}080$ exact odd
moments, $6{,}196$ even type subsets in the small table and
$2^{20}$ type assignments on one axis per sign with the first label
fixed positive. Products with repeated types reduce to the same
subsets. The order-six unnormalized moments were $51$ and $19$.
Both best type assignments were unique. Their minimum opposing
fields were $13$ and $1$.

The precision checks also passed. They include $32$ first omitted
hypergeometric moments, $188$ complete signed iid count comparisons,
$47{,}374$ Bernstein coefficients from the explicit polynomial
formula, and nine finite instances of the triangular construction.
The count probabilities and scalar polynomial identities use exact
integers or rationals. The two bounds involving exponentials use
floating point, with a $10^{-15}$ allowance on the TV comparison
and a factor $32$ in the coefficient check. These checks do not
verify asymptotic claims on their own. Execute from the repository root.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset -c 0,1 uv run --offline --locked python -B -W error - <<'PY'
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, factorial, lcm, prod
from sys import version
import numpy as np

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
print(version.split()[0], np.__version__)

# Integer multiplicities and exact odd moments of the general construction.
mc = 0
for d in range(1, 65):
    h, L = d-1, 64*d
    U = lcm(*range(1, L+1))
    C = 32**(2*h) * factorial(h)**2 * U**7
    ell = [1, 8] + [32*k for k in range(1, d)]
    A = [i*prod(i*i-j*j for j in ell if i != j) for i in ell]
    assert all(C % x == 0 for x in A)
    W = [(-1)**d * (C//x) for x in A]
    total = sum(map(abs, W))
    assert W[0] > 0 and 3*sum(W) > 2*total
    assert sum(abs(w)*i for i,w in zip(ell,W)) < 3*total
    assert all(U % comb(L, L//2+i) == 0 for i in ell)
    for k in range(1, 2*d, 2):
        assert sum(w*i**k for i,w in zip(ell,W)) == 0
        mc += 1
print("weight systems and moments", d, mc)

# Exact small two-sided table. Keep 21 types with integer multiplicities.
words = [x for x in product((1,-1), repeat=5) if sum(x)>0]
Z = np.array(words, dtype=np.int32)
signs = Z.prod(axis=1, dtype=np.int32)
assert sum(signs)==6 and Z.sum()==30
weights = np.array([7]*5+[1]*16, dtype=np.int32)
grams = []
tables = []
for side in (1,-1):
    K = np.block([[np.ones((5,5), dtype=np.int32), Z.T],
                  [Z, side*np.outer(signs,signs)]])
    assert np.array_equal(K, K.T)
    A = K.repeat(weights,0).repeat(weights,1)
    X = (1+np.block([[A,-A],[-A,A]]))//2
    assert np.all(X.sum(axis=1)==51) and np.all(X.sum(axis=0)==51)
    tables.append(X)
    grams.append(K)

def moment(K, subset):
    return int(weights @ np.prod(K[:,subset], axis=1, dtype=np.int32))

tests=0
for size in (0,2,4):
    for S in combinations(range(21), size):
        assert moment(grams[0], S) == moment(grams[1], S)
        tests+=1
print("even type moments", tests, "order 6", [moment(K,tuple(range(6))) for K in grams])

# All column signs on the 21 types with the first fixed positive.
# The remaining row signs have independent optimal responses.
for K, expected in zip(grams, (1681,1609)):
    best=count=0
    for start in range(0,2**20,2**13):
        codes = np.arange(start, start+2**13, dtype=np.int32)
        y = np.ones((len(codes),21), dtype=np.int32)
        y[:,1:] -= 2*((codes[:,None] >> np.arange(20,dtype=np.int32)) & 1)
        fields = (y*weights) @ K.T
        scores = np.abs(fields) @ weights
        mx = int(scores.max())
        if mx<best:
            continue
        if mx>best:
            best=mx
            count=0
        count += int(np.count_nonzero(scores==best))
        idx = int(scores.argmax())
        witness = int(codes[idx]), int(fields[idx].min())
    assert best==expected and count==1 and witness[0]==0 and witness[1]>0
    print("best, count, least field, gain", best,count,witness[1],F(best,2*51**2))
print("gap", F(1681-1609,2*51**2))

from math import exp

# Leading omitted hypergeometric moment and every output count of each iid test.
laws = 0
for d in range(1,33):
    L = 64*d
    ell = [1,8]+[32*k for k in range(1,d)]
    H = [i*prod(i*i-j*j for j in ell if i!=j) for i in ell]
    common = lcm(*H)
    W = [(-1)**d*(common//a) for a in H]
    V = sum(map(abs,W))
    for r in range(1,2*d+2,2):
        sig = sum(w*sum((-1)**(r-j)*comb(L//2+i,j)*comb(L//2-i,r-j)
                        for j in range(r+1))
                  for i,w in zip(ell,W))
        assert (sig!=0)==(r==2*d+1)
        if sig:
            # Falling factorial normalization, L*S=2*ell_i.
            assert factorial(r)*sig==sum(w*(2*i)**r for i,w in zip(ell,W))
    for R in sorted({2*d-1, 2*d, 2*d+1, 4*d, 8*d, d*d}):
        sums = [comb(R,k)*sum(w*(L//2+i)**k*(L//2-i)**(R-k)
                              for i,w in zip(ell,W)) for k in range(R+1)]
        tv = F(sum(abs(a-b) for a,b in zip(sums,reversed(sums))),2*V*L**R)
        assert (tv==0)==(R<=2*d)
        if 2*d<=R<=d*d:
            assert float(tv)<=5*exp(-d*d/(2*R))+1e-15
        laws+=1
print("leading moments and iid count laws", d, laws)

# Exact Bernstein coefficient formula evaluated at p=2/7.
entries = 0
for R in range(2,65):
    Tprev,Tnext = 1, F(-3,7)
    for j in range(R//2+1):
        val=0
        for k in range(R+1):
            b = sum((-1)**(j-i)*comb(2*j,2*i)*comb(R-j,k-i)
                    for i in range(min(j,k)+1))
            val += b*2**k*5**(R-k)
            assert abs(b) <= 32*exp(2*j*j/R)*comb(R,k)
            entries += 1
        assert val == Tprev*7**R
        Tprev,Tnext = Tnext,F(-6,7)*Tnext-Tprev
print("Bernstein coefficients", entries)

# Exhaust the TV-floor examples through 12 undoubled rows.
from collections import Counter
for n in range(4,13):
    h=n//4
    rows=[]
    mx=[]
    Y = np.array(list(product((-1,1), repeat=n)), dtype=np.int32)
    for threshold in (h,h-1):
        A=1-2*(np.add.outer(np.arange(n), np.arange(n))<threshold)
        whole=np.block([[A,-A],[-A,A]])
        rows.append(Counter(map(tuple,whole.tolist())))
        vals=np.abs(Y@A).sum(axis=1)
        assert np.count_nonzero(vals==vals.max())==2
        mx.append(int(vals.max()))
    assert mx[1]-mx[0]==2*h
    assert sum((rows[0]-rows[1]).values())==2
print("TV floor sizes", n-3)
PY
~~~
