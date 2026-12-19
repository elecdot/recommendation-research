# The small-radius regime for the majority record

19 December 2026 · New derivation accompanying the [independent review](departure-review.md) of [local departures](departure.tex). The finite-rank argument below is a candidate for separate mathematical review. The exact checks use only generated polynomials.

## Statement and interpretation

Fix $k\ge5$, $0<a<1$, $K=[k]$, $m=\lceil k/2\rceil$, and $\chi_A(x)=\prod_{i\in A}x_i$ on $\{-1,+1\}^k$. Each market draws a law $p$ independently from one unknown mixing distribution $\Pi$, then draws $n$ independent rows conditionally on $p$. Write
$$
 f=\chi_K,\qquad \theta=pf,\qquad \zeta_A=p\chi_A\quad(\varnothing\ne A\subsetneq K).
$$
Throughout, $|\theta|\le a$ and $|\zeta_A|\le h$ in every market. We observe the sums of all singletons and pairs, and the empirical majority sign $S_n$ of $R_i=f(X_i)$, using an independent public fair sign $U$ to break ties. The analyst receives $U$ on all rounds. The target is $V_n=\int v_n(p)\,d\Pi(p)$, where $v_n(p)=\theta\mathbb E_p S_n/2$.

Consider minimax expected absolute error, or minimax regret for buying this value at the worst known price. Constants below may depend on fixed $k,a$. All orders are uniform over sufficiently large even $n$, $B\ge1$ independent markets and $0<h\le1/n$. Write $B=\infty$ for the exact single-market report law at this $n$, with all terms divided by $\sqrt B$ set to zero. Lower bounds even allow the full sample on every tie.

**For five or six signs**, either risk has order
$$
 1\wedge\min\left\{
 \frac{\sqrt n}{\sqrt B}+nh^2,\quad
 \frac{n}{\sqrt B}+n^2h^3,\quad
 \frac{n^{3/2}}{\sqrt B}+n^3h^4
 \right\}. \tag{1}
$$
The three terms use statistics of degrees three, four and five. Each successive degree costs an extra factor $\sqrt n$ in standard deviation and removes another power of $nh$ from the bias bound. With sufficiently many markets the remaining ambiguity is of order $n^3h^4$.

**For every fixed $k\ge5$**, the exact-law error and regret are of order $n^3h^4$. A finite rank calculation, specified below in (3), gives matching upper and lower rates for all finite $B$. The calculation retains powers of the signal among the factors. Counting only the nuisance factors can miss powers of $n$. At $h=0$ the rate is $1\wedge n^{m/2-1}/\sqrt B$, by the zero-radius argument in [departure](departure.tex). All expressions here concern a minimax choice at the specified radius.

## An exact-law obstruction of order $n^3h^4$

Use a three-dimensional subcube, varying three signs and fixing the others at $+1$. Split its eight points by $f$. The multiplicity vectors $a_+,a_-$ on the two halves have the same singleton and pair sums and size four. Their difference $v$ satisfies $vf=8$. Each half has both signs of every varying coordinate equally often. Each pair of varying coordinates has all four sign combinations once.

For any homogeneous degree-$n$ polynomial in the ambient atom masses, apply
$$
 C_n=\frac{n}{(n)_4}\left(\partial^{a_+}-\partial^{a_-}\right),
 \qquad (n)_j=n(n-1)\cdots(n-j+1).
$$
A table probability is a sum of multinomial monomials. At each residual histogram of size $s=n-4$ the two derivatives give the same coefficient, since adjoining either half produces the same table. On a refined cell distinguishing the vote or a tied histogram they can differ only if the residual vote is between $-4$ and $4$. Conditional ordering given a histogram is uniform. With $E=\sum_x f(x)p_x\partial_{p_x}$, the operator $\prod_{l=-4}^4(E/s-l/s)$ kills these residual monomials because $E$ is diagonal with eigenvalue the residual vote. A disclosed independent tie coin preserves annihilation.

Work on a compact contrast interval inside $(0,a)$ and a small proper-moment box. By Walsh inversion $p_x=2^{-k}(1+\theta f(x)+\sum_A\zeta_A\chi_A(x))$, all atom probabilities are bounded away from zero for large $n$. On degree $s$ homogeneous polynomials restricted to the simplex, $E/s$ acts as
$$
 \theta+s^{-1}\left((1-\theta^2)\partial_\theta+
 \sum_A(\zeta_{A^c}-\theta\zeta_A)\partial_{\zeta_A}\right).
$$
This follows by differentiating the extension in total mass times normalized coordinates, using $f\chi_A=\chi_{A^c}$. Normalize the product of these restricted factors on the left by $1/\prod_{l=-4}^4(\theta-l/s)$ and call it $P_n$. Its coefficients stay bounded with all fixed derivatives after the substitution $\zeta=h u$. In fact in those coordinates it converges to the identity in coefficients with derivatives. The Euler derivative in $u$ has no inverse power of $h$.

For the restriction of $C_n$, one ambient derivative divided by current degree $j$ acts as $I+L_x/j$, $L_x=(e_x-p)\cdot\nabla$, on the simplex. Compose four such factors, decreasing $j$ each time. The two constant products cancel. Derivative order $l\ge1$ needs at least $l$ derivative factors and thus has coefficient $O(n^{1-l})$, including all fixed derivatives. Applied to an affine function $pg$, the restricted $C_n$ gives $vg$ exactly. This also follows by differentiating $(\sum_xp_x)^{n-1}\sum_xp_x g(x)$ directly.

Take a smooth product probability bump $b_h$ of fixed positive-interval width in $\theta$, supported in $|\zeta_A|<h$, rescaled from a fixed box in $u$. The affine adjoint density $C_n^*P_n^*b_h$ has mass zero and annihilates all report probabilities. Its $L^1$ norm is at most
$$
 C\sum_{l=1}^4 n^{1-l}h^{-l}\le C' n^{-3}h^{-4}.
$$
On the positive interval, $v_n=\theta/2+O(e^{-cn})$ with any required fixed derivatives. Indeed the minority or tie event is exponentially unlikely and differentiating its binomial mass a fixed number of times only costs a polynomial in $n$. Consequently the integral of $v_n$ against this signed density is $4+o(1)$, by acting on the target before integrating the bump. Normalizing the positive and negative parts gives two mixing distributions with identical reports and value gap at least $c n^3h^4$. Equal laws force absolute error at least half that gap, and at the midpoint price regret at least one quarter of it.

## Finite Taylor coordinates and an estimator

Use binary features $b(x)$ consisting of $1_{x_i=1}$ and $1_{x_i=x_j=1}$. Their sums $Y$ are obtained reversibly from the singleton and pair sign sums at known $n$. Use one indeterminate per feature, with $z^{b(x)}$ denoting the row monomial. Put
$$
 H_A(z)=2^{-k}\sum_x\chi_A(x) z^{b(x)},\quad H=H_\varnothing,\quad
 M_A=H_A/H,\quad q=M_K,\quad
 F=\sum_xp_xz^{b(x)}=H+\theta H_K+\sum_A\zeta_A H_A.
$$
Unless specified otherwise, $A$ in nuisance terms is a nonempty proper subset. Use Taylor polynomials at $z=\mathbf 1$ in $t=z-\mathbf 1$. The order of $q$ is $m$. Fewer than $m$ features miss some sign and a product of $m$ features covering the cube has nonzero parity coefficient. Each $M_A$ has order at least one. A jet of degree $D$ means the Taylor expansion through that total degree. Write $[G]_D$ for this jet.

Let $\Lambda$ be any fixed linear functional on degree-$D$ jets, with $\Lambda(1)=0$ and $\Lambda(q)=1$. We suppress the jet brackets when applying it. Use the statistic
$$
 T_\Lambda=\frac1n\Lambda\left(\frac{z^Y}{H^n}\right),
 \qquad Q_\Lambda=\frac{S_n}{2}(T_\Lambda-U).
$$
Given the row votes $R_i$, the rows are independent, and the normalized generating function has conditional mean
$$
 \prod_{i=1}^n\left(1+R_i q+\sum_A
 \frac{\zeta_A+R_i\zeta_{A^c}}{1+R_i\theta}M_A\right).
$$
This is Walsh inversion of each conditional row law. Each nuisance coefficient has magnitude at most $2h/(1-a)$. The linear $q$ term gives $\bar R$. All remaining nonconstant terms are indexed by
$$
 C_{r,\boldsymbol A}=q^r\prod_{i=1}^l M_{A_i},\qquad
 1\le r+l\le D,\quad (r,l)\ne(1,0).
$$
Repeated labels are allowed. A term with $r$ vote factors and $l$ nuisance factors in the expectation of $T_\Lambda$ costs at most
$$
 C_{D,k,a}|\Lambda(C_{r,\boldsymbol A})|\, n^{r+l-1}h^l. \tag{2}
$$
There are $O_D(n^{r+l})$ row choices, including the $r$ vote factors. For even $n$, $\mathbb E[S_n(\bar R-U)]=2v_n(p)$. Indeed $\mathbb E S_n U=\Pr(\bar R=0)$, and $|\bar R|-\mathbf1_{\bar R=0}$ is the average of $R_i$ times the sign after deleting row $i$. Each deleted row is independent of its remaining vote, whose expectation equals that of the full vote with fair tie breaking. Thus (2) also bounds each bias contribution for $Q_\Lambda$, up to constants.

Each degree-$d$ coefficient of $z^Y/H^n$ has second-moment norm at most $C_D n^{d/2}$. The linear terms of its logarithm are $Y-n\mathbb E_{\mathrm{unif}} b(X)$ and have every required fixed moment norm $O(\sqrt n)$, since the population shift is $O(nh)=O(1)$ and centered independent bounded sums have this bound by expansion. Higher coefficients of the logarithm are bounded by $C_D n$. Exponentiating the truncated series proves the assertion. A coefficient used after dividing by $n$ and averaging across markets therefore costs $C_D n^{d/2-1}/\sqrt B$ in mean fluctuation. The $U$ term costs $O(B^{-1/2})$. The exact law allows taking expectations directly. Comparing an estimated value to the price costs at most its absolute error in expected regret.

## The rank formula

Choose a finite degree $D\ge m$ admitting a **single** jet functional $\Lambda_*$ such that
$$
 \Lambda_*(1)=0,\qquad \Lambda_*(q)=1,\qquad
 \Lambda_*(q t^\alpha)=0\ (1\le|\alpha|\le D-m),\qquad
 \Lambda_*\left(\prod_{i=1}^l M_{A_i}\right)=0\ (1\le l\le3).
$$
This says that it kills $q$ times every series with zero constant term and also the first three pure nuisance orders. A proof that such a $D$ is finite appears below. The smallest successful $D$ can be found by exact rational ranks. Any successful fixed $D$ suffices.

Work in the space of degree-$D$ jets with zero constant term. Form the following finite set of columns $c$ with weights $w_c$.

| Column | Weight |
| --- | --- |
| $[C_{r,\boldsymbol A}]_D$ as in (2) | $n^{r+l-1}h^l$ |
| $t^\alpha$, $1\le d=\lvert\alpha\rvert\le D$ | $n^{d/2-1}/\sqrt B$ |

Define
$$
 \rho=1\wedge\max\left\{w:\ [q]_D\in \operatorname{span}\{c:w_c\ge w\}\right\}. \tag{3}
$$
Zero-weight columns are allowed. **Both minimax risks have order $\rho$.**

Some immediate bounds simplify the proof. The noise columns alone give $\rho\ge1\wedge n^{m/2-1}/\sqrt B$ since $q$ starts at degree $m$. Also $\rho\ge n^3h^4$. To see this, divide the size-four trade identity $\prod_{x\in a_+}z^{b(x)}=\prod_{x\in a_-}z^{b(x)}$ by $H^4$. Substitute
$$
 z^{b(x)}/H=1+f(x)q+\sum_A\chi_A(x)M_A.
$$
The linear $q$ coefficient of the difference is $vf=8$ and the constant cancels. Every other monomial has $r+l\le4$, so its weight is at least $n^3h^4$ for $nh\le1$. Conversely $\Lambda_*$ kills every column in the first row of the table except possibly those with $r=0,l\ge4$, all of weight at most $n^3h^4$. Thus (3) equals $n^3h^4$ for $B=\infty$.

**Upper bound.** Use a constant estimate for $\rho=1$. Otherwise $[q]_D$ is outside the span of columns of weight strictly larger than $\rho$. Take a linear functional with value one on $q$ annihilating that span. Extend by zero on the constant. There are finitely many column subsets for fixed $D,k$, so take fixed bounded coefficients for each feasible choice. Equation (2) bounds the bias by $C\rho$. The noise columns bound the fluctuation by $C\rho$ as well, since any Taylor coefficient used has weight at most $\rho$, and $B^{-1/2}\le\rho$ when $\rho<1$. Clipping to the feasible range preserves the bound.

**Lower bound.** For $\rho\le n^3h^4$ the exact obstruction already suffices. Otherwise the representation by columns of weight $\ge\rho$ requires at least one noise column by $\Lambda_*$. Take a fixed representation for each relevant subset, again with uniformly bounded coefficients. Let $d$ be the smallest degree with $n^{d/2-1}/\sqrt B\ge\rho$. Remove the noise columns from this representation. What remains gives
$$
 q-\sum_{r,\boldsymbol A} c_{r,\boldsymbol A} C_{r,\boldsymbol A}
     =O(\|t\|^d),\qquad
 n^{r+l-1}h^l\ge\rho\ \text{whenever } c_{r,\boldsymbol A}\ne0. \tag{4}
$$
This argument also works when $\rho$ was capped at one.

Multiply the left side by $H^D$ to obtain $P$, a linear combination of products of $D$ row monomials. Expand $nF^{n-D}P$ using
$H=F-\theta H_K-\sum_A\zeta_A H_A$.
Each term $nF^{n-j}H_{A_1}\cdots H_{A_j}$, allowing the full label, is obtained by applying $n/(n)_j$ times the corresponding $j$ constant Walsh-coordinate derivatives to $F^n$. Keep coefficients on the left, outside these derivatives. The resulting operator $L$ has no constant term, and the only first-order $\theta$ derivative has coefficient one. Consequently $Lv_n=1/2+o(1)$ on a compact positive contrast interval, by the binomial bound above.

Write $b_h$ for the same kind of smooth product density used earlier, and $g_h$ for a slightly larger product probability density, with both supports inside the allowed positive interval and proper-moment box. Take $g_h$ bounded below by a positive constant in the rescaled coordinates on the support of $b_h$. The signed density $s_h=L^*b_h$ satisfies
$$
 |s_h|\le C\rho^{-1}g_h,\qquad
 \int s_h=0,\qquad \int v_n s_h=1/2+o(1). \tag{5}
$$
For the first inequality take a term originating from $q^r\prod_{i=1}^l M_{A_i}$. If the substitution for $H$ adds $u$ proper factors and $v$ full ones, there are $l+u$ transverse derivatives and a coefficient containing $u$ factors $\zeta_A$. In coordinates $\zeta=h y$, this costs
$O(n^{1-r-l-u-v}h^{-l})$ relative to $g_h$, including derivatives landing on the coefficient. This is bounded by $C/\rho$ by (4). The leading $q$ term costs $O(1)$. The other assertions follow by integration by parts.

For a conditional report mass $Q_p$, the operator additionally satisfies
$$
 \sum_{y:Q_p(y)>0}\frac{(LQ_p(y))^2}{Q_p(y)}\le C n^{2-d}. \tag{6}
$$
The proof is given immediately below. Combine (5) and (6) using priors $g_h\pm\delta s_h$ with $\delta=c\rho$ small enough to dominate $g_h/2$. The perturbation of the mixed report is $\pm\delta\int b_h LQ_p$. Cauchy–Schwarz with weight $g_h(p)Q_p(y)$ and the bounded integral of $b_h^2/g_h$ give a chi-square divergence between the mixed report laws of at most $C\delta^2 n^{2-d}$. Independence bounds total relative entropy over $B$ markets by $CB\delta^2 n^{2-d}\le Cc^2$. Choose $c$ small to keep total variation bounded away from one. The value gap is of order $\rho$. The two-point testing bound applies both to estimation and to the midpoint price, proving (3).

## Proof of the report score bound (6)

The polynomial argument in [orders](orders.tex) extends from one hidden row direction to any fixed linear combination $P$ of products of $D$ row monomials with a zero of order $d$ at one. Here are details to handle the edges of the finite histogram support.

Write $Z_x=z^{b(x)}$ and fix an anchor row $a$. The ratios $u_x=Z_x/Z_a$ generate all Laurent monomials under products and inverses. Indeed row differences generate the full integer lattice. The all-zero binary row gives zero features, singleton rows give the singleton unit vectors, and subtracting the corresponding two singleton vectors from a pair row gives a pair unit vector. Thus in the Laurent ring the ideal generated by $u_x-1$ equals the ideal of $z_i-1$, using $uv-1=u(v-1)+(u-1)$ and $u^{-1}-1=-u^{-1}(u-1)$. Taylor expansion after clearing negative powers puts $P/Z_a^D$ in the $d$th power of that ideal.

In the smaller algebra generated by the $u_x$ with no inverses, let $I=(u_x-1)$ and $W=P/Z_a^D$. Some monomial $M$ in the $u_x$ clears all inverse factors so $MW\in I^d$. Since $1-M\in I$ and $W$ belongs to this algebra,
$$
 W=MW\sum_{i=0}^{d-1}(1-M)^i+(1-M)^dW\in I^d.
$$
Pad each summand by $u_a=1$ to a common length $J\ge D,d$ across all anchors. Hence $P Z_a^{J-D}$ is a combination of products of $d$ differences $Z_x-Z_a$ and $J-d$ free atom monomials. Choose a fixed $N$ large enough that every multiset of $N-D$ rows contains $J-D$ copies of some anchor. Expand $P F^{N-D}$ using these multisets. Replace every free monomial $Z_x$ by $F+\sum_y p_y(Z_x-Z_y)$ and multiply by $n F^{n-N}$. This represents $n F^{n-D}P$ as the action on $F^n$ of a finite sum of derivatives of orders $j=d,\ldots,N$, each with a bounded polynomial coefficient times $n/(n)_j$. All derivative directions are differences of unit atom masses. The representation agrees with $L$ on table probabilities by coefficient matching.

For a $j$th such mixed derivative of a raw ordered sample probability, its ratio to that probability is a sum over ordered distinct $j$-tuples of products of scores $u(X_i)/p_{X_i}$. Each score is centered and bounded on our compact interior. Only pairs using the same set of indices survive in the second moment. Its norm is $O(n^{j/2})$, and conditioning on the table can only reduce the norm. The preceding representation proves the bound $O(n^{1-d/2})$ on the table score norm.

To refine the observation use the **original** operator $L$ from (4), whose ratio on raw sample probabilities is pointwise $O(n)$ by its bounded coefficients and factors $n/(n)_j$. Force disclosure of the exact three-way vote, the public coin and all tied rows. On strictly positive votes the refined conditional score is a single value given each table and public coin. Use that value as reference, or zero if the positive event is impossible there. The expected conditional variance given the table and coin is at most the mean squared distance to this reference, hence at most $C n^2\Pr_p(\bar R\le0)\le C n^2 e^{-cn}$. Adding this to the squared table norm proves (6). A less informative release follows by conditioning. The exponential remainder is in the squared norm before applying the small perturbation $\delta$.

## Why a finite stopping degree exists

Here we prove the existence of the strong functional $\Lambda_*$ used in (3). The pure nuisance products have degree at most three. All row-moment coordinates are indexed by ordinary subsets of $K$ in this argument.

Suppose the test fails at every $D$. Then there is a polynomial $G$ of degree at most three in the proper moments, without constant, for which
$$
 q-G((M_A)_A)=q W,\qquad W\in(t_1,\ldots,t_s)\,\mathbb R[[t_1,\ldots,t_s]], \tag{7}
$$
where $s$ counts the binary features. To see this, at each $D$ failure means $[q]_D$ is in the span of the columns the functional must kill. The constant coefficient necessarily vanishes. Project the solution set to the coefficients of $G$. These nonempty nested affine subspaces of a fixed finite-dimensional space stabilize. For a choice of $G$ in their intersection, the successive quotients $W$ are consistent through degree $D-m$, since the leading form of $q$ is nonzero and multiplying by it is injective on polynomials. This proves the formal identity. We next show that (7) forces $G$ to be the zero polynomial.

**From a formal identity to laws with zero parity.** For $z>0$, the normalized row weights $z^{b(x)}/\sum_y z^{b(y)}$ define positive pairwise exponential-family laws with moments $M_A$ and parity $q$. Fix a singleton parameter $z_i$ and write the numerator $H_K=A(w)+z_i B(w)$ in the other parameters $w$. Let $w_0(t)$ put all other singleton parameters at $1+t$ and all pairs at one. At this point $A=-B$ and $B$ is a nonzero constant times $t^{k-1}$, by independence under these weights. Perturb to $w(t)=w_0(t)+t^k v$ for arbitrary real vector $v$. Then $-A(w(t))/B(w(t))=1+O(t)$. Use this rational function as $z_i(t)$. The arc starts at one and has $q=0$ identically.

Substitution in (7) is valid formally along this arc, since every feature displacement has zero constant term. It gives $G((M_A(z(t)))_A)=0$ as a formal series, thus identically as a rational function of $t$. This holds for every $v$. Clearing denominators gives a polynomial identity in $v,t$. For a fixed nonzero $t$, the map $v\mapsto w_0(t)+t^k v$ covers all real $w$. Consequently $G$ vanishes on the entire positive $q=0$ chart where $B(w)\ne0$. Repeat for each singleton $i$. The charts cover any point on this hypersurface at which some singleton changes the parity to first order.

**Sparse laws on that hypersurface.** On each parity class choose a probability vector. Give the two classes equal total mass. We claim $G$ vanishes whenever one conditional vector is a point mass and the other is supported on at most three atoms. First, any set of up to three cube vertices, or four vertices with a three-to-one parity split, is exactly the zero set on the cube of a nonnegative polynomial of degree at most two.

To prove the zero-set claim, let $r\le3$ be the affine dimension of the selected vertices and project to $r$ original coordinates injectively on their affine span. On that span each remaining coordinate is an affine function of the projected ones. Sum the squares of the corresponding residuals to obtain a nonnegative quadratic vanishing precisely on this span. For $r\le2$ any indicator on the smaller cube is a quadratic, so add the indicator of the unselected projections. For $r=3$ the four projected points are affinely independent. If they do not form a parity class in the smaller cube, their complement contains both parities. Assign positive weights to its four points with equal total weight on both parities, and zero on the selected projections. This function has zero cubic Walsh coefficient and is therefore a quadratic.

If the selected projections form a parity tetrahedron, consider the opposite tetrahedron. If some opposite vertex has no lift to the original cube in the affine span, set the function on that vertex to the negative of the number of liftable opposite vertices, set it to one on each liftable opposite vertex and zero elsewhere. The parity sums agree, so it is quadratic. A sufficiently large multiple of the squared residuals makes the resulting function strictly positive off the affine span. If instead every opposite vertex lifts, each remaining affine coordinate takes only sign values on all eight projected vertices. Squaring an affine function and using uniqueness of the Walsh expansion shows it must be a constant sign or a signed coordinate. Thus the original parity is a signed Walsh character on the smaller cube. On a parity tetrahedron it is constant or balanced, contradicting the three-to-one split. This proves the claim in all cases.

Let $D_0(x)$ be the resulting nonnegative quadratic. The selected atoms are affinely independent in the lifted binary features. For $r=3$ the original projection already has affine independence. For $r\le2$ quadratic indicators separate the projected vertices. Hence choose an affine function $L_0$ of binary features giving the prescribed log masses on the selected support. The laws proportional to $\exp(L_0-MD_0)$ approach the desired sparse law as $M\to\infty$. Some singleton has nonzero parity derivative at this limit. Indeed, the singleton means in the two parity classes cannot all agree, because a cube vertex cannot be the mean of distinct other vertices. Equivalently $\mathbb E[f(X)b_i(X)]\ne0$ for some $i$ at the zero-parity limit. Tilt that singleton by a factor tending to one to get exactly zero parity before taking the limit. The numerator of the parity is affine in this extra factor, with slope bounded away from zero in normalized probabilities. These tilted laws are in the charts just proved, so continuity gives the desired vanishing of $G$.

**Polynomial interpolation.** Fix the single-atom conditional law in the negative class. As a polynomial in the positive conditional probabilities, $G$ has degree at most three. Homogenize it to degree three using their sum, equal to one. Every monomial uses at most three distinct atoms, so vanishing on all such faces forces every coefficient to vanish. Thus $G$ is zero on the whole positive simplex for each negative vertex. Interchanging signs gives the reversed assertion. In affine coordinates on each simplex, use a polynomial basis consisting of the constant, all linear monomials and higher monomials minus their affine interpolants at the vertices. The higher basis elements vanish on vertices. In the product basis any surviving term must use a higher element on both sides, hence have degree at least four. The degree-three polynomial is therefore zero on the product. At fixed parity zero the proper Walsh moments form full affine coordinates on this product, by Walsh inversion. This forces $G$ to vanish identically. Now (7) contradicts the nonzero leading term of $q$ because $W$ has zero constant. The finite stopping degree follows.

## Five and six signs without the general stopping argument

This section verifies (1) using explicit Taylor functionals and relations. It only needs the size-four obstruction, the estimator (2), and the lower-bound construction (4)–(6).

Attach a fixed sign $X_0=1$. The complete graph on $k+1$ vertices indexes features $X_iX_j$, including singletons at vertex zero. A Walsh label is an even set of vertices, adjoining vertex zero to odd labels. In these coordinates the target label $S$ has six vertices. For $k=6$ there is one further vertex outside $S$. Relabel the vertices of $S$ by $0,\ldots,5$ for the graph lists below, independently of which vertex originally had fixed sign.

Replace the binary tilt by $\prod_e(1+y_e X_i X_j)$, where $e=ij$. The change preserves Taylor degree and the ratios $M_A$. Indeed $1+y X_iX_j$ is proportional to $\exp((\operatorname{arctanh}y)X_iX_j)$, and sign and binary features are related by an invertible affine transformation. The logarithmic tilt coordinates therefore differ by an invertible linear map, followed by analytic changes with nonsingular linear parts. Write
$$
 J_A(y)=\sum_{G:\partial G=A} y_G,\qquad M_A=J_A/J_\varnothing,\qquad q=M_S.
$$
Here the sum is over simple edge subsets, $y_G$ their squarefree monomial and $\partial G$ the odd-degree vertices. Expanding the product in the uniform row expectation proves the formula. Products of these series use multigraphs.

For any of the following graph types, take the coefficient of its monomial after multiplying the input by $J_\varnothing^4$, averaged under all permutations of the six target vertices. The graph list, in column order, is
$$
 \begin{array}{c|l}
 G_1 &01,23,45\\
 G_2 &01,02,03,45\\
 G_3 &01,01,01,23,45\\
 G_4 &01,01,02,13,45\\
 G_5 &01,02,03,04,05\\
 G_6 &01,02,03,14,15 .
 \end{array}
$$
All have boundary $S$. Use the following weights on these six coefficient functionals, respectively,
$$
 \Lambda_1=(1,0,0,0,0,0),\quad
 \Lambda_2=(7,-3,0,0,0,0)/4,\quad
 \Lambda_3=(125,-80,-35,35,3,0)/48.
$$
Each has value one on $q$, kills constants, and kills $q$ times every series of positive order through its chosen jet degree $3,4,5$ respectively. For the latter assertion, a contributing additional monomial must have empty boundary and degree at most two. The only nonempty possibility is a repeated edge at degree two. To degree five, $q y_e^2$ and $q M_e^2$ agree since $M_e=y_e+O(\|y\|^2)$.

Here is the complete coefficient check for the remaining conditions. Group columns $q^r\prod_{i=1}^l M_{A_i}$ with $l\le3$ by permutations of $S$ and by permutations of the four labeled factors, padding by $J_\varnothing$. In the table each row is the sum over distinct ordered label tuples in that orbit. Thus vanishing against a symmetric functional means vanishing on every member. A repeated edge uses distinct factors, and each assignment's labels are the four respective boundaries. A label meeting the outside vertex contributes zero on the displayed graphs. The proper labels below are specified by their sizes in vertices.

| Orbit | $G_1$ | $G_2$ | $G_3$ | $G_4$ | $G_5$ | $G_6$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| $q$ in one of four positions | 4 | 4 | 0 | 0 | 4 | 4 |
| $2,4$ | 36 | 84 | 0 | 48 | 180 | 180 |
| $q$ and twice one edge | 0 | 0 | 12 | 12 | 0 | 0 |
| $2,2,4$ | 0 | 72 | 0 | 144 | 240 | 336 |
| $2,2,2$ | 24 | 72 | 0 | 48 | 360 | 216 |
| $2,4,4$ | 0 | 0 | 24 | 24 | 0 | 48 |

The boundary constraint fixes the orbit in each row. For three proper labels each vertex belongs to one or three labels, with the number belonging to all three determined by the sum of the sizes. Three size-four labels already need degree six. The table can be reproduced by assigning each distinct edge of multiplicity $b$ to an unordered $b$-subset of the four factors and tallying the boundaries. The weighted sums show $\Lambda_j$ kills pure nuisance products of orders one through $j$. Formula (2), $nh\le1$ and the fluctuation bound give the respective three upper bounds in (1). In particular $\Lambda_3$ is a valid $\Lambda_*$ through degree five.

For the lower bounds put
$$
 P_2=\frac13\sum_{e\subset S,\ |e|=2} M_e M_{S\setminus e},\qquad
 P_3=-\frac49\sum_{\{i,j\}\subset S}\sum_{l\in S\setminus\{i,j\}}
       M_{il} M_{jl} M_{S\setminus\{i,j\}}.
$$
Then $q-P_2$ has order at least four and $q-P_2-P_3$ has order at least five. These are the low-degree cancellations also appearing in the [cubic calculation](cubic.md). Every perfect matching is counted three times before the factor $1/3$. At degree four, no edge can repeat because discarding both copies would leave only two edges with boundary $S$. A three-leaf star plus an edge contributes $7/3$ in $P_2$ from four single edges and three two-edge paths, and $-4/3$ in $P_3$ from the three eligible paths. A path through the extra vertex plus two disjoint edges contributes $1$ in $P_2$ and zero in $P_3$. The factors $J_\varnothing=1+O(\|y\|^3)$ cannot alter these degrees.

Let $s_d=n^{d/2-1}/\sqrt B$ and $b_l=n^{l-1}h^l$. In (4)–(6) use the zero approximation to $q$ through degree two, $P_2$ through degree three and $P_2+P_3$ through degree four. The resulting lower bounds and the size-four obstruction give
$$
 \max\left\{1\wedge s_3,\ b_2\wedge s_4,\ b_3\wedge s_5,\ b_4\right\}.
$$
Here $b_2\ge b_3\ge b_4$ and $s_3\le s_4\le s_5$. Distributing maximum over minimum gives exactly (1) with each sum replaced by a maximum, hence equivalence within a factor of two. This establishes (1), including the exact-law limit.

## Reproduction

From the repository root, use the locked project. Both scripts construct all inputs, with no corpus, split or held-out records. The first uses exact rational row reduction. The second independently checks the basic report boundary filter and a finite tied-histogram example.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
uv run --locked --offline python agents/collaborative-memory/heterogeneity/check_departure.py
uv run --locked --offline python agents/collaborative-memory/heterogeneity/check_records.py
~~~

[check_departure.py](check_departure.py) groups all graphs through degree five with the target boundary and tests ranks over the rationals. For five signs the cumulative numbers of graph orbits at degrees three, four and five are $1,2,6$. For six signs they are $1,3,11$. For both sizes the smallest degrees separating $q$ after eliminating the first one, two or three nuisance orders are respectively $3,4,5$. These finite checks do not verify the general compactness argument or asymptotic constants.
