# Which histogram errors can force a wrong item split?

25 December 2026, UTC+8 · Independent internal proof review · [Precision and finite sizes](referee-precision.md), SHA-256 prefix 3e067355e1a5 · [Item decision](regret.tex), 1780d8f50d0b · [Original construction](../intersections/higher-constructions.md), 8c9e4a128959

**Verdict.** I find the proposed uniform $\ell_p$ rate, the sharper finite-size comparison for the value, and the regret reduction sound. The three results concern worst-case expected loss over unrestricted finite dimensions and adversarial errors specified separately for each probability vector. I audited the mathematical statements and used synthetic inputs. This report makes no independent priority claim.

There is a shorter proof of the entire regret lower bound using the same word laws. It also gives a stronger separation. On the hard pair the **exact optimal value, all optimal user assignments, and all user-side histograms of every order** can be disclosed without improving the order of the item regret. In fact the two tables differ only by one fixed item permutation. A $32$ by $12$ example with this property matches all item histograms through order five. Even knowing the common optimal gain $3/16$, the minimax expected regret on just these two tables is $1/32$.

I also obtain exact row and column size thresholds for **positive item regret**, which have different quantifiers from the size theorem about the value. The new arguments below are available for a separate check.

## 1. Audit of the full precision rate

Take $H=\log(1/\delta)$, $0<\delta\le1/4$, $\lambda=1-1/p$. The scale in (8) is
\[
                 \delta+1/R+1/\sqrt{RH}+\sqrt\lambda/H.
\]
Read $1/R=0$ if all orders are supplied. I checked the following possible problems with the proof.

* **Drawing repeated indices.** Fix the sampled list of item names first. Use just the reported histogram on its distinct set. Every occurrence of the same item uses the same response. Given the list and the response pattern, the randomized signs at its several positions use separate draws. With exact data the resulting law can equivalently be produced by first drawing one full response row, then drawing the names with replacement and making the new signs. These signs are independent given the full row, after averaging over the sampled names. Conditional on a fixed list, the reported distribution undergoes a stochastic linear transformation. This contracts the $\ell_1$ error. Hölder has already converted the $\ell_p$ error into $\ell_1$ at cost at most $2^{\lambda r_j}$. This order of the steps is essential. In general projection can increase $\ell_p$ error for $p>1$.
* **Uniformity when $p$ approaches one.** For the reported choice $r_j$, $\lambda r_j\le3j\sqrt\lambda$ and $2j^2/r_j\le j\sqrt\lambda+2j^2/R$ with $\lambda>0$, including rounding. The bound for $\lambda=0$ follows by $r_j=R$ when finite. For $\lambda=0,R=\infty$ the full item histogram already gives the response-row law to $\ell_1$ error $\delta$. For example $c_0=1/16$ works for the cutoff $J$ in the proof with Bernstein exponent $2j^2/r_j$. The exponent for every retained mode is below $H/2$, and at $j\le J/H$ it is bounded absolutely. The high-frequency coefficient sum contributes at most $C\sqrt{\delta}H/J\le C'/J$. This remains true if $J/H<1$. If the chosen integer $J$ is zero, one of the target terms is bounded below by an absolute constant. There is no hidden factor depending on $p$. The constant Chebyshev term is known. Uniform errors survive the minimum over the median and maximum over the item labels. Approximate maximization would cost an additional objective tolerance.
* **A single localized family for the two intermediate terms.** With $d=\lceil\log_2(8/\delta)\rceil$ and $M=\min(R,\lceil8H/\lambda\rceil)$ in the notation of the review, $M<d$ implies $R<d=O(H)$, so $1/R$ dominates both of those terms up to constants. In the other case $d\asymp H$, $u=\lceil8\sqrt{M/d}\rceil$ and $\widetilde g=1/(32du)\asymp1/\sqrt{MH}$. This is comparable to the larger of the two terms. If $\lambda=0$ and $R=\infty$ both terms vanish and this family is unnecessary.
* **Where the low-order event bound comes from.** Condition on the averaged row belonging to the special part, on its regular coordinate, and on the named columns. The orientation, node index and word are still random. At $r$ distinct relevant word positions the event is a Boolean function of $\eta W$ and $e\eta\kappa$ for version $e$. Subtract the versions and integrate the fair orientation $\eta$ to get $\mathbb E[\kappa f(W)]$ with $f$ odd under global reversal and $|f|\le1$. Repeated positions and the opposite orientations of fixed columns are handled by this function. The without-replacement coupling costs at most $r(r-1)/L'$ in this bounded expectation. For $r\le M$ the remaining Walsh tail has absolute value bounded by $(\sum_{l\ge2d}\binom rl u^{-2l})^{1/2}$. In fact the first surviving odd degree can only be $2d+1$ or larger. Since $r/u^2\le d/64$, the bound by $2\cdot2^{-d}\le\delta/4$ follows. The event bound must be doubled when expressed in $\ell_1$. The prescribed $L'$ allows for this.
* **Large orders.** The relevant $r$ counts distinct constrained word positions, after removing repeated positions. If $r>M$, the precision model demands $\lambda>0$ and $M=\lceil8H/\lambda\rceil$. Fix the orientation. For any pattern, ignore all constraints except the first $M$ distinct word positions. Its probability under either version is bounded by $(2/3)^M$, using the fixed counts in the slice and $L'\ge16M$. If the two probabilities each lie in $[0,b]$, the absolute difference is at most $b$. This is a cell bound. In conjunction with $\ell_1\le2$ it gives $\ell_p\le2(2/3)^{\lambda M}\le\delta$, including $p=\infty$. Uniform control of all orders is possible with this finite construction. Conditioning on fixed queried types before restricting the lists also justifies the optional size reduction. Empirical approximation within $\xi$ of the slice at orders up to $M$ adds at most $4\xi$ to the low-order $\ell_1$ comparison and at most $\xi$ to each of the two large-order cell bounds. The proposed $\xi$ is small enough in both places.
* **Whole-table consistency.** For the lower bound all reports can be the actual histograms of the plus table. Both versions have the same public dimensions. An estimator can use agreement among reported subsets, integrality, or unlimited computation and still faces the same two possibilities. The upper procedure needs no such consistency. Nothing here counts the samples needed to create those histograms.

## 2. Audit of the size theorem for different values

In a signed difference of two row histograms, vanishing through order $t$ and nonzero total support require at least $2^{t+1}$ points. Splitting on a varying coordinate gives two nonzero slices vanishing through order $t-1$. Equality at $N=2^t$ forces a difference in some $(t+1)$-coordinate test. On those coordinates the signed density is a multiple of parity. Each projected word occurs once in the union by counting, so there are no remaining free row multiplicities. Each extra column is a sign function of the projected word with all Walsh coefficients of degree at least two zero. Indeed testing that column against at most $t-1$ of the projected coordinates kills exactly the complement coefficients of degrees at least two. Squaring the remaining affine polynomial shows it is constant or a signed single coordinate.

The row-sum distributions agree by the other axis's order-one information. Applying the parity difference to the $(t+1)$-st power of the affine row sum leaves only $(t+1)!\prod_i a_i$. Some pair of column groups therefore has equally many copies of a coordinate and of its negative. Flipping that coordinate on the cube gives the opposite parity class, and the indicated permutation of columns identifies the two arrays up to row order. This proves equality of *values*. Such a column permutation may change the correct item choice.

For the upper examples in [the report](referee-precision.md), $m=2\lfloor t/2\rfloor+1$ deals with both parities of the order, since the largest relevant odd number of anchor factors is at most $m-2$. The parity-class average vanishes even after repeated columns have been reduced in pairs. The first example has total anchor multiplicity $A=10(2s-3)>3s$ at $s=2^{m-1}\ge4$, sufficient for the strict force on anchor labels. The two possible codes for $H/10$ are $2k-1$ and $2k-2s+3$. Their absolute-value multiplicities are at most three, and the single exception to $\operatorname{sgn}H=w_m$ gives sum $-2$. The cost for flipping $r,l$ words is at least $20(r^2+l^2)/3$ on the two mixed blocks, strictly greater than $4(r+l)+4rl$ at every nontrivial change. The oriented binary gain difference is $4/(A+s)^2$, with side $2(A+s)<42\cdot2^t$.

In the two-scale variant I get the same alternating-prefix formula. For the two ways to attain $h=0$, the parity of the head is $-1$ because its length is even. For $n=(q-1)/2$ and a shift $v$ with $0\le v\le n$,
\[
 \frac{\binom{2n}{n+v}}{\binom{2n}n}
 =\prod_{j=1}^v\left(1-\frac{2j-1}{n+j}\right)
 \le e^{-v^2/(2n)} .
\]
The terms with $v=B|h|>0$ cannot cancel the two middle contributions. The upper bound on a point mass follows by summing over a residue class modulo $B$ of the tail binomial distribution on the two monotone parts, leaving at most two central terms. This controls the sum of the least $r$ field magnitudes by a positive constant times $\omega r^2m/s$, and trivially by $\omega r$. Their average absorbs both the $2|U|(r+l)$ and $4rl$ penalties if the absolute constant in $\omega$ is sufficiently large. These two checks yield the stated $O(2^t)$ size with $\Omega(t^{-2})$ value gap. They do not establish that the larger $\Omega(t^{-1})$ gap fits the same size.

## 3. Audit of the supplied regret reduction

[The audited argument](regret.tex) gives the stated regret rate. My checks of the steps most exposed to a timing or label ambiguity are as follows.

1. In the stability inequality, the loss is twice the disagreement integral of the kernel. The negative contribution is bounded by $g$ times the disagreement mass inside the special block, at most one third of the exterior absolute integral. This gives the factor $4/3$. The majority anchor columns have mass at least $3/8$ of the whole column population. Multiplication by $|x_i-s|/2$ gives the factor $1/4$ in the weighted margin bound. The opposite upper bound follows from the row absolute mean. In particular $r=P^*\mathbf1$ is positive and the use of $|\cdot|$ in the stability inequality is valid.
2. For fixed columns, project the first group's observation to the distinct **old** column names including their orientations. The full list for this group is obtained by repeating the named coordinates. One can also use one representative per unoriented name and complement some coordinates. In either description this is an injective embedding of the pattern alphabet, retaining its $\ell_p$ distance. The second group contributes the same vector in both versions. For fixed rows, the pair $(\tau,\nu\tau)$ is uniform and independent of the old and fresh coordinates and of the role. The two subvectors of signs use disjoint independent inputs after this change of variables. If $Q$ is the second group's common pattern law, the difference of the full laws is $D\otimes Q$ and its $\ell_p$ norm equals $\|D\|_p\|Q\|_p\le\|D\|_p$. This proves the claimed comparison without invoking $\ell_p$ contraction for arbitrary channels.
3. A fixed item labeling gives fractional half-differences on the old columns. Conditional on the old index and on the shared role, the two conditional labels for $\nu=\pm1$ are $a_j\pm b_j$, and $|a_j|+|b_j|\le1$ exactly. The ordinary part contributes at most $(1-\omega)L$. The shared part costs the stated maximum plus the stability penalty. Since $9\omega<1$, maximizing over the first group's row signs can be relaxed to the displayed bound. This relaxation can be made separately in each world for the same item labels. The oracle for each version realizes its maximum by using $+1$ on ordinary columns and either $+1$ or $\nu$ on the others. Every such pure sign vector is realizable by balanced labels after the orientation doubling.
4. In the average regret bound, write $\frac12(D(P_+)+D(P_-))$ explicitly for the averaged $D$ in the ordinary part. This cancels with exactly the same term in the average oracle value. At the smallest special type the shared-column gap is $g\mathbb E\kappa/8$. That type has mass at least $1/8$ since $|w_0|=1$ and $\sum|w_i|<2$. The sign objective thus has average regret at least $g/3072$ before replacing the coarse kernels, using $\omega=1/16$ and $\mathbb E\kappa>2/3$. The corresponding binary lower bound includes another factor $1/2$. For an explicit error budget take each conditional residual operator norm at most $g/2^{15}$. Cauchy–Schwarz over block masses preserves this bound globally, and the oracle and the fixed choice can each change by at most one residual norm in the sign objective. Increase the number of shift blocks or the slice length and regular coordinates accordingly. For the optional empirical compression reduce the covariance budget too.
5. In the all-order shift construction the window shifts by $s_{n+j}-s_j=-2(-1)^j$ for $j<u$, with starting sum $n-u$. Thus the stated scores and the $1/(2n)$ integrand gap hold. Every row and column has at most $2u$ negative entries. If the negative label fractions after simultaneous reversal are $p,q$ with $p+q\le1$, then $D_0=p+q-2pq\ge(p+q)/2$. At most $(2u/n)(p+q)\le D_0/4$ disagreement mass can be on negative entries. The stability inequality follows. The transcript bound is valid at all orders since $n-1$ entire rows can be paired with identical rows in the other array, retaining the same orientation. Symmetry gives this for columns as well. Here $u/n=1/16$. The sign objective gap is at least $1/(1024 n)$ before errors, so taking residuals below $1/(8192n)$ suffices.

## 4. A shorter alternative with identical gains and user optimizers

This is a new deduction. It avoids the auxiliary row group. A single type of column with an undisclosed orientation suffices. The argument also makes the hard pair isomorphic by an item permutation. All item names at which actions must be taken remain fixed.

### A word and a sign

Use the word law of the [exact construction](../intersections/higher-constructions.md) or the localized law in [the precision proof](referee-precision.md). We need a finite rational law on $(S,\kappa,Z)$ with $\kappa\in\{-1,1\}$ and $Z$ a sign word on a finite set of positions. Under the uniform measure on positions $q$, write
\[
 S=\mathbb E_q Z_q\ge g>0,\qquad
 b=\mathbb E\kappa>0,\qquad
 \rho=\|Z_q-S\|_{2\to2}<g/8 .
\]
The last norm is that of the kernel from positions to words in probability units. Take the number of shift blocks sufficiently large in the exact construction, or increase $L'$ in the localized construction. For example the bounds $B(L-1)\ge256/g^2$ or $L'-1\ge256/g^2$ suffice, respectively. The required moment conditions or error bounds continue to hold. Use $h=g/2$ and rational masses, which the given laws permit.

Take the word law and an independent fair orientation $\eta$ as the row population. For columns take one extra type $*$ with mass $h/(1+h)$ and the word positions uniformly with remaining mass $1/(1+h)$. Give every column type independent fair orientation $\tau$. In world $e=\pm1$ the centered entries $2X_e-1$ are
\[
 \eta\tau Z_q\quad\text{at a word position},\qquad
 e\eta\tau\kappa\quad\text{at }* .
\]
Use exact uniform replication to realize the rational laws and equalize side lengths if desired. This is a half-regular binary table. Reversing the two orientations at $*$ is a permutation of the named items taking one table to the other. It preserves every row histogram of every order, the optimal value and the value achievable for every fixed user assignment.

For fixed columns all observations are functions of $(\eta Z_{q_1},\ldots,\eta Z_{q_r},e\eta\kappa)$, where the positions are distinct and the last coordinate is used only when $*$ is requested. Repetitions and fixed orientation changes embed this pattern in a larger one. At exact precision, a product can differ only with an odd number of $*$ factors and an odd number of word factors. After cancellation its expectation vanishes by the odd moment identities. At limited precision the two cases $r\le M$ and $r>M$ in [the localization proof](referee-precision.md) apply directly. There is no need to multiply by the old special mass $1/4$. That proof gives a valid bound conditional on the averaged row being special. The displayed $\ell_1$ bound $2(\delta/16+\delta/4)$ and $\ell_p$ bound $2(2/3)^{\lambda M}$ are already below $\delta$.

For the floor term $\delta$ use instead a word consisting of a single positive letter, $S=g=1$, $\rho=0$, and a sign with rational mean $b=1/\lceil2/\delta\rceil$. Even the entire oriented row law over all item names has $\ell_1$ difference at most $2b\le\delta$ since the two worlds replace the sign law by opposite biases. The row-count and orientation conditions remain exact.

### Exact evaluation of the two-input decision

For a fixed balanced item assignment let $v_q,u\in[-1,1]$ be the half-differences of the item labels across orientations at $q$ and at $*$ respectively, averaging first over any duplicates. The best user assignment, chosen after observing the table, realizes
\[
  2(1+h) F_{X_e}(y)=
       \mathbb E\, |T+e h\kappa u|,\qquad T=\mathbb E_q Z_q v_q .
\]
Indeed the user pair with orientations $\eta=\pm1$ can take opposite labels according to the sign of the inner score, with ties arbitrary on the pair. No assignment can exceed the absolute value. Pure signs $v_q,u$ can all be implemented by a balanced item assignment.

Reverse all item signs if necessary to set $s=\mathbb E_q v_q\ge0$. Write $T=sS+D$. Since the residual kernel annihilates constants,
\[
       \mathbb E D^2\le \rho^2(1-s^2),\qquad \mathbb E D=0 .
\]
The final identity uses $\mathbb E Z_q=\mathbb E S$ at every position. This follows from exchangeability or the cyclic shifts in the word laws. The one-letter example has the same property.

If $s\ge3/4$ then $s S+eh\kappa u\ge g/4$. For $x\ge g/4$ one has $(-x-D)_+\le D^2/(4x)\le D^2/g$. Consequently
\[
  \mathbb E |T+e h\kappa u|
    \le s\mathbb E S+e h u b+2\rho^2(1-s^2)/g
    \le \mathbb E S+e h u b .
\]
The second inequality is strict for $s<1$ because $\mathbb E S\ge g$ and $4\rho^2/g<g$. This bounds the score in one world by $\mathbb E S+h b$ and the average between the two worlds for a common action by $\mathbb E S$.

If $s<3/4$ then convexity in $s$ gives
\[
  \mathbb E|T+e h\kappa u|
      \le s(\mathbb E S+h b)+(1-s)h+\rho
       <\mathbb E S+h b
\]
since $(1-s)(\mathbb E S+h b-h)>g/8$. The average of the two absolute values is $\mathbb E\max(|T|,h|u|)\le3\mathbb E S/4+\rho<\mathbb E S$.

The unique optimizing labels in world $e$, up to simultaneous reversal, are $v_q=1$ for all $q$, $u=e$, and row labels $\eta$. In particular the user assignments are identical. Strictness holds for every fractional competitor except those two pure choices since $b>0$ and $S+e h\kappa u>0$ when $s=1$. The common gain and exact minimax expected regret over the two inputs are
\[
      \Delta(X_e)=\frac{\mathbb E S+h b}{2(1+h)},\qquad
      \mathcal R_{\rm pair}=\frac{h b}{2(1+h)} .
\]
For the lower bound average the two versions equally. For the upper bound take $v_q=1$ and draw $u$ as a fair sign, never using the unknown version. Thus the item decision rate follows from the same orders for $g$ in the exact and localized constructions, where $b>2/3$. In the remaining single-letter example $b\asymp\delta$. No prior over users is needed. The two versions simply test the worst-case guarantee. Knowing that the tables are identical up to item permutation cannot identify the correct partition of the *named* items.


## 5. The first possible sizes for item regret

This is a further finite check of the distinction between estimation and action. Consider exact observations through order $t\ge2$ on both sides. Sizes are even. Among general binary tables, the smallest possible number of rows at which positive worst-case item regret occurs is
\[
       N_*(t)=2^t+2\mathbf1\{t\ \text{even}\}.
\]
This is also the smallest possible square side. If the number of rows can vary arbitrarily, the smallest number of columns is
\[
             M_*(t)=2\lceil t/2\rceil+2 .
\]
These are separate extrema. The row examples for odd $t$ are half-regular. The constructions for even $t$ at the minimal row count and for the minimal number of columns use general binary tables. I do not claim those two sufficiency assertions with all margins fixed.

### Necessary conditions

If $N<2^t$, the full multiset of row patterns is determined by the support argument in Section 2. Thus the value of every fixed item split is known. At $N=2^t$ with $t$ even, the two parity classes described there have $m=t+1$ odd. Global reversal of the $m$ bits swaps the two classes. For any fixed item split, the contrast on each row is an affine function of those bits. Its distribution is therefore reflected about a constant center under the swap. The best balanced user score, equal to mean absolute deviation about a median, is unchanged. This establishes the row lower bound. It allows the two matrices themselves to differ.

If $M\le t$, the largest item histogram gives the entire row law. If $M=t+1$, the only potentially missing Walsh coefficient of the row law is the full product. Each named row has a known count of positive entries by the user-side singleton histogram. It determines the product of its $M$ signs. Averaging thus gives the last coefficient. Since $M$ is even, the lower bound on the column count follows.

### A sharp row example for odd orders, including exactly five

Let $t$ be odd, $m=t+1$ even, $s=2^t$. Use all length-$m$ sign words $w$ of product $e$ as rows in world $e=\pm1$. For each coordinate $j$ place $a_j$ copies of the two columns $w_j,-w_j$. Convert signs to bits. Name the rows of world $-$ by reversing the first coordinate of the corresponding row in world $+$. Swapping the first item pair, including all its copies, takes one table to the other. Every user histogram agrees at all orders. The item histograms agree through order $t$ since any $t$ underlying bits are uniform. The margins are half.

Write $A=\sum_j a_j$, and let $v_j$ denote the half-difference of item labels at the two orientations of coordinate $j$, averaged over copies. At an item split the gain with optimal users is
\[
             \frac{1}{2A}\mathbb E_e\left|\sum_{j=1}^m a_j v_j w_j\right|.
\]
This uses the symmetry $w\mapsto-w$ within each parity class. Every pure vector $v$ can be implemented. By convexity in the whole box the maximum of each gain or their average occurs at pure signs. At such signs the distribution depends on $e\prod_j v_j$. If $\mathbb E$ averages the full cube, put
\[
        C=\mathbb E\left|\sum a_j w_j\right|,\qquad
        B=\mathbb E\left[\left|\sum a_j w_j\right|\prod_j w_j\right].
\]
The common optimal value is $(C+|B|)/(2A)$ and the best common average is $C/(2A)$. Randomizing over signs with the two parities equally attains that average in each world, so the minimax regret on the pair is $|B|/(2A)$.

With one copy of each pair, $C=m\binom{m}{m/2}/2^m$ by summing the binomial tails. Averaging the last two bits with the parity weight converts absolute value into the indicator that the other $m-2$ bits sum to zero. Indeed $(|z+2|+|z-2|-2|z|)/4$ equals that indicator for even $z$. Thus
\[
       B=(-1)^{m/2-1}\binom{m-2}{(m-2)/2}2^{-(m-2)}.
\]
At $m=6$ this gives the $32$ by $12$ example with common gain $3/16$ and minimax regret $1/32$. It also serves at orders two through four. All histograms through five and all balanced item actions are independently enumerated below.

For a square example set $A=2^{m-2}$ and make the $a_j$ as equal as possible. Replacing equal real weights $A/m$ by these integers changes $B$ by at most $\sum_j|a_j-A/m|\le m/2$, using $2r(1-r/m)$ when $r=A\bmod m$. For even $m\ge10$ the original magnitude is strictly larger than this. Indeed $\binom{2k}k/4^k\ge1/(2\sqrt k)$ by the ratio recursion starting at $k=1$, and $2^{m-2}/(m\sqrt{2(m-2)})>m/2$ at $m=10$ with increasing ratio thereafter. For $m=4,8$ the equal weights are integers. For $m=6$ the weights $(2,2,3,3,3,3)$ give $B=3/4$ by direct enumeration, and the pair regret is $3/128$. In particular at these side lengths the gap in *regret* can be of order $t^{-3/2}$, while there can be no nonzero gap in *value* at $N=2^t$.

### A sharp row example for even orders

Let $m=t+1$ be odd and $s=2^t$. Take the same parity-class design on $s$ rows with $A=s/2+1$, $a_j$ as equal as possible, and $a_1=\min a_j$. Add two identical rows. Both signs in the first coordinate pair are positive there, and each other pair has signs $(+1,-1)$. Then $N=M=s+2$. Swapping the first pair leaves the extra rows unchanged. The two-sided histograms coincide as before.

For a fixed assignment let $u_j$ be the half-sum of the two labels averaged over copies. Then $|u_j|+|v_j|\le1$ and $\sum a_j u_j=0$. On ordinary rows the unnormalized contrast is $R=\sum a_jv_jw_j$. On the additional rows it is $C=a_1u_1+\sum_{j>1} a_jv_j$, so $|C|\le K:=A-a_1$ by the two constraints. The score before dividing by $2AN$ is the sum of the largest $N/2$ contrasts minus the sum of the smallest $N/2$. It is convex in $(v,C)$ as a maximum of linear forms. For the gain in a single world or its average over the two worlds, relax to the product box $|v_j|\le1, |C|\le K$ and maximize at its vertices.

At a vertex the ordinary distribution depends only on the effective parity $e\prod_j v_j$. The two possible multisets are negatives of one another by global reversal. The sign of an ordinary contrast is the unweighted majority sign after absorbing the $v_j$ into the words. For $m=3,5,7$, the largest $(m-1)/2$ weights sum to less than $A/2$ by direct substitution. For odd $m\ge9$ the same strict inequality follows from $(m-1)\lceil A/m\rceil<A$, since $A/m>m-1$ in that range. On either parity class the difference in counts of positive and negative majorities has absolute value $\binom{m-1}{(m-1)/2}\ge2$ by the alternating binomial prefix identity. Thus one class has its two middle contrasts $0<l\le r$ and the other has $-r\le-l<0$. All middle contrasts belong to $[-K,K]$ since only the extreme all-equal words can have magnitude greater than $A-2a_1$.

Let $D$ be the ordinary sum of absolute deviations at a median, common to both classes. For $C=K$, the upper ordinary middle remains a median after adding two copies of $K$. The resulting scores are $D+2(K-r)$ and $D+2(K+l)$. The case $C=-K$ interchanges these scores. Both possibilities are achieved with $v_j=1$ for $j>1$, $v_1=\pm1$, $u_j=0$ and hence $C=K$. The box bound is attained for each separate maximum and for the average maximum. The minimax regret on the pair is $(l+r)/(2AN)>0$, attained by mixing the two choices equally. This proves the remaining square and minimum-row claims.

### Attaining the minimum number of items

Put $2d=2\lceil t/2\rceil$, $m=2d+1$ and $s=2^{2d}$. Use $s$ parity-class rows with columns $(w_1,-w_1,w_2,\ldots,w_m)$, so $M=2d+2$. Add $s$ identical rows with a positive sign only at column $w_2$. The first-pair permutation and parity argument again apply to all specified histograms.

Orient a balanced item vector with the label of $w_2$ positive. The extra rows then have sign dot product 2, which is a median for the entire population. On the ordinary rows let $X$ be the contribution of the last $2d$ columns, distributed as the sum of $2d$ independent signs. If the first pair is labeled alike, the expected absolute deviation on an ordinary row is $L=\mathbb E|X-2|$. For opposite labels their contribution is $2\mu(-1)^{X/2}$, where $\mu$ is the world sign times the first label times $(-1)^d$ times the product of the last $2d$ labels. Write $p_j=\Pr(X=j)$. Pairing positive and negative values of $X$ gives
\[
   \mathbb E|X+2\mu(-1)^{X/2}-2|
           =L+2p_2-2\mu(p_0-p_2).
\]
Only $X=0,2,-2$ can leave an uncanceled change. Here $p_0>p_2>0$. Either sign of $\mu$ is feasible by switching the first pair and balancing the remaining labels. The best common average is $L+2p_2$ and the oracle obtains $L+2p_0$, in these units. Dividing by $4M$ for the sign-to-bit conversion and the half-population weight gives strictly positive regret, as required.

## 6. Independent synthetic checks

I used the root project with CPython 3.12.16 and lock-file SHA-256 prefix fbc425c3b208. There are no external data, training splits or random draws. The source below has SHA-256 prefix 5745eeec9692, counting one trailing newline. The parity, split and slice computations use integers or exact rationals, with ordinary floating arithmetic only for scale choices and exponential bounds. No individual records were accessed.

* I generated all 1,585 labeled item subsets of sizes one through five and all 924 balanced item actions for the $32$ by $12$ witness. Identical full user histograms follow from checking its exact paired column permutation. The raw oracle optima were both 144 and the largest sum with one common item action was 240, in units of $1/(2\cdot32\cdot12)$.
* The square examples at orders two through nine attained, respectively, positive pair regrets $1/18,1/16,1/162,3/128,2/1089,5/256,13/33282,215/16384$. The order-seven fraction corrects a transcription error in the pre-review list, SHA-256 prefix e9551c702800. The [independent recheck](referee-final-decision.md) and the unchanged code below both give $5/256$. The separate checks of the minimum item axis used all balanced actions for 4, 6, 8 and 10 items.
* Five all-order shift sizes passed the row-law coupling and score formulas. I checked 30 cases of the localized word bound by exact without-replacement pattern counts, using the large-order cell estimate across the cutoff when applicable. A five-scale computation on the coarsened word kernel checks the sign and averaging factors in the alternative regret proof. Finite checks do not certify asymptotic orders.

Run from the repository root.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
taskset -c 6,7 uv run --locked --offline python -W error -B - <<'PY'
from collections import Counter
from fractions import Fraction as Q
from itertools import product, combinations
from math import prod, comb, floor, ceil, log, log2, sqrt, exp, lcm
import sys
assert __debug__
print(sys.version.split()[0])

def words(m):
    return [w for w in product((-1, 1),repeat=m) if prod(w)==1]

def dev(x):
    y=sorted(x)
    n=len(x)//2
    return sum(y[n:])-sum(y[:n])

def corners(t, rectangular=False):
    odd=t%2
    m=t+1
    n=(1<<t)+(0 if odd else 2)
    a=[1]*m if rectangular else [(n//2+j)//m for j in range(m)]
    assert min(a)==a[0] and max(a)-a[0]<=1 and m>=3
    A=sum(a)
    k=A-min(a)
    vals=[]
    for e in (1,-1):
        w=[(e*z[0],)+z[1:] for z in words(m)]
        scores=[]
        config=[]
        for v in product((-1,1),repeat=m):
            J=[x*y for x,y in zip(a,v)]
            x=[sum(u*y for u,y in zip(z,J)) for z in w]
            if odd:
                scores.append(dev(x))
                config.append(v[1:]==(1,)*(m-1))
            else:
                for c in (-k,k):
                    scores.append(dev(x+[c,c]))
                    config.append(sum(J[1:])==c)
        vals.append(scores)
        assert max(s for keep,s in zip(config,scores) if keep)==max(scores)
    F,G=vals
    assert max(F)==max(G)
    game=2*max(F)-max(f+g for f,g in zip(F,G))
    assert game>0
    gain=Q(max(F),n*2*A)
    regret=Q(game,2*n*2*A)
    if odd:
        u=[sum(x*y for x,y in zip(w,a)) for w in product((-1,1),repeat=m)]
        c=sum(abs(v)*prod(w) for v,w in zip(u,product((-1,1),repeat=m)))
        assert regret==Q(abs(c),(1<<m)*2*A)
    else:
        h=dev([sum(u*y for u,y in zip(z,a)) for z in words(m)])
        x=sorted(sum(u*y for u,y in zip(z,a)) for z in words(m))
        r,q=sorted(abs(x[len(x)//2-i]) for i in range(2))
        assert gain==Q(h+2*(k+r),n*2*A)
        assert regret==Q(r+q,n*2*A)
    print("square" if not rectangular else "paired", t,n,2*A,gain,regret)
    return gain,regret

for t in range(2,10):
    g,r=corners(t)
    if t==5:assert (g,r)==(Q(3,16),Q(3,128))
assert corners(5,True)==(Q(3,16),Q(1,32))

def narrow(d):
    m=2*d+1
    W=words(m)
    scores=[]
    for e in (1,-1):
        T=[(e*w[0],-e*w[0])+w[1:] for w in W]
        X=T+[(-1,-1,1)+(-1,)*(m-2)]*len(W)
        z=[]
        for s in combinations(range(m+1),(m+1)//2):
            y=[1 if i in s else -1 for i in range(m+1)]
            z.append(dev([sum(a*b for a,b in zip(row,y)) for row in X]))
        scores.append(z)
    F,G=scores
    assert max(F)==max(G)
    gap=2*max(F)-max(f+g for f,g in zip(F,G))
    assert gap==4*(comb(2*d,d)-comb(2*d,d+1))
    print("few items", len(X),m+1,len(F),Q(gap,4*(m+1)*len(X)))
for d in range(1,5):narrow(d)

def hist(m):
    W=words(m)
    T=[[tuple(x for i,z in enumerate(w) for x in ((-z,z) if i==0 and e<0 else (z,-z))) for w in W] for e in (1,-1)]
    X,Y=T
    assert all(sorted(u)==sorted(v) for u,v in zip(X,Y))
    assert [x[1::-1]+x[2:] for x in X]==Y
    n=0
    for s in range(1,m):
        for I in combinations(range(2*m),s):
            P,Q=[Counter(tuple(w[i] for i in I) for w in A) for A in T]
            assert P==Q
            n+=1
    vals=[]
    for A in T:
        z=[]
        for s in combinations(range(2*m),m):
            y=[1 if i in s else -1 for i in range(2*m)]
            z.append(dev([sum(l*r for l,r in zip(row,y)) for row in A]))
        vals.append(z)
    F,G=vals
    assert (max(F),max(G),max(f+g for f,g in zip(F,G)))==(144,144,240)
    print("labeled histograms, balanced actions",n,len(F))
hist(6)

for n in (32,128,160,256,352):
    u=n//16
    s=[1]*(2*n)
    for i in range(u):
        s[i]=(-1)**i
        s[i+n]=-s[i]
    A=[tuple(s[i:i+n]) for i in range(n)]
    B=[tuple(s[i+1:i+n+1]) for i in range(n)]
    assert A[1:]==B[:-1]
    assert sum((Counter(A)-Counter(B)).values())<=1
    R,T=[[sum(w) for w in zip(*K)] for K in (A,B)]
    h=n-u-1
    assert [r-h for r in R[:u]]==[(-1)**i for i in range(u)]
    assert [r-h for r in T[:u]]==[-(-1)**i for i in range(u)]
    assert sum(max(a,h)+max(b,h)-max(a+b,2*h) for a,b in zip(R,T))==u
print("shift check OK")

# Check the two precision bounds on exact slice laws. Each binomial coefficient
# counts the multiplicity of an ordered pattern with fixed number of ones.
def exactnorm(d,u,L,r):
    z=[1,8]+list(range(32,32*d,32))
    raw=[Q(1,x*prod(x*x-y*y for y in z if x!=y)) for x in z]
    c=lcm(*(x.denominator for x in raw))
    w=[int(x*c) for x in raw]
    N=sum(map(abs,w))
    assert 3*abs(sum(w))>2*N
    assert sum(x*abs(y) for x,y in zip(z,w))<3*N
    p=[L//2+L*t//(64*d*u) for t in z]
    totals=[sum(f*comb(k,l)*comb(L-k,r-l) for f,k in zip(w,p)) for l in range(r+1)]
    dif=[Q(abs(x-y),2*N*comb(L,r)) for x,y in zip(totals,reversed(totals))]
    TV=sum(dif)
    ub=max(v/comb(r,l) for l,v in enumerate(dif))
    return TV,ub

cnt=0
for H2 in (2,3,4):
    delta=Q(1,2**H2)
    H=H2*log(2)
    d=H2+3
    for p in (1,1.5,2,4,float('inf')):
        lam=1-1/p
        for R in (2*d+1,4*d):
            r0=ceil(8*H/lam) if lam else R
            M=min(R,r0)
            u=ceil(8*sqrt(M/d))
            B=64*d*u
            L=B*ceil((1+64*(32*d*u)**2+16*M**2/delta)/B)
            tv,g=exactnorm(d,u,L,M)
            assert 2*tv<=delta and g<=tv
            if M<R:
                tv,g=exactnorm(d,u,L,M+1)
                assert g<=Q(2,3)**M
                assert 2*(2/3)**(lam*M)<delta
            cnt+=1
print("independent slice norm cases",cnt)

# A low-dimensional exact check of the interpolation near an action tie,
# using the no-residual version before the binary lift.
for d in range(1,6):
    z=[1,8]+list(range(32,32*d,32))
    w=[Q((-1)**d,x*prod(x*x-y*y for y in z if x!=y)) for x in z]
    N=sum(map(abs,w))
    b=sum(w)/N
    m=sum(x*abs(y) for x,y in zip(z,w))/N
    assert b>Q(2,3)
    pairs=[]
    for u,v in product(range(-16,17),repeat=2):
        pairs.append(tuple(sum(abs(y)*abs(x*v+Q(1,2)*u*e*(1 if y>0 else -1)) for x,y in zip(z,w))/(N*16) for e in (1,-1)))
    assert [max(a) for a in zip(*pairs)]==[m+b/2]*2
    assert max(sum(a) for a in pairs)==2*m
print("coarse extrema OK")
PY
~~~
