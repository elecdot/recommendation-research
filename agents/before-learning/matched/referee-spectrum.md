# Referee report on what the report law controls

I reviewed [the extension on the law of reports](referee-learning.md#extension-note-on-the-law-of-reports) at Git blob `a4da069871614bc16da786156315afdd74b3b873` against [onset.tex](onset.tex), [marginal.tex](marginal.tex) and [learning.tex](learning.tex) at `4a31c5c6`. The results in Parts II through VI below are my own proposed extensions. They need separate scrutiny before inclusion in a paper.

## Part I. Verdict on the earlier extension

**The spectral bounds and their claimed minimax orders check out.** I would include the centered statistic, the operator bound, the class theorem and a warning about its interpretation. I would give priority to the fixed-law result in Part II if space permits. For exchangeable reports it determines the largest possible gain and the cost of approaching the oracle up to constants depending only on the alphabet size. Parts V and VI show why the corresponding difficulty can be harder to estimate than the decision is to learn.

I use the manuscript's information protocol throughout. One person supplies a fresh table. At depth $m$ the learner reads $m$ reports without replacement and only the final outcome. The results on depth below $m$ allow both readings on every queried item. A policy's matching guarantee is conditional on each fixed table. I use $p=m-1$, $d=\binom nm$, $\alpha=p!/m^m$, the earlier note's second moment $G=\mathbb E\psi\psi^\top$ and its top eigenvalue $\lambda$ on $\ker\partial_p$. All rate constants may depend on fixed $m$, and rate statements assume sufficiently large $n$ depending on $m$.

### Audit of the proof

- **Centering.** Alternation gives $\partial_p c_j=0$ even on deleting item $j$ from the ground set, and $\sum_j\|c_j\|_2^2=m\|c\|_2^2$. The expansion against a cycle kills every term with a constant column. The two Cauchy inequalities yield exactly $\tfrac12\sqrt{mn\lambda}\|c\|_2$. A centered minor has value $\epsilon_h/m$. Given the last identity, averaging over the other orders leaves their parity product unchanged. Averaging over the last identity gives the remaining $1/m$. Thus the bounded statistic has the stated expectation. In the discovery lift $c=2(p_+-p_-)$ the loss has the stated mean. The centered hull still obeys the finite-product bound. These changes remove an estimator's factorial multiplier. Constants in the lower bounds and the projection geometry still depend strongly on $m$.
- **Exchangeability.** Orient common vertices first. The entry for two $p$-sets differing by one vertex is then the same for every such pair. Restoring increasing orders multiplies it by precisely the product of the two deletion signs. Two exclusive vertices can be swapped to kill any more distant entry. This works also at $p=1$, with the empty common face. The Rayleigh test $\partial_m e_F$ is valid because it is a cycle. Its squared norm is $m$. Hence $\lambda=\mathbb E A/(md)$ under item exchangeability, where $A=\prod_a |C_a|$. The trace upper bound for arbitrary laws uses the complete-simplex Laplacian. [Parzanchevski, Rosenthal and Tessler, Proposition 3.1](https://www.ias.edu/sites/default/files/math/csdm/14-15/ParRosTes.pdf#page=13)
- **The sharp class theorem.** For one orientation pair let $U,V$ be the two indicators of label $k$. The conditional mean of the tie-broken sign given both reports is $U-V$. This proves both the one-report formula and independence across pairs. Copy blocks of the Gram matrix have eigenvalue $\alpha$ times their multiplicity. With one selected orientation per group, conditioning the bounded odd functions first on the selected latent signs is legitimate. The reports only update independent signs of those pairs. The probe determinant after integration is $m^{-p}\det(I-\mathbf 1\mathbf 1^\top/m)=m^{-m}$. The terminal gate contributes $1/m$. The resulting coefficient signs cancel in every missing slot and attain the box optimum simultaneously. On a fixed adaptive path only the selected labels are constrained. No latent sign from a missing group can be inferred. The bound on transcript divergence and the two-world argument with a shared terminal bit follow. Mixing with an independent reference per person is legitimate by joint convexity of conditional divergence at a fixed preceding history.
- **Rounding.** If $r_*=\max(n^p/R,\min(\sqrt{N/n},n^p))$, the clipped ceiling gives $\ell^p\asymp_m r_*$. Off the upper clip $a\le n/(4p\ell)\le R^{1/p}$. At the clip $a=1$ for large $n$. The signal $r_*^{-1/2}\wedge\sqrt{nr_*/N}$ gives precisely the claimed minimum. Disclosure of the report law is allowed separately for each such family. One fixed disclosed worst law simultaneously for all budgets is a stronger assertion.
- **Scope.** The law-specific counterexample at $\lambda=\alpha$ is correct. The hidden-block example also works. In the latter the shared anchor is independent of the blocks given their hidden sign. Only the undeleted whole-block minor correlates with the tilt in each conditional mean. The depth needed to identify $\lambda$ can in fact be stated for every $n$ as in Part III. Equality of all single-item report laws, independence of nonidentically distributed reports, exchangeability of $X$, and exchangeability of $(X,Y)$ have different consequences. The last forces $w=0$ by a two-row swap. The learning lower bounds exploit the freedom in $Y$ given $X$.
- **One fixed table.** The balanced example's transport proof is sound. A martingale increment has mean zero over its own representative, so summing all incident pair differences divided by $s$ gives that increment. For a face missing class $b$ and doubling $a$, move the duplicate to a fixed position before orienting the remaining list. The sign is then independent of which missing representative was deleted. Conditional averaging over class $b$ reduces the difference of two signs to $[\operatorname{sgn}(z+2)-\operatorname{sgn}(z-2)]/2$. This also works if $b$ comes after $a$, since that sign has already been integrated out. The claimed unit capacity follows. Different class sizes would introduce $s_b/s_a$, and a biased missing sign would change the average. An arbitrary bounded mean-zero array on transversals need not extend. For two equal classes of size $s>1$, assign $+1$ to every transversal through one fixed first-class vertex, and $-1/(s-1)$ to all other transversals. That vertex needs $s$ units of compensating flow through just $s-1$ edges of unit capacity.
- **Other baselines.** The earlier pointwise density sandwich on every distinct-symbol row is sufficient. Merely having a uniform marginal on unordered sets gives no such guarantee. At $m=2$ choose a uniform unordered pair and always present its smaller index first. The support is acyclic and replacement is frozen. The full fixed-baseline problem beyond these conditions remains open here.

## Part II. A fixed-law theorem for every item-exchangeable report distribution

This part uses a different minimax question. Fix the entire item-exchangeable law $P$ of $X$ and maximize regret only over the conditional laws of $Y$ given $X$. The lower bounds allow $P$ to be known. The upper bounds can be attained simultaneously for all such $P$ without being told it. Allow all outcomes in $[0,1]$ or impose $Y_i=0$ unless $X_i$ equals one specified label. Denote the allowed labels by $\mathcal A$, either all labels or that singleton. Only the lower bounds use binary outcomes.

Write $s_a=|C_a|$ and $A=\prod_a s_a$. Define
$$
 K_a=\begin{cases}
 (s_a-1)/(n-m)&A>0,\\
 0&A=0,
 \end{cases}
 \qquad
 R_a=\frac{\sqrt n}d\mathbb E[K_a\sqrt A],\qquad
 D_a=\frac1d\mathbb E[K_a A].
$$
For any fixed list of $m$ distinct items let $E_{ab}$ be the event that the first $p$ reports contain every symbol except $b$, each once, and the final report is $a$. Put
$$
 P_{ab}=P(E_{ab}),\qquad P_a=\min_b P_{ab},\qquad
 P_{\Delta}=P_{aa}=\mathbb E A/(md).
$$
The diagonal is constant. $P_a$ measures the least frequent of several events carrying the same component of the objective. All these quantities refer to a fresh person.

**Claim.** The minimax risks up to factors depending only on $m$ are

| Training | Replacement | Discovery |
| --- | --- | --- |
| Free | $\sum_{a\in\mathcal A} (R_a\wedge\sqrt{dP_a/N})$ | $\sum_{a\in\mathcal A} (D_a\wedge\sqrt{dP_a/N})$ |
| Matched to uniform, or precommitted | same as free | $\sum_{a\in\mathcal A} (D_a\wedge\sqrt{dP_a\log d/N})$ |
| At most $m-1$ probes, any budget | $\sum_{a\in\mathcal A}R_a$ | $\sum_{a\in\mathcal A}D_a$ |

The last row also gives the respective suprema of oracle gains over conditional outcome laws, up to the same convention on constants. Zero rates are literal. For all labels allowed, the two oracle scales simplify to $\sqrt n\,\mathbb E\sqrt A/d$ and $\mathbb E A/d$. The earlier spectral bound uses $\sqrt{\mathbb E A}$ where this result uses $\mathbb E\sqrt A$.

For example, at one fixed histogram with all labels present and all outcomes allowed, replacement costs $\sqrt{nA}/d\wedge\sqrt{A/N}$ and unrestricted discovery costs $A/d\wedge\sqrt{A/N}$. For a single allowed label $a$ at that histogram replace the radii by $K_a$ times the preceding radii and the variance term by $\sqrt{K_a A/N}$. Indeed $P_a\asymp_m K_a A/d$ there, by omitting a most frequent label. A singleton class allows no movement within that class.

With all labels allowed, discovery simplifies even for arbitrary mixtures. The free rate is $\lambda\wedge\sqrt{d\lambda/N}$ and matching or precommitment inserts $\log d$ under the square root. Indeed $P_\Delta=\lambda$, every $P_a\le P_\Delta$ and some $D_a\ge P_\Delta$ with $P_a\gtrsim_m D_a$ by the counting bound below.

Replacement needs more care. With $m=5$ and $n\equiv1\bmod4$, take the histogram $(n-4,1,1,1,1)$ except with probability $n^{-7/4}$ when it is $(1,u,u,u,u)$ with $u=(n-1)/4$. The two products are of order $n$ and $n^4$. For the first label, numbered zero, $R_0\asymp n^{-4}$ and $P_0\asymp n^{-3}$ by omitting a different label. Each other $R_a\asymp n^{-17/4}$ and $P_\Delta\asymp n^{-11/4}$. At $N\asymp n^{41/4}$ the sum of minima is of order $n^{-33/8}$. The simpler expression $(\sum_a R_a)\wedge\sqrt{dP_\Delta/N}$ gives $n^{-4}$, too large by a growing factor.

### Upper bounds with the law known

Given $s$, the reports are a uniform permutation of the multiset, by exchangeability. This conditioning on counts is the finite exchangeability representation. [Niepert and Domingos, §2](https://proceedings.mlr.press/v32/niepert14.pdf#page=2)

First isolate the outcome column $Y_i\mathbf1\{X_i=a\}$. At $A=0$ every change is zero. At $s_a=1$ balance within the singleton also forces zero. Otherwise, conditional on $s,X_j=a$, the other $n-1$ reports are exchangeable with product of class sizes $A'=A(s_a-1)/s_a$. For the slice $c_j$ the conditional second moment is $A'\|c_j\|_2^2/[m\binom{n-1}m]$. Bound the outcome by one and sum over $j$, using $\sum_j\|c_j\|_2\le\sqrt{mn}\|c\|_2$. For replacement the result is at most
$$
 \frac{s_a}{n}\sqrt{\frac{nA'}{d\binom{n-1}m}}
 \ \lesssim_m\ K_a\frac{\sqrt{nA}}d .
$$
This proves the radius bound after averaging. For discovery, conditional on $s$ omit a most frequent symbol $b$ in the determinant. By [the cycle identity](onset.tex) this changes the value only by the known sign restoring orientation. Expanding in the outcome column bounds each entry in that representation by $mP(E_{ab}\mid s)\lesssim_m K_a A/d$ on active histograms with $s_a\ge2$. Use $\|c\|_1\le2$.

For estimation choose any omitted symbol $b$. With $F$ ordered uniformly at random, parity $\sigma$, prefix $h$ and terminal item $j$, put
$$
 V_{ab}=m\sigma\epsilon_h\mathbf1_{E_{ab}}Y_j.
$$
Given $F$ this has mean equal to the signed determinant with the $b$ column omitted and the outcome restricted to label $a$. To check the sign, reorder the remaining indicator columns into the prefix order and append $b$ as the missing symbol. The product of permutation signs is exactly $\epsilon_h$. The $p!$ prefix orders cancel the factor $m/m!$. Thus every $b$ estimates the same objective against cycles. Its second moment is at most $m^2 P_{ab}$ for each $F$.

For each component take a minimizing $b$ and omit the whole component if its radius is no larger than its displayed statistical term. Optimize the sum of the retained estimates. Up to a factor depending only on $m$, the sum of the omitted radii and the uniform errors on retained terms bounds regret. Independent uniform sets give the replacement bound by average absolute error and the matched discovery bound by maximum absolute error. Bernstein adds $O_m(d\log d/N)$ for each retained discovery term. This is absorbed since $D_a\lesssim_m P_a$ and retaining a term ensures $NP_a\gtrsim_m d\log d$. To see the radius comparison, on $A>0$ the conditional probability of $E_{ab}$ equals
$$
 \frac{A}{md}\frac{s_a-\mathbf1\{a\ne b\}}{s_b}
 \ \ge\ \frac{A}{md}\frac{n-m}{n}K_a .
$$
Also $A\ge n-m+1$ when positive, so $R_a\lesssim_m D_a$.

For free discovery use the signed-set lift and the same half-Tsallis analysis as in [learning.tex](learning.tex). For the retained choices $(a,b_a)$ use the loss
$$
 \sum_{a\ \mathrm{retained}}\mathbf1_{E_{a b_a}}
       (1-e\sigma\epsilon_h Y_j)/2 .
$$
The events are disjoint. The mean is a constant minus the retained objective divided by $4m$, and the conditional second moment for every signed set is at most $q=\sum_{a\ \mathrm{retained}}P_{a b_a}$. The manuscript's stability term therefore has expectation at most $\eta^2 q\sqrt{2d}$. Step size $1/\sqrt{Nq}$ gives $O_m(\sqrt{dq/N})$, bounded by the sum of the component costs. Return the zero decision for an empty retained set.

### Upper bounds without knowing the law

All sample splits below use constant fractions depending only on $m$. Bounded small $N$ can use the zero decision by the radius comparisons above.

For a singleton $\mathcal A=\{a\}$ estimate $P_{ab}$ on a pilot of independent uniform lists. Choose the smallest empirical frequency over $b$, then train on fresh people with that omission. The selected probability has expectation $O_m(P_a+1/N)$. Indeed, for a candidate with true probability $u>4P_a$, selection requires its empirical frequency to fall below $u/2$ or the true minimizer's frequency to reach $u/2$. Binomial concentration bounds the sum of these probabilities by $2\exp(-c_m Nu)$. Summing $u$ times this bound over the fixed number of candidates proves the estimate. Taking square roots by Jensen's inequality and using the unconditional radius bound on every output gives the stated rates. In the Bernstein case use the radius bound alone if $NP_a\le d\log d$, in the others if $NP_a\le d$. A pilot and training both consisting of uniform lists can be committed before any data arrive.

Free discovery can choose a step size for an unknown event probability $q$ using an independent uniform pilot of size $t\asymp_m N$. For $Z\sim\mathrm{Bin}(t,q)$ set $\widehat q=(1+Z)/(1+t)$. The two terms in the risk bound are proportional to $\sqrt{d/N}$ times $\sqrt{\widehat q}$ and $q/\sqrt{\widehat q}$. The expected first factor is at most $\sqrt{q+1/t}$. The other has expectation at most $\sqrt q$ by Cauchy and $\mathbb E[1/(1+Z)]=[1-(1-q)^{t+1}]/[(t+1)q]$ for $q>0$. The empty candidate is the zero decision.

For all labels allowed, train candidates for every choice of omitting a label component or using one of its $m$ estimators, at most $(m+1)^m$ candidates. At least one candidate has the known-law guarantee, since each retained nonempty set in free discovery satisfies $Nq\gtrsim_m d$ when $q>0$. Use fresh validation data to select among the feasible decisions. Put
$$
 V_*=m\sigma\epsilon_h\mathbf1\{\text{all }m\text{ reports distinct}\}Y_j .
$$
This is the sum of $V_{aa}$ over labels. It has second moment $O_m(P_{\Delta})$ on every set. Under uniform validation use $d c_F V_*$, whose second moment is $O_m(P_{\Delta})$ for replacement and $O_m(dP_{\Delta})$ for discovery. Under free discovery, for each candidate sample signed sets from its feasible lift and score $2eV_*$, giving second moment $O_m(P_{\Delta})$. These scores are unbiased. The expected maximum validation error over the bounded number of candidates costs at most $O_m(\sqrt{P_{\Delta}/N})$ for replacement and free discovery and $O_m(\sqrt{dP_{\Delta}/N})$ otherwise.

If $NP_{\Delta}\le d$, the radius of any feasible decision suffices, since $P_a\le P_{\Delta}$. Otherwise some $a$ satisfies $\mathbb E[AK_a]\ge \mathbb E A/m$, so $P_a\gtrsim_m P_{\Delta}$, $D_a\ge P_{\Delta}$ and $R_a\gtrsim_m\sqrt{n/d}\,P_{\Delta}$ by $A\le(n/m)^m$. Its term in the risk absorbs the respective validation cost. All collections under a matching or precommitment restriction may use independent uniform lists throughout.

### Lower bounds at one fixed law

Choose one allowed terminal label $a$. A lower bound on the largest component suffices since $m$ is fixed. Take $p$ disjoint groups of $\ell=\lfloor n/(4p)\rfloor$ pairs of items, followed by $b_*=\lfloor n/4\rfloor$ terminal pairs and any leftovers. Index the two members of a pair by $\xi=\pm1$. Write $H$ for a tuple of one pair from each probe group, $j$ for a terminal pair and $M=b_*\ell^p\asymp_m d$. For a report $x$ let $u(x)$ be the row of indicators of labels $1,\ldots,p$. Define
$$
 U_H=\det[ u(X_{k,H_k,+})-u(X_{k,H_k,-})]_{k=1}^p .
$$
The rows form a reduced incidence matrix on the labels. The determinant is zero unless the edges form a spanning tree, when it is $\pm1$. A cycle gives a row dependence, and repeatedly expanding at a nonroot leaf proves the tree case. In a fixed report table there are at most $A/\max_a s_a\le m A/n$ nonzero $U_H$. Root each such tree at a most frequent label. Each nonroot label specifies its child-end item on the unique edge to its parent. These $p$ items identify all selected pairs, and there are at most $\prod_{c\ne\mathrm{root}}s_c$ choices. When a label is absent all determinants vanish.

Condition on the unordered pair of reports in every probe pair, and on all reports outside those pairs. Denote this information by $\mathcal M$. Within-pair orientations are independent fair signs under this conditioning. Add independent dummy signs at ties. Then $U_H$ equals a known coefficient in $\{0,\pm1\}$ times the product of the selected signs. This statement holds for every exchangeable mixture since the entire histogram is fixed by $\mathcal M$.

For replacement take independent hidden population signs $\theta_{jH}$. For each $j,\mathcal M$ use a function $f_j$ of the orientation signs with $|f_j|\le1/4$, odd in each entire group, satisfying
$$
 \mathbb E[f_j\mid\mathcal M,\text{ selected orientation signs for }H]
       = t(s)\theta_{jH} U_H,\qquad
 t(s)=\tau\sqrt{n/A}\quad(A>0),
$$
and $t=0$ for $A=0$. This exists for every sufficiently small $\tau\le c_m$. Indeed the moment vector has norm at most $\sqrt m\tau$. The bounded-function lemma in [learning.tex](learning.tex) applies separately at each $\mathcal M$. Its proof by separation gives an entire Euclidean ball of radius $3^{-p/2}/4$, including vectors with zeros and varying magnitudes. Projecting to the part odd in each group gives the displayed conditional means. This is the only place this construction uses multiple Khintchine. [Núñez-Alarcón and Serrano-Rodríguez, Theorems 3.1 and 3.4](https://arxiv.org/pdf/1704.01029#page=10)

For discovery choose just one target $(j,H)$, put $f_j=\tau U_H$, and all other functions zero. This gives the same conditional formula with $t(s)=\tau$ on active histograms and a single nonzero sign $+1$. A distinct tuple misses at least one independent orientation sign.

Set outcomes to zero off label $a$. On that label use independent fair coins conditional on the table of reports and latent signs, except at a terminal pair $(j,\xi_B)$ where the coin mean is $1/2+\xi_B f_j$. The zero-bias reference has zero mean determinant since its joint rows are exchangeable. No signal enters a terminal measurement unless the final item is a paired terminal, with the other probes hitting one pair in each group. If a group was missed, flipping all its orientations preserves the observed reports and negates the bias. On a path with one probe from each group, sort the probes in group order, write $x$ for their reports and $\xi_k$ for their orientations. Marginalizing the conditional formula first over any unobserved orientation signs and then over $\mathcal M$ reduces the problem to averaging $U_H$ over the unobserved mates.

Given $s$, the selected reports and the terminal label $a$, the mates form an ordered sample without replacement from the remaining multiset. Terms in the expanded determinant with at least two mate rows have zero expectation by a swap of those rows. Thus the result is unchanged if every mate row is replaced by the mean remaining row. Repeated selected labels give zero. For distinct selected labels missing $b$, the result is
$$
 \mathbb E[U_H\mid s,x,X_{\rm last}=a]
 =\left(\prod_k\xi_k\right)\epsilon_x
       \frac{s_b-\mathbf1\{a=b\}}{n-m}.
$$
Indeed subtracting the same mean row from each selected row leaves the signed barycentric coordinate of that mean on the missing label. Equivalently average the determinant with the same one label subtracted in every row. Only the missing label can contribute.

The key counting identity, valid also on inactive histograms, is
$$
 P(E_{ab}\mid s)\frac{s_b-\mathbf1\{a=b\}}{n-m}
       =\frac{A K_a}{md}.
$$
It follows by counting $p!$ prefix orders and the remaining copies of $a$. Each such order has the same probability. Consequently for any supported informative path missing $b$ and ending on label $a$, the bias equals
$$
 \xi_B\theta_{jH}\left(\prod_k\xi_k\right)\epsilon_x
       \frac{L}{P_{ab}},\qquad
 L=\frac{\mathbb E[t(s)A K_a]}{md}
 =\begin{cases}
 \tau R_a/m&\text{replacement},\\
 \tau D_a/m&\text{discovery}.
 \end{cases}
$$
In discovery set $\theta$ to zero away from the target. Conditioning on an adaptive path adds no restrictions on the unobserved mates. For fixed learner randomness and earlier data it just fixes the queried reports. If $P_a=0$, both radii are zero and no lower bound is needed.

In the raw determinant defining $w$, only one item per group and one paired terminal can have a signal. Its outcome minor requires the prefix to omit $0$, so multiplying by the minor and averaging cancels $P_{a0}$ and squares $\epsilon_x$. The resulting entry is $L\theta_{jH}\xi_B\prod_k\xi_k$. Each block has $2^m$ such entries, and the signed pattern on each is a cycle because of opposite orientations in every slot. Different blocks have disjoint supports. For replacement their simultaneous box optimum has value $2^m ML/d\asymp_m L$. The single-block discovery optimum is $2L$ by placing the full $\ell_1$ budget there.

For replacement, even under adaptive collection, the next report has the same law as the next draw without replacement from the unknown multiset given previous reports. In particular the probability of each event $E_{ab}$ is $P_{ab}$ before any restrictions on which identities were hit. By the Bernoulli divergence bound the full information is at most
$$
 C N L^2\sum_b P_{ab}^{-1}\le C_m N L^2/P_a .
$$
Rounding the signed average of $d c_F$ on each block as in [learning.tex](learning.tex) costs at least $2^m L/d$ for each wrongly inferred sign. Summing posterior Pinsker bounds as there gives a constant fraction of errors for $L$ a sufficiently small multiple of $R_a\wedge\sqrt{dP_a/N}$. This choice is available by tuning $\tau$.

For discovery index the alternatives by the $M$ disjoint blocks. A list of blocks receiving at least one unit of absolute mass has size at most two. Missing the target costs at least $L$. Under the reference, each realized query list can hit at most one target. Summing the reverse divergences over targets thus costs at most $C_m N L^2/P_a$. Pinsker after averaging gives the unrestricted lower bound at $L\asymp_m D_a\wedge\sqrt{dP_a/N}$ with a small constant. For precommitted designs the forward divergences obey the same sum bound because the report and identity path law is common for each fixed design. For matched designs each informative ordered list has probability at most $2/(n)_m$ on each fixed table, conditional on preceding people. This uses the randomized policy before conditioning on its private tape. Only $2^m p!$ ordered lists can hit a given block, so its forward divergence is at most $C_m N L^2/(dP_a)$. In both cases the list entropy inequality in [learning.tex](learning.tex) gives the lower bound with $\log d$.

Finally take constant $\tau$ and compare all the chosen functions to their simultaneous negatives. For any subset of fewer than $m$ items containing a paired terminal, some probe group is entirely missing. Flipping all its orientations preserves the selected reports and changes every terminal bias to its negative, including joint laws of multiple selected outcomes. A subset with no paired terminal sees the same law trivially. Equality of all such marginals implies equality for adaptive paths too. The objectives are opposite, so their average regret for a common decision is the oracle value. This proves the shallow row and the matching lower bounds on the oracle scales.

### Why the radius can be hidden even under exchangeability

For $n=mu$, $u\ge2$, let $s=(n-m+1,1,\ldots,1)$. On the histogram simplex consider nodes $u\gamma$ for nonnegative integer $m$-vectors $\gamma$ summing to $m$. For real inputs use the falling-factorial definition of the binomial polynomial. The polynomials
$$
 B_\gamma(z)=\prod_a\binom{z_a/u}{\gamma_a}
$$
are one at their own node and zero at every other. Their number equals the dimension of polynomials of degree at most $m$ on the simplex, so they interpolate that space. In the signed measure
$$
 \delta_s-\sum_\gamma B_\gamma(s)\delta_{u\gamma}
$$
all moments through degree $m$ vanish. The total variation is bounded by a constant depending only on $m$, since $s_a/u\in[0,m]$. Normalize its positive and negative parts by their equal masses and draw reports uniformly given each histogram. The two exchangeable laws have identical $m$-report marginals, since probabilities of ordered words are falling-factorial polynomials divided by $(n)_m$. Hence $\lambda$ agrees exactly.

Only the balanced grid node has positive $A$. Its coefficient in the interpolant is $A(s)/u^m$. The ratio of $\mathbb E\sqrt A$ on the positive and negative sides is therefore
$$
 \sqrt{u^m/A(s)}\asymp_m n^{(m-1)/2}.
$$
This is maximal in order for equal $\mathbb E A>0$, since $n-m+1\le A\le(n/m)^m$ when active. Symmetrizing the two laws over label names gives the same separation in every $R_a$ while all $D_a$ agree. Without symmetrizing, an allowed singleton label of $s$ has both radii zero in the first world and positive in the second. A common fair gated outcome law also makes the training transcripts identical. These are statements about the **maximum over possible conditional outcome laws**. The value of any fixed deployed decision for an actual joint law is identified at depth $m$ by the estimators above.

## Part III. How much spectral information can be hidden?

### Exact worst-case depth for every catalog size

For arbitrary report laws and $n\ge m$, the smallest depth identifying $\lambda$ from all coordinate marginals is
$$
 t=\min(n,2p).
$$
Sufficiency follows entrywise from $G$. Choose $m$-sets $F,G'$ with union of size $t$ and at least two common elements $i,j$, allowing equality of the sets. Choose initial labels making each set contain all symbols, with $i$ labeled $0$ and $j$ labeled $1$. Give each element except $i$ alternate label $0$, and give $i$ alternate label $1$. On the union let $H$ be the product of the indicator of the initial label minus that of the alternate label at each item. Under independent uniform reports every proper marginal integrates $H$ to zero. The density $1+\varepsilon H$, $0<\varepsilon<1$, therefore preserves all marginals of depth below $t$ and has full support.

Orient both sets to give $h_F=h_{G'}=1$ initially, with $h=\partial_m^\top\psi$. Among assignments with $H\ne0$, the two determinants are simultaneously nonzero only initially or after swapping the labels of $i,j$. Both products are then positive and $\mathbb E_0[H h_F h_{G'}]=2m^{-t}$ under the independent law. For distinct sets the analogous diagonal terms vanish by a missing item. For equal sets the diagonal itself increases. Thus the cycle $v=\partial_m(e_F+e_{G'})$ with these orientations has strictly increased Rayleigh quotient from $\alpha$. The smaller marginals still give identical adaptive transcripts if outcomes are all zero. For $m\ge3$ and $n\ge m+1$, depth $m$ suffices to identify the objective while leaving $\lambda$ undetermined.

### A sharp continuum under limited independence

Require the reports on **every** $k$ distinct items to be independent uniform, $1\le k\le2p$, and write $r=\lfloor k/2\rfloor$. This constraint describes exactly the report laws indistinguishable from independent uniform reports by depth-$k$ queries, with no claim of exchangeability beyond those observations. One may additionally require $\lambda\le\alpha R$ for $1\le R\le n^p$. Take $R=n^p$ to drop that additional restriction.

**Claim.** For fixed $m$ and all sufficiently large $n$ the largest possible $\lambda$ is of order $R\wedge n^{p-r}$. Under all three training rules the replacement risk is of order
$$
 n^{-r/2}\wedge\sqrt{nR/d}\wedge(n/N)^{1/4}\wedge\sqrt{d/N}.
$$
The first two terms alone give the maximum attainable replacement gain and the shallow-depth risk. The discovery rates in [learning.tex](learning.tex) are unchanged, since their lower bounds use independent uniform reports. All lower bounds allow disclosure of the common report law in each family and binary outcomes supported on label $1$.

At $k=m$ the report-only paths of the actual training protocol are identical to independent uniform ones. Even so, for $m\ge3$ the largest possible replacement scale without the additional spectral restriction is greater by a factor of order $n^{(p-\lfloor m/2\rfloor)/2}$ than for the independent law itself. This compares classes of report laws. The same observed joint reports **and measured outcomes** on every $m$-set would determine the same objective.

**Upper bound.** In $\langle v,\psi\rangle$ split each increasing $p$-tuple after its first $p-r$ items $I$, and expand its determinant along those rows. There are $O_m(n^{p-r})$ choices of $I$ and column subset. Their factors are bounded by a constant depending only on $m$. Apply Cauchy over these choices before taking expectations. For a fixed choice the remaining sum is over $r$-sets $J$ of coefficients $\pm v_{I\cup J}$ times centered $r$-row minors. Cross products for different $J$ have mean zero by a missing centered row and $2r$-wise independence. For $r=0$ there is only the empty minor. Each $v$ coordinate is counted at most $\binom pr$ times. Hence $\|G\|_{\rm op}\lesssim_m n^{p-r}$. The earlier spectral and learning bounds give all upper claims.

**A sign array with controllable multiplicities.** Use the probe and terminal pairs of Part II. Let $q$ be the first power of two at least $n$. Assign a distinct $x_i\in\mathbb F_q$ to each probe item. Start with the binary column
$$
 u_i=(1,x_i,x_i^3,\ldots,x_i^{2r-1}),
$$
expanding each field entry in a fixed binary basis and retaining only the initial bit for $r=0$. A uniform binary vector of the same length takes $Q_0=2q^r$ possible values. This is the classical binary BCH construction of limited independence. [Alon, Babai and Itai, Proposition 6.5](https://web.math.princeton.edu/~nalon/PDFS/Publications2/A%20fast%20and%20simple%20randomized%20parallel%20algorithm%20for%20the%20maximal%20independent%20set%20problem.pdf#page=12)

No nonempty sum of at most $2r+1$ distinct columns is zero. An odd sum has first bit one. A vanishing even sum would give vanishing field power sums of all odd degrees through $2r-1$, and by repeated squaring all positive degrees through $2r$. The zeroth sum vanishes too. For $l\le2r$ selected points this contradicts invertibility of the Vandermonde matrix in degrees $0,\ldots,l-1$. In particular sums of $r$-sets are injective.

For each of the last $p-r$ probe groups $g$, partition its $2\ell$ items into $w_g$ nearly equal buckets, where $w_g\le2\ell$ is a power of two. Append a separate block of $\log_2 w_g$ bits encoding its bucket to columns in that group and zeros to other columns. Continue to write $u_i$ for the extended columns. With $s$ uniform over $Q=Q_0\prod_g w_g$ binary seeds define $Z_i(s)=(-1)^{u_i\cdot s}$. The signs are $k$-wise independent and fair. The available $Q$ cover $[n^r,n^p]$ up to factors depending only on $m$, by changing the total number of appended bits one at a time.

For an ordered choice $I$ of one item from each group, put $\chi_I=\prod_{i\in I} Z_i$. Any given character occurs at most
$$
 B\lesssim_m n^p/Q
$$
times. Its appended bits fix the buckets in the last $p-r$ groups. There are at most $\prod_g\lceil 2\ell/w_g\rceil$ ways to choose those items. The remaining $r$ items are then determined by injectivity. For any fixed subset of the groups the same bound holds by filling the other slots with fixed items.

**The joint law.** Draw a fresh seed $s$ and independent fair signs $T_g$ for the $p$ probe groups. Conditional on these variables draw reports independently. At probe item $i$ in group $g$ with orientation $\xi_i$, use the categorical probabilities
$$
 \frac{\mathbf1}{m}+\beta\xi_i T_g Z_i(s)(e_g-e_0),\qquad \beta=1/(2m).
$$
All other items use independent uniform reports. The $k$-wise uniformity follows even conditional on $T$. Draw independent population signs $\theta_{js}$ once for the $b_*Q$ terminal-pair and seed indices. Use independent fair coins on label $1$, zero otherwise, except that a paired terminal with label $1$ uses success probability
$$
 1/2+\delta\xi_B\theta_{js}\prod_g T_g,\qquad 0<\delta\le1/4 .
$$
These are full-support laws on admissible binary tables. The one-item laws are identical. The report distribution is independent of the unknown signs.

For this report law $\|G\|_{\rm op}\lesssim_m n^p/Q$. Here are details since $k$-wise uniformity alone would only give the earlier, weaker bound. Split the centered indicator row into its conditional mean and a bounded independent centered residual given $s,T$. The mean is $\beta\xi_i T_g Z_i e_g$ on a probe and zero elsewhere. Expand $\langle v,\psi\rangle$ by the set $J$ of residual items. Different residual sets are orthogonal conditionally by a missing mean-zero residual. At fixed $J$ all deterministic rows must have distinct groups by collinearity. Fix their group subset and expand along those columns. The residual determinant is common up to sign and uniformly bounded. The other factor is a sum of characters over choices $I$ from that group subset, with coefficients of magnitude at most $|v_{I\cup J}|$. Cauchy over the bounded number of group subsets allows the residual factors to be bounded pointwise before integrating over the seed. Character orthogonality and the multiplicity bound then give at most $C_m B\sum_I v_{I\cup J}^2$. Summing over $J$ counts a coordinate at most $2^p$ times, proving the claim.

**What the oracle earns.** The reference has zero determinant. Any signal must include a paired terminal and one probe from each group by averaging over the missing $T_g$. On precisely these sets, in group order,
$$
 w_F=\frac{\beta^p\delta}{m}\xi_B\left(\prod_{i\in I}\xi_i\right)
                \frac1Q\sum_s\theta_{js}\chi_I(s).
$$
Only the perturbed term in every probe row survives the product of group signs. For a tuple $H$ of probe pairs define $A_H(s)$ as the average of $\chi_I(s)$ over its $2^p$ member choices. By character orthogonality, $\mathbb E_s A_H^2\ge2^{-p}$, including any coincidences. Within each block $(j,H)$ use $d c_F=\xi_B\prod_i\xi_i$ times the sign of $\sum_s\theta_{js}A_H(s)$, and zero elsewhere. This is a cycle. The expected absolute value of that sum is at least $c_m\sqrt Q$ by the ordinary sign Khintchine inequality, or the second and fourth moment argument in [learning.tex](learning.tex). As the blocks cover a constant fraction of all sets, the expected oracle is at least $c_m\delta/\sqrt Q$. In particular the earlier spectral inequality forces $\lambda\gtrsim_m n^p/Q$ at fixed $\delta$.

**What can be learned.** Write $\mathcal D$ for the complete transcript including learner randomness and $\mathcal I=I(\theta;\mathcal D)$. Let $\mu_{js}=\mathbb E[\theta_{js}\mid\mathcal D]$. Independence and posterior Pinsker give $\sum_{j,s}\mathbb E\mu_{js}^2\le2\mathcal I$. For a learned decision set
$$
 t_{jI}=d\sum_{\xi_B=\pm1} c_F\xi_B\prod_{i\in I}\xi_i .
$$
Then $|t_{jI}|\le2$ and
$$
 \mathbb E_s\left(\sum_I t_{jI}\chi_I(s)\right)^2
       \le B\sum_I t_{jI}^2\lesssim_m n^{2p}/Q .
$$
Substitute the posterior means in the objective conditional on the data, use Cauchy in $s$ and then in $j,\mathcal D$. The expected learned value is at most
$$
 C_m\frac{\delta}{d}\frac{n^p}{\sqrt Q}\,b_*
       \sqrt{\frac{\mathcal I}{b_*Q}}
 \ \lesssim_m\ \frac{\delta}{\sqrt Q}\sqrt{\frac{\mathcal I}{b_*Q}}.
$$

For bit $i$ let $\theta^{(i)}$ flip just that bit and $P_\theta$ be the data law. Independence, conditioning on all other bits, and convexity of divergence in its second argument give
$$
 \mathcal I\le\sum_i I(\theta_i;\mathcal D\mid\theta_{-i})
 \le \tfrac12\mathbb E_\theta\sum_i
          \mathrm{KL}(P_\theta\Vert P_{\theta^{(i)}}).
$$
Under a fixed parameter and history, the path through the final report has a common law for all alternatives. For any fixed realized path the posterior probabilities $\pi_s$ of the current seed satisfy $\max_s\pi_s\le3^m/Q$. Indeed each of the $m$ conditional report probabilities lies between $1/(2m)$ and $3/(2m)$, and fixing the random tape and path adds no constraints beyond its reports. Only a bit for the selected terminal pair can change the observed coin mean, and bit $(j,s)$ changes it by at most $2\delta\pi_s$. All nondeterministic coin means lie in $[1/4,3/4]$. The sum of conditional divergences is thus at most $C\delta^2\sum_s\pi_s^2\le C_m\delta^2/Q$. The chain rule along the same reference path for each neighbor yields $\mathcal I\le C_m N\delta^2/Q$. This is where observing just one terminal outcome matters.

Take $\delta=c_m(1\wedge Q\sqrt{n/N})$ for a sufficiently small constant. The learned value is less than half the lower bound on the expected oracle. The resulting regret is at least a constant times
$$
 Q^{-1/2}\wedge\sqrt{nQ/N}.
$$
Choose $Q$ within constant factors of
$$
 Q_* =\max\{n^r,n^p/R,\min(n^p,\sqrt{N/n})\}.
$$
To enforce the spectral cap, round up from a sufficiently large fixed multiple of $Q_*$ so $C_m n^p/Q\le\alpha R$. If that exceeds the achievable range then $Q_*\asymp_m n^p$, and the independent uniform law in Part II gives the same order with $\lambda=\alpha$. Substitution yields the claimed rate. For the oracle and shallow lower bounds use $Q_*=\max(n^r,n^p/R)$ and constant $\delta$. Compare any parameter achieving at least the average oracle to its negative. On a subset of fewer than $m$ complete records with a paired terminal, a missing group sign can be reversed without changing the observed reports, masking the global parameter reversal even for multiple outcomes. This also proves the claimed maximum spectral order, including the independent fallback.

## Part IV. Small spectral caps and a directly observable discovery guarantee

The reviewed theorem takes $R\ge1$. For $0\le\Lambda\le\alpha$ and the class $\lambda\le\Lambda$, the replacement rate under all three rules is
$$
 \Lambda\wedge\sqrt{n\Lambda/d}\wedge\sqrt{d\Lambda/N}.
$$
Discovery costs $\Lambda\wedge\sqrt{d\Lambda/N}$ under free sampling and $\Lambda\wedge\sqrt{d\Lambda\log d/N}$ otherwise. Dropping the statistical terms gives both oracle and shallow rates. These claims allow the same two outcome conventions as Part II.

To see this, put
$$
 q_* = \max_F P(h_F^2=1) \le m\lambda .
$$
The inequality uses $h_F=\langle \partial_m e_F,\psi\rangle$. This maximum event probability is identified by the available $m$ reports, even when $\lambda$ is hidden. The statistic $V_*$ from Part II works without exchangeability and has second moment at most $m^2q_*$ on each set. Every feasible value is $O_m(q_*)$ by the $\ell_1$ bound. This gives the replacement assertion by the earlier spectral inequality and average error. It gives matched or precommitted discovery by Bernstein, absorbing its linear term by the absolute bound. Replacement can adapt to caps of all sizes. Use the earlier convex hull estimator when $N\le d^2/n$ and the entrywise $V_*$ estimator otherwise. In the former regime $\sqrt{d\Lambda/N}\ge\sqrt{n\Lambda/d}$, so any feasible output meets the small-cap target.

For the replacement lower bound take a uniform random permutation of a histogram $(n-pt,t,\ldots,t)$ with $1\le t\le\lfloor n/m\rfloor$. The products $(n-pt)t^p$ start at $n-m+1$ and increase in steps of ratio at most $2^p$ up to order $d$. For $md\Lambda\ge n-m+1$ choose the largest such product below or equal to $md\Lambda$. The product is comparable to $d\Lambda$. Use the dominant label as the allowed outcome label. Its $K_a$ is bounded below. Part II gives the claimed order. Below that threshold take $t=1$ and dilute with a monochromatic histogram to make $\mathbb E A=md\Lambda$. The dominant label still has $R_a\asymp_m D_a\asymp_m P_a\asymp_m\Lambda$. For discovery mix independent uniform reports with probability $\Lambda/\alpha$ and monochromatic reports otherwise. Part II gives the desired lower bounds, since the monochromatic component contributes no active histograms and the independent component has $D_a$ of constant order.

### Free discovery without a known probability bound

The following proves a stronger law-adaptive upper bound $O_m(q_*\wedge\sqrt{dq_*/N})$. Thus for the class $q_*\le q$, $0\le q\le1$, discovery has the same sharp orders with $q$ in place of $\Lambda$. For its lower bound use the same mixture with independent weight $\min(1,q/(m\alpha))$.

For unrestricted laws the probability of the all-distinct event may depend on $F$. Putting an event indicator in front of the usual positive loss would add a set-dependent offset. Instead use the signed loss $\ell=-e V_*/m$, with expectation under the lift equal to minus the objective divided by $2m$. Its second moment is at most $q_*$.

Suppose first we have a scale $z\ge d/N$ chosen on independent data. Take $\eta=c/\sqrt{Nz}$ for a small numerical $c$, and constrain all $2d$ lifted probabilities to be at least $4\eta^2$. The uniform distribution is feasible. Mixing a comparator with the uniform distribution at weight $8d\eta^2$ enforces the floor at cost $O_m(d\eta^2 q_*)$. For the half-Tsallis regularizer the single-coordinate divergence is $(\sqrt{x'}-\sqrt{x})^2/\sqrt{x}$. With $g_i=\ell/x$ on the sampled coordinate and $a=\eta g_i\sqrt{x}$, we have $|a|\le1/2$. Its stability contribution is bounded by
$$
 \sqrt x\sup_{u\ge0}\{a(1-u^2)-(u-1)^2\}
    = \sqrt x\, a^2/(1+a)\le 2\eta^2 g_i^2 x^{3/2}.
$$
Other coordinates only subtract divergences. The resulting risk on a constant fraction of the budget is bounded by a constant times
$$
 \sqrt{d/N}\left(\sqrt z+q_*/\sqrt z\right)
    + \frac{d}{N}\frac{q_*}{z}.
$$
The floor and scalar calculation apply to either sign. [Zimmert and Seldin, §3.2](https://proceedings.mlr.press/v89/zimmert19a/zimmert19a.pdf#page=3)

Here is a pilot requiring no prior bound. If $N<Cd$ use the zero decision, choosing $C$ a sufficiently large absolute constant. Otherwise run a knockout tournament among the $d$ sets, measuring only the all-distinct event. In round $r=0,1,\ldots$ pair the survivors arbitrarily with a bye if needed. Give each survivor $\lfloor c'(N/d)(3/2)^r\rfloor$ fresh people and advance the larger empirical frequency in each pair. The number of survivors before round $r$ is at most $2d/2^r$ while matches remain, so a small $c'$ keeps the pilot within one third of the budget. Conditional on all earlier rounds, the drop of the best surviving true mean is at most the sum of the two absolute estimation errors in the match containing a best survivor. Its expectation is $O(\sqrt{q_*d/N}(2/3)^{r/2})$. Sum this geometric series and estimate the winner's probability $\hat q$ with a fresh constant fraction of the budget. Then
$$
 \mathbb E|\hat q-q_*|\lesssim\sqrt{dq_*/N}.
$$
For $Nq_*\ge d$, setting $z=\max(\hat q,d/N)$ gives the same absolute error bound. Jensen gives $\mathbb E\sqrt z\lesssim\sqrt{q_*}$. Also $q_*/\sqrt z\le\sqrt z+|q_*-z|\sqrt{N/d}$, and $(d/N)q_*/z\le d/N+|q_*-z|$. These estimates prove the desired bound. When $Nq_*<d$ every output already suffices. The procedure does not branch on that unknown condition.

## Part V. How many reports identify the scale of a possible improvement?

This part concerns identifiability with exact marginal distributions, equivalent to unlimited people. Part VI gives a distinct finite-sample threshold. In the exchangeable class, $m$ reports and one terminal outcome suffice to learn a good replacement under Part II. Yet determining from reports alone how large a replacement *could* be over all outcome laws can require much deeper records.

Let $n>m$. Write $W(s)=1$ for unrestricted outcomes or $W(s)=s_a-1$ for a specified gate $a$. Up to known deterministic factors the Part II replacement radius equals $\mathbb E f(s)$ for $f=W\sqrt A$, taken as zero when $A=0$. Put $h=m$ and $m+1$ respectively. Among pairs of exchangeable report laws with identical $k$-report marginals define $C_k$ to be the least $C\ge1$ such that
$$
 \mathbb E_P f\le C\,\mathbb E_{P'} f
$$
for every such pair, or infinity when none exists. Then
$$
 C_k=\infty\quad(k<h),\qquad
 C_k\asymp_m 1\vee(\sqrt n/k)^{m-1}\quad(h\le k\le n).
$$
Thus $\Theta_m(\sqrt n)$ depth suffices and is necessary to know the scale up to fixed factors, in the worst case. This also applies to the supremum of oracle values up to Part II's constants. The exact depth statements below apply to the displayed analytic parameters themselves.

**Moment duality.** The probability of a fixed word with label multiplicities $v_i$ is the expectation of $\prod_i(s_i)_{v_i}/(n)_{\sum v_i}$, using falling factorials. These polynomials for $\sum v_i\le k$ span all polynomials of degree at most $k$ restricted to the histogram simplex. Thus equality of $k$-report marginals is equality of polynomial expectations through degree $k$. This is the without-replacement analogue of moment matching for mixtures of binomials. [Tian, Kong and Valiant, Proposition 1 and Appendix D](https://arxiv.org/pdf/1709.02707#page=13)

The number $C_k$ is exactly the least $C$ admitting a polynomial $L$ of degree at most $k$ with $f\le L\le Cf$ on all histograms. One direction follows by taking expectations. For the other, if the compact box $[f,Cf]$ misses the polynomial subspace, strict separation gives a signed vector annihilating the subspace and positive on the whole box. Its positive and negative parts have the same nonzero mass because constants belong to the subspace. Evaluating at the minimizing corner and normalizing these parts gives laws violating the proposed ratio. This is a multiplicative version of the classical moment matching and approximation duality. [Polyanskiy and Wu, Appendix proof using best polynomial approximation](https://arxiv.org/pdf/1902.05616#page=49)

**Lower bound.** Work in polynomial coordinates on $\sum s_i=n$. A polynomial of degree at most $n$ vanishing on every integer point of a face $s_i=0$ vanishes on that whole face. This follows from the binomial interpolation basis of Part II with simplex size and degree both $n$, and dimension reduced by one. Thus every sandwich polynomial is divisible by each $s_i$. In the gated case it vanishes on $s_a=1$ as well, so is divisible by $s_a-1$ for $k\le n-1$, applying interpolation at size $n-1$. These distinct linear factors are pairwise relatively prime. This proves the infinity assertion.

For the quantitative lower bound, $k=n$ is trivial. Restrict $L/(AW)$ to the line $(z,\ldots,z,n-pz)$ with the gated coordinate last, and multiply by $\sqrt n$. The resulting polynomial $Q$ has degree at most $k$ and at integers $1\le z\le M=\lfloor n/(2p)\rfloor$ satisfies
$$
 z^{-p/2}\le Q(z)\le\sqrt2 C z^{-p/2}.
$$
Let $B\ge1$ be its largest absolute grid value. By Markov's inequality on $[1,M]$, $\|Q'\|_\infty\le2k^2\|Q\|_\infty/(M-1)$. For $k^2\le (M-1)/2$, taking the closest integer to a maximizer yields $\|Q\|_\infty\le2B$. Hence some integer $z\gtrsim M/k^2$ has $Q(z)\ge B/2$. Indeed take a grid maximizer if far enough right, otherwise move to $\lceil(M-1)/(8k^2)\rceil$. The grid bounds give $C\gtrsim_m (\sqrt n/k)^p$. Outside this range $C\ge1$ suffices. The derivative method for grid-bounded polynomials is classical. [Nayak and Wu, proof of Theorem 1.1 and Fact A.5](https://www.math.uwaterloo.ca/~anayak/papers/NayakW99.pdf#page=4)

**Upper bound.** Set $l=1+\lfloor(k-h)/m\rfloor$ and $v=n/l^2$. A degree-$l-1$ polynomial comparable to $1/\sqrt{x+v}$ on $[0,n]$ is
$$
 \Pi_l(x)=\frac2\pi\int_0^\infty
 \frac{1-T_l(1-2x/n)/T_l(1+2(v+t^2)/n)}{x+v+t^2}\,dt ,
$$
where $T_l$ is the Chebyshev polynomial of the first kind. The numerator vanishes at $x=-v-t^2$. Thus each integrand is polynomial, and integrating preserves the degree by interpolation at $l$ points. The denominator Chebyshev value is at least $1+2l^2v/n=3$, using $\cosh(lu)-1\ge l^2(\cosh u-1)$. The numerator lies in $[2/3,4/3]$ on $[0,n]$ and the remaining integral with numerator one is $1/\sqrt{x+v}$.

Use $AW\prod_i \Pi_l(s_i)$, of degree at most $k$. It vanishes when $f$ does. Else its ratio to $f$ is comparable to $\prod_i\sqrt{s_i/(s_i+v)}$. At least one $s_i\ge n/m$, which makes that factor bounded below by a positive constant depending only on $m$. Every other factor is at least $(1+v)^{-1/2}$. Rescaling proves the upper bound. For $k/\sqrt n\to\infty$ one can instead approximate on $[1,n]$ by replacing $x,n,v$ in $\Pi_l$ by $x-1,n-1,1$. The Chebyshev denominator grows at least as $\cosh(c l/\sqrt n)$, so $C_k\le1+O_m(\exp(-c_m k/\sqrt n))$ in that regime.

**Implication for the fixed-budget minimax risk.** Keep the learning protocol at $m$ probes with one outcome, and vary the depth $k$ of *report-only information about the population*. For every fixed budget $N$, the worst multiplicative ambiguity of the fixed-law replacement risk in Part II has the same orders, including the infinite cases. For $k\ge m+1$ the $P_{ab}$ agree across observationally equivalent laws and each $R_a$ is controlled by the gated version of $C_k$. This bounds the ratio of the sums of minima. With all labels and $k=m$, both laws share $P_\Delta$. Every risk is at most a constant times $P_\Delta\wedge\sqrt{dP_\Delta/N}$, and at least a constant times $(\sqrt{n/d}\,P_\Delta)\wedge\sqrt{dP_\Delta/N}$ by the large component in the validation argument. This costs at most a factor of order $\sqrt{d/n}$. If $P_\Delta=0$ both risks vanish.

Conversely take any pair witnessing the radius ambiguity and dilute both with the same monochromatic report distribution. A common surviving fraction $\rho>0$ multiplies all radii by $\rho$ and leaves every $P_a$ at least $\rho$ times its old value. For sufficiently small $\rho$ every nonzero component is then on its radius plateau for that $N$. This preserves the radius ratio. The argument allows very small absolute risks. It compares two problems' minimax scales given exact report marginals, and supplies no estimator of the population parameters from $N$ people.

### Exact depth of the analytic parameters

For every $n>m$, $\lambda$ on exchangeable laws requires depth $m$, and $D_a$ requires $m+1$. Their polynomial degrees give sufficiency. To see necessity, use simple differences in $m-2$ coordinates starting at zero, leaving a variable coordinate $z$ and a residual one, and put $d_0=n-m+2$. Only the corner with those $m-2$ counts equal to one contributes. The remaining functions are proportional to $z(d_0-z)$ and $z(z-1)(d_0-z)$ with $z=s_a$. Their second and third differences respectively are nonzero. Such mixed differences annihilate all lower-degree polynomials. Their positive and negative parts after normalization are observationally identical at smaller depths.

The single-gate $R_a$ needs depth $n$. For the total $\sum_a R_a$ the exact depth is $n$ except when $m=2$ and $n$ is odd, or when $n=m+1$. In those cases it is $n-1$.

Here are the details. Define
$$
 B_j(c)=\sum_{z=0}^j(-1)^z\binom jz\sqrt{z(j+c-z)} .
$$
For even $j\ge2$ and $c\ge0$ this is strictly negative. Indeed for $0\le z\le b$,
$$
 \sqrt{z(b-z)}=\frac1\pi\int_0^\infty \sqrt{x(b+x)}
 \left(\frac1x+\frac1{x+b}-\frac1{x+z}-\frac1{x+b-z}\right)dx .
$$
Combine fractions and substitute $y=\sqrt{x(b+x)}$ to verify this identity. Put $b=j+c$ and $H_j(x)=\prod_{i=0}^j(x+i)$. Partial fractions give
$$
 B_j(c)=-\frac{j!}\pi\int_0^\infty\sqrt{x(j+c+x)}
       \left(\frac1{H_j(x)}+\frac{(-1)^j}{H_j(x+c)}\right)dx .
$$

In the preceding $m-2$-coordinate differences, the remaining total-radius function is proportional to $\sqrt{z(d_0-z)}$. If $d_0$ is even, its alternating sum of order $d_0$ is $B_{d_0}(0)\ne0$. For a gate at $z$ the extra factor $z-1$ multiplies this sum by $d_0/2-1$ by reflection. If $d_0$ is odd, the unweighted sum vanishes and the gated sum is $-d_0 B_{d_0-1}(1)\ne0$ by the binomial identity for $z\binom{d_0}z$. This proves the gate assertion. For odd $d_0$ the total function still has nonzero sum at order $d_0-1$, giving the lower bound $n-1$. At $m=2$ the vanishing top difference suffices for degree $n-1$ by univariate interpolation. At $n=m+1$ the only active histograms have $A=2$, so $\sqrt A=A/\sqrt2$ everywhere.

Finally suppose $m\ge3$ and $d_0$ odd, $d_0\ge5$. Take simple differences on $m-3$ coordinates, and orders $j=d_0-1$ and $2$ on two others. The order-$n$ sum becomes $\sqrt2 B_j(0)-2 B_j(1)$. For even $j\ge4$ it is nonzero. Indeed $B_j(1)/B_j(0)$ is half the expectation of
$$
 g_j(x)=\frac{j+2x+1}{\sqrt{(j+x)(j+x+1)}}
$$
under density proportional to $\sqrt{x(j+x)}/H_j(x)$. The function strictly increases in $x$ and strictly decreases in $j$ by differentiation. The ratio of the densities for $j+2$ and $j$ is proportional to $1/[(x+j+1)\sqrt{(x+j)(x+j+2)}]$, strictly decreasing in $x$. Its covariance with $g_j$ is nonpositive by taking two independent copies. Hence the ratio of the $B$ values decreases strictly with even $j$. At $j=2$ it is $1/\sqrt2$, proving the required strict inequality.

## Part VI. The finite-sample price of estimating the radius

The $\sqrt n$ threshold in Part V assumes exact marginals. With only polynomially many people, the depth threshold for estimating the same scale increases to order $n/\log n$. This is a different experiment from learning the policy. Here each person supplies up to $k$ reports, and the target is the maximum *potential* improvement over outcome laws, expressed through the radius parameter $\mathbb E f$ in Part V.

For relative guarantees impose $f(s)>0$ almost surely. Equivalently all report labels occur, and a designated gate, if present, has at least two copies. This assumption ensures the difficulty below persists even in the absence of inactive tables. Without any lower bound on the mean, mixing an arbitrarily rare active histogram into an inactive population precludes a uniform finite-sample relative guarantee, even with complete tables.

For fixed $L>1$, let $N_*(n,k)$ be the least number of people needed to estimate $\mathbb E f$ within a factor $L$ in both directions with probability at least $2/3$, uniformly over those active exchangeable laws. The following hold for large $n$, with constants depending only on $m,L$.

- For $k\le c\sqrt n$ the task is impossible for any number of people.
- For $C\sqrt n\le k\le n$,
$$
 \log N_*(n,k)\asymp_{m,L} \log n + n/k.
$$

The constants on the two depth cutoffs need not coincide. This determines the order of the logarithm of sample size. In particular $k$ of order $n/\log n$ permits some polynomial sample size, and $k=o(n/\log n)$ rules out every polynomial sample size. The polynomial exponent is not claimed optimal. The same depth distinction holds for estimating the supremal replacement gain to sufficiently large constant factors by Part II and by choosing arbitrarily large fixed separations in the lower bound below.

**A comparison on the same population class.** Allow all outcome labels and require $A>0$ almost surely. Uniformly over these exchangeable laws, the number of people needed at depth $m$ to achieve expected replacement regret below a sufficiently small fixed fraction of each law's own radius is of order
$$
 \frac{d^2}{n}\sqrt{\frac dn}.
$$
For the upper bound Part II gives regret at most $C_m\sqrt{\mathbb E A/N}$, and the radius is $\sqrt n\,\mathbb E\sqrt A/d$. Use $\mathbb E A\le\sqrt d\,\mathbb E\sqrt A$ and $\mathbb E\sqrt A\gtrsim_m\sqrt n$. For the lower bound mix a histogram $(n-m+1,1,\ldots,1)$ with a nearly balanced one of mass $\sqrt{n/d}$, uniformly permuting both labels and items. Every $R_a$ is of order $n/d$ and every $P_a$ of order $\sqrt{n/d}$ by the Part II counts. The componentwise lower bound gives the stated sample size. Thus even at a polynomial budget sufficient for *learning relative to the radius* at depth $m$, one cannot uniformly infer that radius from depth-$m$ reports. Supplying extra measurements of outcomes drawn from a common fair reference would leave the report-law lower bound unchanged.

### The sampling operator

Given the full histogram $s$, the histogram $t$ of $k$ reads has the multivariate hypergeometric distribution. Extra ordering and adaptive identity choices supply no additional information about $s$. By exchangeability a path can be simulated by reading a random permutation of the sampled reports and applying the policy to generate identities. This remains true across independently sampled people.

Let $Tg(s)=\mathbb E[g(t)\mid s]$. Equip both histogram spaces with their uniform probability measures, used only as reference measures for norms. These are consistent marginals of the Pólya urn starting with one ball of each color and sampling with reinforcement. Every word with histogram $s$ has probability $\prod_a s_a!/[m(m+1)\cdots(m+n-1)]$, so histogram probabilities are constant. Conditional on $t$, adding the remaining draws by reinforcement gives the adjoint $T^*$. Thus $TT^*$ is the classical Pólya down-up chain. Its degree-$j$ eigenvalue is
$$
 \beta_j=\prod_{i=0}^{j-1}
 \frac{(k-i)(n+m+i)}{(n-i)(k+m+i)},\qquad j\le k,
$$
and zero above $k$. [Khare and Zhou, Theorem 4.5(2) with $s=n-k$ and all initial counts one](https://arxiv.org/pdf/0906.4242#page=18)

A direct derivation suffices. Sampling down acts on the leading degree-$j$ homogeneous part by $(k)_j/(n)_j$ from factorial moments. A single reinforcement step from size $u$ acts on that part by $1+j/(u+m)$, since the leading first-difference term is $\sum_a t_a\partial_a g/(u+m)$, in coordinates omitting the last count. Iterating gives the second factor. Both maps preserve polynomial filtrations. Self-adjointness makes the orthogonal complement of lower degrees inside degree at most $j$ an eigenspace. Degrees through $k$ exhaust the smaller space by interpolation.

The eigenvalues decrease. A factor in the product is
$$
 1-\frac{(n-k)(m+2i)}{(n-i)(k+m+i)} .
$$
Thus $\beta_j\le\exp(-c_m j^2/k)$ for $k\le n/2$ and $j\le k$. Also $\beta_j^{-1}\le\exp(C_m j^2/k)$ for $j\le k/2$, since the inverse factors equal $1+(n-k)(m+2i)/[(k-i)(n+m+i)]$.

### Lower bound on active histograms

Choose any fixed ratio $B>L^2$. Even restricted to active laws there are two populations with ratio greater than $B$ and matching moments through degree $r=\lfloor c_{m,B}\sqrt n\rfloor$. To see this use the separation argument in Part V on the line
$$
 (z,1,\ldots,1,d_0-z),\qquad 1\le z\le\lfloor d_0/2\rfloor,\qquad d_0=n-m+2,
$$
placing a gate last if present. After a deterministic rescaling the target lies between $c\sqrt z$ and $C\sqrt z$ for fixed positive constants. Any degree-$r$ sandwich at factor $B$ therefore gives a polynomial $Q$ with $c\sqrt z\le Q(z)\le BC\sqrt z$ on that grid. The polynomial $(Q(z)-Q(1))/(z-1)$ is bounded at integers $z\ge2$ by $O_B(1/\sqrt z)$. At a sufficiently large fixed integer it is bounded below by a positive constant. At another larger fixed integer its absolute value is at most half that constant. The same grid-to-continuum and derivative argument as in Part V forces $r\gtrsim_{m,B}\sqrt n$, a contradiction at small $c_{m,B}$.

If $k\le r$ these populations have identical observations. Otherwise their density difference against uniform histograms is orthogonal to degrees through $r$ and has $L^2$ norm at most $2\sqrt{\binom{n+m-1}{m-1}}$. Applying $T^*$ and bounding the resulting $L^1$ norm by its $L^2$ norm gives one-person total variation at most
$$
 \sqrt{\binom{n+m-1}{m-1}\beta_{r+1}}
 \ \le C_m n^{p/2}\exp(-c_{m,B}n/k)\qquad(k\le n/2).
$$
The total variation for $N$ people is at most $N$ times this quantity. Since the two allowed intervals for the estimate are disjoint, success probability $2/3$ requires total variation at least $1/3$. Hence $\log N_*\ge c_{m,L}n/k-(p/2)\log n-O_m(1)$.

There is also a lower bound $N_*\gtrsim_{m,L} n^{p/2}$ even with all reports. Compare the deterministic histogram $(1,\ldots,1,n-m+1)$ to a mixture of that histogram with a nearly balanced active one of mass $C_{m,L}n^{-p/2}$. In both cases permute items uniformly. The balanced value of $f$ is larger by order $n^{p/2}$ even with the gate last. Choose the constant for a ratio above $L^2$ and bound one-person total variation by that mass. Combining the two lower bounds gives the claimed logarithmic order, covering $k>n/2$ as well.

### Upper bound by inversion on low degrees

Let $\epsilon>0$ be a small constant depending on $L$. The shifted Chebyshev construction at the end of the upper bound in Part V gives a polynomial $U$ of degree $r\le C_{m,L}\sqrt n$ satisfying $|U-f|\le\epsilon f$ on every histogram. For $k\ge2r$ solve $Tg=U$ on the corresponding polynomial spaces by the minimum-norm inverse. Then
$$
 \|g\|_\infty\le
 \sqrt{\binom{k+m-1}{m-1}}\,\beta_r^{-1/2}\|U\|_{L^2}
 \le C_{m,L} n^{p/2+m/2+1}\exp(C_{m,L}n/k).
$$
Here the norms use the uniform reference measures, so this pointwise bound is valid for every actual population. Average $g(t)$ over fresh people. Its bias is at most $\epsilon\mathbb E f$. On active histograms $f\ge\sqrt{n-m+1}$. By the variance bound $N\ge C_{m,L}n^{2m}\exp(C_{m,L}n/k)$ suffices to make the random error at most $\epsilon\mathbb E f$ with probability at least $2/3$. This proves the asserted upper bound. The argument is information theoretic and does not promise numerical stability at large $n$.

## Nearest prior work and editorial judgment

These are targeted comparisons to primary sources. I found no equivalent of the combined fixed-law learning theorem and the two thresholds for identifying its scale. This search cannot establish priority.

- **Symmetry on oriented faces.** The cycle and cut spaces already diagonalize the edge covariance of a random voting margin under impartial culture. This is a particularly close analogue at $p=2$, with a different random edge variable. Claims of novelty should concern the specific report determinant, its observable events and the attainable policy values. [Harrison-Trainor, Theorems 4.1 and 5.1](https://arxiv.org/pdf/2009.02979#page=14)
- **Matrix and tensor completion.** The generic fourth-root upper rate and sign hull are well anticipated. The matrix result uses random entry sampling with a controlled sampling distribution. The cited tensor packings use repeated copies of a matrix across further coordinates. They do not supply the adaptive one-person observation law or simultaneous feasibility of the replacement signs. [Cai and Zhou, Theorem 3.3](https://arxiv.org/pdf/1303.0341#page=11) [Ghadermarzy, Plan and Yılmaz, Lemma 28](https://arxiv.org/pdf/1711.04965#page=39) [Their binary analogue, Lemma 19](https://arxiv.org/pdf/1804.00108#page=21)
- **Limited independence.** Exact small sign spaces, amplification of high moments of linear forms and the extremal mass of one atom under fixed-order independence are established ideas. In particular, the exponent $\lfloor k/2\rfloor$ is familiar. The steps worth separating are the multiplicity control for products across groups, realization by a categorical report law, and the lower bound against adaptive observations through diffuse posterior seed weights. Summing information over neighboring signals in adaptive sensing is also classical. [Pass and Spektor, Proposition 2.1](https://arxiv.org/pdf/1708.08775#page=3) [Peled, Yadin and Yehudayoff, §1](https://arxiv.org/pdf/0801.0059#page=7) [Arias-Castro, Candès and Davenport, §2](https://arxiv.org/pdf/1111.4646#page=9)
- **Adaptive sampling.** Variance-aware elimination already appears in fixed-confidence identification. The small-cap pilot only needs a bound on expected error in estimating a maximum event probability. What gives it meaning here is that the same observable event controls every signed feasible value and admits a matching proof with exact table laws. [Lu, Tao and Zhang, UAI 2021](https://proceedings.mlr.press/v161/lu21a.html)
- **Moment inversion.** The approximation duality and Chebyshev method are standard. Binomial-mixture recovery already exhibits a $\sqrt{k\log N}$ effective degree in a specified regime for absolute Wasserstein loss. The hypergeometric down-up spectrum in Part VI is known exactly. Here the target is a relative approximation on an integer simplex, dictated by the replacement geometry. The main statistical point is the separation between learning a policy and inferring the scale of what any conditional outcome law could permit. [Wu and Yang, Eqs. 54–55](https://arxiv.org/pdf/1504.01227#page=21) [Vinayak, Kong, Valiant and Kakade, Theorems 3.2–3.3](https://arxiv.org/pdf/1902.04553#page=6) [Khare and Zhou, Theorem 4.5](https://arxiv.org/pdf/0906.4242#page=18)

I would prioritize Parts II, V and VI as a coherent contribution. They isolate three distinct resource questions. Learning a useful comparison requires information about outcomes. Characterizing the maximum possible improvement given a report law is a separate inverse problem. Estimating that scale from finitely many people is harder again. The exact final one-item distinction in Part V is optional. Part III directly tests whether the exchangeability premise can be weakened to local independence. Part IV extends the earlier class statements near zero. Neither is needed to prove the exchangeable separation.

There is an important qualification about the practical question. With a fixed absolute target, every exchangeable replacement oracle tends to zero. A more informative comparison uses the natural radius as its accuracy scale. For example, under a single active histogram and unrestricted outcomes, attaining regret below a small fixed fraction of the radius costs order $d^2/n$ people at depth $m$ by Part II. When arbitrary mixtures of active histograms are allowed, the scale itself can still be impossible to infer uniformly from report-only records of depth $m$ at any budget. Neither theorem provides causal evidence for a changing user, and neither says actual application reports are exchangeable.

## Independent finite checks

I reproduced the earlier note's embedded script at its reviewed blob. I also ran [verify_spectrum.py](verify_spectrum.py), Git blob `2b7f0314ca3802e01d92edf128347122ad18ca38`, in the root project at `4a31c5c6` with lockfile blob `fc54caba6cff1bd7173dca05a7a06391e0fdcfae`, CPython 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. All inputs are deterministic, synthetic and fully enumerated within the indicated checks. There is no fitted model or data split. Floating equality checks use absolute tolerance $10^{-10}$ and zero relative tolerance. The LPs use SciPy's default HiGHS solver. Reproduce the additional checks from the repository root.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
taskset --cpu-list 0,1 uv run --locked --offline python -W error agents/before-learning/matched/verify_spectrum.py
~~~

- Direct LPs for four items per class at $m=2,3,4$ gave optima multiplied by $d$ of $8,48,192$ respectively. The incidence count bound held on all $6,561$ ternary labelings of eight probes in four pairs.
- The conditional mate identities held on $72,784$ nonempty cells across $m=2,3,4$. Both tilts gave the predicted raw determinant shifts on all $704$ tested combinations of face, gate and scaling, including off-block zeros. These checks use one tuple of probe pairs, so they do not independently certify the simultaneous bounded-function lemma.
- Exact rational interpolation checked histograms for $m=2,\ldots,6$, $n=7m$. The two-set depth witness worked on each union size from $m$ to $2m-2$ for those $m$. Six small sign arrays checked limited independence, conditional seed bounds and determinant shifts. With $m=3$ on four probes, three-wise uniform reports gave projected eigenvalue $0.07484568$ at $Q=16$ versus $0.07407407$ at $Q=32$ with an extra bucket bit. The latter is the independent value.
- The hypergeometric matrix row spaces confirmed the predicted exact radius depths for $m=2,3,4$ and $m<n\le10$. The singular values agreed with the down-up formula at every depth for $(m,n)=(2,24),(3,12),(4,9)$. Direct optimization over pairs of mixing measures and the dual polynomial LP agreed in every finite case below. They use the same LP solver and are checks of the formulations. They cannot establish the asymptotic rates.

| Labels | Items | Depth | Worst ratio for total radius | Worst ratio for one gate |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 48 | 2 | 3.500760 | unbounded |
| 2 | 48 | 3 | 3.500760 | 3.500760 |
| 2 | 48 | 6 | 1.270246 | 1.539069 |
| 2 | 48 | 9 | 1.122004 | 1.122004 |
| 3 | 18 | 3 | 3.674235 | unbounded |
| 3 | 18 | 4 | 3.674235 | 3.674235 |
| 3 | 18 | 6 | 1.407541 | 1.409217 |
| 3 | 18 | 9 | 1.025655 | 1.067293 |
