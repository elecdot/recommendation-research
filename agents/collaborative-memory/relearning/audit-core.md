# Independent AI review of the feedback manuscript

19 December 2026. A separately assigned AI reviewer read the research commission, the handoff, all five TeX sources and the finite checks. This is a mathematical review of the initial draft. It gives no verification by a human referee and makes no priority claim. The sources were untracked at review time, on base `a531263`. The first 12 hex digits of the SHA-256 digests identify the reviewed snapshot.

| File | Digest prefix |
| --- | --- |
| `feedback.tex` | `c2dce0ef9542` |
| `upper.tex` | `57187aa6ef6b` |
| `lower.tex` | `065c2a31f883` |
| `extensions.tex` | `c1e816ba1651` |
| `separation.tex` | `fd8169d657eb` |
| `check.py` | `5f74dc0a6fb8` |
| `README.md` | `65fe5ef3f358` |

## Recommendation

**Keep the population-table theorem. Revise the account of empirical tables.** I found no fatal error in the population rates, the training rates, the fixed-error edge case, the identity-table certificate or the two separate family statements. The empirical upper bound is valid and can be strengthened. The suggestion that matching the encoder's own rows is the key to the statistical advantage fails under a natural independent-sample test below. This matters to the scientific interpretation.

Results developed during review are identified separately below. The proposed large-sample extension in [a separate note](large-N-candidate.md) is new work by this reviewer and needs its own independent review.

## Findings requiring a response

1. **Major for interpretation, no change to the stated sample theorem.** The initial [handoff](README.md) attributes the advantage to dependence between a table and a message, conditional on the population. [The original corollary](feedback.tex) proves an upper bound with aligned rows. Independent private and table samples allow the same order even if the encoder never learns the table. The auxiliary sample restricts the decoder to a short list of empirical laws containing a good approximation. See the proof below. Limit claims about alignment to the exact reconstruction procedure.
2. **Major opportunity for a sharp comparison.** The large-catalog gap stated after the empirical lower bound in [the extensions](extensions.tex) closes for $N=\lceil Ar\rceil$ by an external counting result. Keep the elementary basis code as a direct guarantee. Attribute the sharper result and distinguish its computational assumptions and the review status of the new source.
3. **Moderate risk of a false quantifier.** State that $A$ is a fixed sufficiently large constant for an $O(r^2)$ basis-code bound. A statement uniform in unbounded $A$ does not follow from $N^2$ bits. The stronger rate also needs fixed upper and lower multiples of $r$. A single cumulative table cannot in general be treated as the table of an arbitrarily chosen subsample.
4. **Moderate risk of a false reading of the separation.** The two zero-cost statements use separate, known family classes and history length exactly $t$. The decoder knows the fixed collection of profiles or the parity construction. It has no access to the private weights. The common table alone does not identify the family. The exact pointwise and unique-optimum claims cover $m=t+1$. For general $m$ the exceptional cells have small expected cost, with constants depending on fixed tolerance. Preserve these restrictions in summaries. For the $g_+$ lower bound in A one can explicitly restrict to addresses with at least $1/4$ negative target frequency. A constant fraction qualifies by the mean near $1/2$.
5. **Minor proof clarity.** In the identity and small-$m$ cases of [the extensions](extensions.tex), the event referenced as the extra conditions includes $A$ although only an independent $V$ is drawn there. Drop the $A$ condition when $a_*=0$, or draw an independent auxiliary $A$. In the edge argument the $1/3$ signal follows from the failure probability $1/64+o(1)$ and the second moment. The displayed weaker success probability $1/2$ alone would not imply that signal.
6. **Minor algorithmic scope.** The deterministic cover is by existence. The polynomial arithmetic calculation uses the randomized construction, an externally supplied spectral decomposition, real arithmetic including comparisons and square roots, and independent shared draws. The additional messages count bits. No running time or seed-storage guarantee follows for any exhaustive empirical list construction. To keep the spectral computation finite, cap integer costs above $2(t+1)$ at $2(t+1)+1$ before the polynomial recursion.

## Proof audit

### Adaptive spectral cutoff and reuse of random coordinates

* The tensor discard bound uses $\sum_i b_i>2k$ on the discarded tuple, hence total inverse eigenvalue greater than $kR$. Applying Bessel separately at each position charges at most $k$ before dividing by $kR$. Dependence of the projection level on the profile does not spoil Bessel. At level $\ell$ put the indicator of that level inside the vector-valued test function under the **original** law. Conditioning the law first would lose orthogonality.
* On a fixed level, a retained error coefficient must contain a removed spectral index. Sum squared coefficients over the $k$ possible positions of that index. Truncating the other $k-1$ inverse eigenvalues can only raise the probability of being under the cutoff. On a stopping event before $H$ their truncated sum has conditional mean at least $8(k-1)R$. This is at least twice the cutoff for $k\ge2$. The resulting exponential bound suppresses the factor $k\delta_\ell$. The last level and $k=1$ have $k\delta_\ell\le1$. The sum of square roots over levels costs a bounded factor after Cauchy–Schwarz against the level probabilities. There is no extra $\log t$ from this operation.
* In [the tensor lemma](upper.tex), a fixed set of $h$ centered labels occurs with coefficient $\binom{k}{h}/\binom{K}{h}$. Cross terms between distinct sets vanish even for nonsymmetric noise. In a permutation each all-centered cycle is created exactly once as a singleton and incurs one trace factor. Each of its later insertions incurs one operator norm. A cycle containing deterministic labels factors into terms $v^\top\Sigma^a v$. Bounding the permutation sum by $(k-h)!\|v\|^{2(k-h)}\prod_{j=0}^{h-1}(\operatorname{tr}\Sigma+(k-h+j)\|\Sigma\|_{\rm op})$ verifies the factor in the manuscript, including $h=k$. Only the second moments of independent draws enter.
* I checked the two potential sources of selection bias. The successful trial is selected before the fresh coordinate sample. Conditional on the profile and its reconstruction, the ideal residual draws are independent even when their sampled coordinates coincide. The stated moments apply before the discrepancy cap. Coupling and a separately bounded failure symbol suffice for the actual code. Conditioning the second-moment calculation on success of that cap would need a different argument.
* The exact branch has $\eta\le2R/m$ and $m/R\le t+1$, giving the claimed cost by counting discrepancy sets. The sampled branch has $\eta\le2h=O(\delta)$, $\operatorname{tr}\Sigma\le40R\eta/\delta$ and $\|\Sigma\|_{\rm op}\le4$. The parenthesis in the tensor lemma is thus at most $1-q+h/2+O(k/R)$. Its $k$th power is bounded since $h\le q+1/(t+1)$ and $k^2/R=O(1)$. Singular $G$ and $w=0$ cause no additional message.
* Parseval applies to signed arrays. The expected distance bound and the packing-to-cover argument only use the triangle inequality. For a fixed decoder seed each array can be within strict radius $\varepsilon/4$ of at most one separated law. Averaging therefore costs at most one additional bit in the deterministic code. A public spectral envelope works by the contraction version of Bessel. This check covers diagonal bounds independent of $m$.

### Sparse flips, posterior matching and the three tasks

* The norm event uses unconditional randomness of **both** $A$ and the flips. Under this joint law $D=V-a_*A$ has symmetric independent entries and the maximum variance row sum in the symmetric dilation is at most $4n$. The cited [Bandeira–van Handel Corollary 3.12](https://arxiv.org/pdf/1408.6185#page=20) applies. Fixing $A$ before this step would break the symmetry justification. The fourth moment yields $\mathbb E\int|z_V|\ge\sigma/2$. Cauchy–Schwarz loses at most $\sigma/8+o(\sigma)$ on the exclusions, sufficient to fix $A$ with the required conditional mass.
* The change of measure to **uniform cells** is essential. It makes the prediction correlation a linear functional of the signed numerators. Taking the posterior given only the transcript is then legitimate. The independently resampled posterior pair has expected high-order kernel at least $\kappa^2\sigma^2/4$. The Krawtchouk recurrence gives $|H_k|\le q^k$ by direct induction under the displayed inequality, even for large negative correlations. The cap $d\le nt/K_0$ guarantees $pt\ge\min(t/2,K_0)$ while $pd$ controls the finite-population recurrence. These two conditions have different uses.
* A near match permits a global sign and an arbitrary row index. The union of $2n$ Hamming balls costs at most $2n\,2^{dH_2(p/8)}$. Given the flip counts before conditioning on goodness, every eligible row ranges over at least $2^{dH_2(p/2)}/(d+1)$ points. The ratio of the entropy gap to $p\log_2(1/p)$ tends to $3/8$ at zero and is strictly positive up to $1/2$. When $p<1/2$, $pd=n$ and $\log d=O_c(t)$. At $p=1/2$ the dimension may be arbitrarily large but $\log d=o(d)$ uniformly for $d\ge C_c t$. This absorbs row relabeling, the factor for conditioning, and the choice of a positive fraction of rows. Binary divergence yields the claimed information lower bound even with shared coins.
* The sine correction uses an entrywise sine. The operator error is bounded by $O(d(\log n/n)^{3/2})=o(1)$ under the dimension cap. On a query the Gaussian comparison error relative to $\sigma$ is $O(t\sqrt{\log n/2^{t-1}})=o(1)$. For the identity certificate with no upper bound on $m$, the separate average second-moment estimate in the manuscript is necessary.
* The reference event gives a common density floor $1/4$ and a fixed positive fraction of the unsigned signal. For $g_+$, the false-positive probability is bounded in uniform cells by $4e/(\tau\sigma)$. Cauchy–Schwarz against $z_V$ then controls the signed mass. For $g_0$ the two encodings are at different laws with the **same** private $V$. Their difference reveals the signed signal clipped at $1/4$, with discarded integral at most $256\lambda^2\sigma^2+o(\sigma)$. The clipping and orientation estimates close by choosing $\alpha$ first and then the tolerances. This reduction uses two messages and, in the sampling experiment, two independent training sets. Neither side has privileged access to the latent row on the real query.
* Repeating coordinates preserves the simulation on the high-probability event of distinct underlying positions with no extras. The small-$m$ entropy argument avoids a row-separation assumption at $d=t+1$. Under a permutation the successive conditional entropies are nonincreasing, so the one-step deficit is at most the total deficit divided by $d-t$. In the training version the revealed row index set is independent of the matrix and the other Gaussian draws add $O(d^2\log n/n)=o(1)$ bits each. Noise after repetition multiplies the Walsh coefficient of degree $k-1$ in the signed numerator by $(1-2\zeta/t)^k$. On queries with at least $t/4$ negative answers the noisy spike is negligible throughout the stated accuracy range.
* The low-support counterpoint is consistent with [Odlyzko's theorem](https://www-users.cse.umn.edu/~odlyzko/doc/arch/random.vectors.pdf#page=2). For $K\le m/2$ the span condition holds with high probability, uniformly over the subsequent choice of weights. This is a useful counterexample to an uncorrected random-profile lower bound.

### Family separation

For $m=t+1$ the perturbation on odd vertices is orthogonal to all monomials of degree at most two, including terms containing the last coordinate because one of $z_{t-1},z_t$ survives. Each free address appears in exactly 32 odd vertices. Lower bounding each cell mass by $1/(6\cdot2^t)$ allows an independent, uniformly chosen address in the bit-recovery experiment, despite the actual law depending on the bit. For randomized actions one may use the action itself as the bit guess or threshold its conditional mean and lose a factor of two.

For arbitrary $m$, the clean-cell second moment can ignore exclusions and just require any fixed-row match. Conditional on different blocks and the fixed rows, the two selected rows are independent uniform signs even when their coordinate sets overlap. This proves the $a^2+1/B$ bound. Midpoint replacement is restricted to bad cells. On clean cells in family B reporting the midpoint regret would be incorrect, so the rule must use the known $1/6$. The weighted constraint on bit errors implies average advantage at least $a/32$ since $c_l\le1$ and $e_l\le1/2$. The resulting $\Omega(Ba^2)$ carries tolerance-dependent constants.

## Further results obtained during the review

These are proposed additions. The snapshot above does not contain these proofs.

### An empirical list and a sharp rate at a fixed multiple of the sample requirement

For $H=X^\top X$, choose basis columns $J$ from $H$ by a public rule. The matrix $A=X_{:,J}^\top$ has at most $N$ rows, $N$ columns, integer entries, and Gram $H_{J,J}$ with diagonal $N$. [Blackthorn, Theorem 3.1](https://hexagonmath.org/pdf/2612.00850v1#page=9) bounds the number of such realizations by $\exp(O(N^2/\log(3N)))$. The basis identity in the manuscript recovers all remaining columns. Intersecting with the empirical means can only reduce the count. Thus the log list size is $O(\min\{mN,N^2/\log(3N)\})$. An index suffices, with potentially exhaustive computation. Combined with the existing lower bound at $\varepsilon\le\varepsilon_0/2$, this gives $\Theta_{c,A}(r\min\{m,r/\log r\})$ for $N=\lceil Ar\rceil$ and fixed sufficiently large $A$. At $m\ge tr$ the ratio of population to empirical supplementary costs is $\Theta_{c,A}(t\log t)$.

I checked the written proof through Theorem 3.1 and the applicability of [Letwin, Reis and Rothvoss, Corollary 4.4](https://arxiv.org/pdf/2610.29238v2#page=19). In particular, at a doubling of the radius scale the potential increments are nonnegative and telescope to at most $N\log 2$. This lets the later selected rows use the preceding short catalogues. I found no gap in the applicable counting argument. [The repository entry](https://hexagonmath.org/2612.00850v1) labels the work primarily AI-generated with no parts marked as understood by a human. The paper reports a Lean formalization. I did not independently replay that formalization. The simpler $N|J|$ message and the population theorem are independent of this external result.

### Independent table samples and a decoder that alone sees the table

Let the encoder have $N=\lceil Ar\rceil$ private training profiles. Let a separate table be generated from $N$ profiles with the same population law. Write $\widehat P,\widetilde P$ for the two empirical laws. Each sample is internally i.i.d. and independent of the future query. A coupling between the samples is harmless for the upper bound as long as the shared test randomness is independent of both. Let $\mathcal L(H)$ be the list of empirical laws compatible with the public table. If the encoder sees $H$, choose a nearest list member $Q$ to $\widehat P$ in $\Delta_t$. Then

$$
\Delta_t(P,Q)\le 2\Delta_t(P,\widehat P)+\Delta_t(P,\widetilde P).
$$

The expectation is small by the empirical bound. Also $\Delta_s\le\Delta_t$ by marginalization. Thus row alignment is only needed for directly transmitting the actual basis columns.

If **only the decoder sees the table**, use the random parity test of [Kushilevitz, Ostrovsky and Rabani, Section 2](https://www.cs.princeton.edu/courses/archive/spring05/cos598E/bib/kushilevitz.pdf#page=4). Put $L=\binom m{t+1}$. For each empirical law use the set of triples $(J,y,k)$ where $|J|=t+1$, $y$ is a sign pattern on $J$, and $1\le k\le\operatorname{count}_J(y)$. The symmetric difference between two sets has size $NL\Delta_t$. For each test draw independent public Bernoulli bits at all positions with probability $(1-\exp(-1/(NL\varepsilon)))/2$ and send the parity over the private set. The disagreement rate for two laws at distance $x$ is exactly $(1-\exp(-x/\varepsilon))/2$.

With sufficiently large fixed $A$, the expected $\Delta_t$ of each empirical law from $P$ is at most $\varepsilon/200$. Changing one row changes this distance by at most $2/N$. Bounded differences therefore put both within $\varepsilon/100$ with failure probability $2\exp(-\Omega(N\varepsilon^2))=o(\varepsilon)$ in the stated range. A candidate at distance at most $\varepsilon/50$ from the private sample now exists. The parity probabilities for such a candidate and for those beyond $\varepsilon/8$ differ by an absolute constant. If $M$ bounds the list size over all tables, $O(\log M+\log(1/\varepsilon))$ independent tests suffice by Hoeffding and a union bound to make the probability of choosing a far candidate at most $\varepsilon/4$. The decoder minimizes Hamming distance over the list. On success $2\Delta_t(P,Q)\le2(\varepsilon/100+\varepsilon/8)$. All losses can be bounded by one on failure. The independent-sample lower bound follows by allowing a known-law encoder to simulate both samples and send the counts plus the alleged message in the original counting reduction.

The same argument handles candidates from a deterministic population cover with real probabilities. Round each marginal to a common multiple of $1/M'$ summing to one, for $M'$ a multiple of $N$ larger than $1000\cdot2^{t+1}/\varepsilon$, and allow an additional $\varepsilon/1000$ of distance per rounded vector. Only the test representation is rounded. Using a common grid permits a decoder to read different lengths of a single random-bit sequence for different lists. This is an existence statement with potentially very large public randomness.

### A collision bound when there are many rows

The following argument was also found independently by the principal agent. Add a fixed positive uniform component in the hard family and keep the common first and second moments, as in the noise construction before applying flips. In dimension $d$ let $D=d(d+1)/2$ and reveal the mixture labels and all nonuniform rows. The remaining $L$ uniform rows contribute an independent count vector. With exponentially high probability $L\ge cN$. Given the first $j-1$ complete columns, the $j$th column contributes its sum and its $j-1$ inner products. The mean conditional collision probability for two independent new columns is

$$
\mathbb E_{h\sim\operatorname{Bin}(L,1/2)}
\left(2^{-h}\binom{h}{h/2}\right)^j,
$$

with the bracket zero for odd $h$. Conditional on the mismatch positions the signs of the differences are uniform. Their products with earlier independent columns are again independent uniform signs, including independence from the original difference signs. This proves the formula. For $h\ge L/4$ the bracket is at most $C/\sqrt L$. Below that threshold the probability is $\exp(-\Omega(L))$. When $N\ge C'd\log(2d)$ this yields at least $(j/2)\log L-O(j)$ bits of conditional Shannon entropy by Jensen and the collision bound. Summing and removing the extra conditioning gives $H(H_N\mid V)\ge(D/2)\log N-O(D)$. The common population moments bound each unconditional count variance by $N$, so $H(H_N)\le(D/2)\log N+O(D)$ by adding independent unit-width uniform jitter and comparing with Gaussian entropy. Hence $I(V;H_N)=O(d^2)$ per table. A sufficiently small constant multiple of $\min\{m,r,N/\log(2N)\}$ for $d$, with the manuscript's repetition convention, yields $\Omega(r\min\{m,r,N/\log(2N)\})$ required supplementary bits when $N\gtrsim r$. In particular at $m\asymp r$ a single sufficiently large table can require order $r^2$ extra bits. The count bound at $N\asymp r$ still gives order $r^2/\log r$. These experiments supply a single table at the chosen size, with no intermediate releases.

### A rounding counterexample

This is a proposed boundary for an experiment in which the table alone is free. Keep $N\ge Ar$ and round each empirical probability separately to its nearest dyadic grid point of spacing $\delta=2^{-b}$, $b\ge4$. If $\delta\ge C\sqrt{\log(2+m/r)/r}$ with $C$ sufficiently large, the means-only converse yields $\Omega_c(mr)$ supplementary bits even with this rounded table.

Use the original means-only family with $p=1/2,d=m$. The reference labels are public. For each pair the four probability centers in order $(++,+-,-+,--)$ are $(7,3,3,3)/16$ or $(8,2,2,4)/16$ according to whether the labels are distinct or equal. The single centers are $(5,3)/8$. Every center lies on the grid. The deviation of a population pair from its center is a fixed multiple of the corresponding entry of $V^\top V/n$. Given the fixed $A$, the unconditioned $V$ still has independent uniform entries. Conditioning on goodness multiplies any tail bound by at most 24. Hoeffding applied first to these pairs and then to the training counts gives, for the integer displacement $K$ of a rounded entry from its center in grid units,

$$
\Pr(|K|\ge j)\le C_0\exp(-c_0 r\delta^2 j^2),\qquad j\ge1 .
$$

Comparing with a probability law proportional to $\exp(-c_0 r\delta^2|k|/2)$ bounds $H(K)$ by $C_1\exp(-c_1r\delta^2)$ when $r\delta^2$ is sufficiently large. By subadditivity the entire table costs at most $C_2m^2\exp(-c_1r\delta^2)$ nats. Choose $C$ so this, even twice, is below half the matching lower bound. Sending full sampled profiles gives the opposite order. This argument concerns nearest-grid rounding without dithering. An exact population pair table in addition would change the family available for this converse.

## What still needs a separate review

The list, independent-table, collision and rounding arguments above were proposed during review. The two most consequential checks for [the large-sample extension](large-N-candidate.md) are the dimension-uniform entropy remainder in (1) and the cancellation of the shared-coordinate terms in (7). The latter only works after combining the two correcting components. A bound of order $d^2$ alone cannot prove the full rate when $d/n$ grows. The joint large-sample rate also requires $N\gtrsim r$ in addition to $N\gtrsim\min(m,rt)^{10}$. Taking $m$ proportional to $t$ and $N$ proportional to $t^{10}$ violates the original training lower bound despite satisfying the latter condition.

## Local check

From the repository root, with the reviewed file digests and locked root environment, I reran

~~~sh
OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 UV_CACHE_DIR=/tmp/uv-rams uv run --locked --offline python agents/collaborative-memory/relearning/check.py
~~~

The output matched the handoff. The two family counts were $(1,16,16)$ and $(16,1,16)$, the exact kernel sum was $2815/11$, the 243 tensor trials and 31 decoder contractions passed, and the three matrix reconstructions used 49, 60 and 102 bits. These finite checks use synthetic data and test identities. They cannot settle the asymptotic rates.
