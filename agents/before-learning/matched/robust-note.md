# Approximate matching before the first possible difference

2026-12-25 · [Study](README.md) · [Exact results](onset.tex) · [Antecedents](../prior-sequences.md)

These are local derivations for the fixed-table, no-repeat model. The distinction between a guarantee on **every** report table and a small observed difference on **one population** matters throughout. The latter gives no bound here. The final section gives a separate obstruction when a baseline's continuation is prescribed.

## How much error can pass through?

For $1\le t<m$, fix two policies acting on $n\ge T\ge t$ items with $m$ possible reports. Define

$$
 E=\max_{x\in[m]^n}\operatorname{TV}(\mathcal L_+(W_{1:T}\mid x),\mathcal L_-(W_{1:T}\mid x)),\qquad
 D=\max_{x\in[m]^n}\operatorname{TV}(\mathcal L_+(I_t\mid x),\mathcal L_-(I_t\mid x)).
$$

Here $W_s=x_{I_s}$ and TV is half the $\ell_1$ distance. Let $K_{m,t}$ be the least constant in $D\le K_{m,t}E$ over all such choices, including $n$. The same constant controls the change of any fixed $[0,1]$ item score at position $t$. We may take $T=t$ for the upper bounds by projection. Any free pair at horizon $t$ can be extended by uniformly ordering the remaining items in each arm. For fixed $x$, the suffix law depends only on the remaining report counts, determined by $x$ and the prefix. This preserves TV exactly.

Write $L=m-t+1\ge2$. The conclusions proved below are

$$
 K_{m,1}=1,\qquad
 c\,\frac{tm}{L}\ \le\ K_{m,t}\
 \le C\,\frac{tm}{L}\min\left\{\frac mL,\log(2L)\right\},
 \qquad 2\le t<m,
$$

with absolute constants. A separate elementary upper bound has explicit constants. Thus the order is linear in $t$ if $m\ge(1+\delta)t$ for fixed $\delta>0$, and quadratic in $t$ if $m-t$ is fixed. A logarithmic gap remains in part of the intermediate range. The exact finite-channel optimization below characterizes $K_{m,t}$ without a limit over unknown numbers of items.

The ratio concerns arbitrary small contrasts. In particular the determinant example uses a possibly very small scale to keep all policies nonnegative. These results alone do not guarantee that $D$ can be made close to one at a specified positive tolerance $E$. At $t=1$ a table painting any desired subset one color and its complement another reads out that subset's probability, which proves the upper bound one. Two distinct deterministic first choices attain it.

## Direct bound by using two absent reports

Fix $x$ and a target subset $S$ of items. Let $Q_h(S)$ be the signed difference of probabilities of reporting the length-$(t-1)$ word $h$ and then choosing a member of $S$. Let $M_h$ be the set of reports absent from $h$ and $k_h=|M_h|\ge L$. Every randomized recoloring below means drawing an entire new table before the queries and averaging over it. Convexity bounds the resulting report TV by $E$.

Choose an unordered pair of distinct reports, ordered by convention as $b,c$. Mark each item independently with probability $p$. Marked items in $S$ report $b$, marked items outside $S$ report $c$, and an unmarked $b$ becomes $c$. For every $h$ missing both reports, the gap on the word $(h,b)$ is precisely

$$
 p(1-p)^{t-1} Q_h(S).
$$

To see this, expand over paths having the specified reports. All earlier items must be unmarked with their original reports, and the last must be marked and in $S$. Distinctness makes these events independent. Restrict to the $h$ with $Q_h(S)>0$, weight each by $1/\binom{k_h}2$, and sum over all pairs. For each pair the weighted sum is at most $E/\binom L2$ by the definition of TV. Taking $p=1/t$ gives

$$
 K_{m,t}\le t\left(\frac{t}{t-1}\right)^{t-1}
 \frac{\binom m2}{\binom L2}.
$$

For one specified item the leading factor can be omitted. Give that item report $b$ with certainty and replace other occurrences of $b$ by $c$. Reaching the item for the first time at $t$ is independent of its own report. The proof with the same weights applies. The subset bound uses a fixed $S$ across all prefixes, so it does not bound TV of the joint law of $(W_{1:t-1},I_t)$ by the same reasoning.

## Improved bound by varying one report

The proof uses the Harris–Markov constant. If a real polynomial $f$ has degree at most $N$ and $|f(z)|\le B(1+|z|)^N$ on $[-1,1]$, then

$$
 |f'(0)|\le C_0 B N\log(2N).
$$

Indeed $(1+u^2)^N f(u/(1+u^2))$ has the same derivative at zero and is bounded on the whole real line by $B(1+|u|)^{2N}$. Apply [Harris, Proposition 1, Eq. (3)](https://www.ms.uky.edu/~larry/paper.dir/berns-mark.pdf#page=2) or [Révész and Sarantopoulos, Eq. (1.1) and Theorem 1](https://www.renyi.hu/~revesz/harrisfinal.pdf#page=4). The latter give matching order for the scalar extremal problem on the whole real line. The logarithm is therefore intrinsic to that scalar bound. Realizable policy differences obey additional constraints.

Group prefixes by $K\le k_h<2K$, for $K=L,2L,4L,\ldots$ up to $m$. Fix a subset $G$ of $K$ **original colors**. Recolor only items with $x_i\in G$. Each such item keeps its report with probability $u$ inside $S$, $v$ outside $S$, and otherwise reports $b$. Recolor independently. For each $h$ missing $b$, denote the signed vector of word probabilities for $(h,\cdot)$ by $H_h^b$.

Under forced reports $h$, each ordered list of $t$ distinct items has a signed policy weight independent of the table. Keep the lists whose first $t-1$ original reports equal $h$. For each list multiply its weight by $u^r v^{d_h-r}$, where $d_h$ counts positions of $h$ in $G$, and $r$ of those queried items belong to $S$. Sum these weighted terms into $U_h$ for terminal items in $S$ with color in $G$ and $V_h$ for terminal items outside $S$ with color in $G$. Both polynomials are homogeneous of degree $d_h$. Separating the chance that the last item is recolored gives

$$
 H_h^b=R_h+e_b F_h(u,v),\qquad
 F_h(u,v)=(1-u)U_h(u,v)+(1-v)V_h(u,v).
$$

Here $R_h$ accounts for the unmarked final reports, including untouched colors outside $G$, and is independent of $b$ for $b\in M_h$. In particular $U_h(1,1)=Q_h(S\cap x^{-1}(G))$. For every pair $b,c\in M_h$ one has $2|F_h|=\|H_h^b-H_h^c\|_1$. Sum the triangle inequalities over the pairs to obtain $k_h|F_h|\le\sum_{b\in M_h}\|H_h^b\|_1$. For any $u,v\in[0,1]$ this proves

$$
 \sum_{h\text{ in group}} |F_h(u,v)|\le 2mE/K=:B.
$$

The number of repetitions beyond the first appearance of each color in $h$ is $k_h-L$, so $d_h\le K+k_h-L<3K$. Put $d=3K$, $\lambda=1-1/d$ and form $f(z)=\sum_h F_h(1-z,1)$ in this group. The polynomial has degree at most $d$ and is bounded by $B$ on $[0,1]$. For $-1\le z\le0$ put $r=1-z$. Along a ray $F_h$ has only degrees $d_h$ and $d_h+1$, giving the exact extrapolation

$$
 F_h(r,1)= r^{d_h}\left[
 (1+d(r-1))F_h(1,1/r)
 -d(r-1)\lambda^{-d_h} F_h(\lambda,\lambda/r)\right].
$$

As $\lambda^{-d_h}\le e$, this gives $|f(z)|\le(1+e) B(1+|z|)^{2d}$ on the whole interval. The derivative bound now yields

$$
 \left|\sum_h Q_h(S\cap x^{-1}(G))\right|
 =|f'(0)|\le C_1 m E\log(2K).
$$

A uniform $K$-subset $G$ includes each item's color with probability $K/m$. Average first, then sum the group bounds, using $\sum_{K}\log(2K)/K=O(\log(2L)/L)$. This gives $D\le C_2 m^2 E\log(2L)/L$. For $m\le 2t$ combine it with the two-report bound. For $m>2t$ the two-report bound alone is $O(tE)$. This proves the stated upper estimate.

## Two lower bounds

### A single report repeated

Let $r=\lfloor(t-1)/2\rfloor$. Make $r$ queries in a large pool $S$ and $t-1-r$ in a disjoint large pool, uniformly without replacement. Only when every preceding report is a designated color do the arms differ. One then queries a fresh uniform member of $S$, the other a fresh uniform member of the other pool. On a constant table the final item TV is one.

If the two fractions of the designated color are $p,q$, the word TV in the limit of large pools is at most $p^r q^{t-1-r}\max(1-p,1-q)$. This follows from the common prefix and the overlap of at least $\min(p,q)$ in the last report. The bound is uniform in the table up to a vanishing error by coupling sampling with and without replacement until an item repeats. The maximum is $r^r/(r+1)^{r+1}$, taking $0^0=1$, and is approached by setting $q=1$, $p=r/(r+1)$. Thus $K_{m,t}=\Omega(t)$, enough when $m>2t$.

### A near-critical example with two items per report

Suppose $m/2\le t<m$, $t\ge2$. Use $2m$ items $g+,g-$ with target reports $x_{g+}=x_{g-}=g$ and target set $S$ of all plus items. In item coordinates put

$$
 a_g=(e_{g+}+e_{g-})/2,\qquad s=m^{-1}\sum_g(e_{g+}-e_{g-}).
$$

For each distinct-symbol prefix $h$, let $A$ be its set of $t-1$ colors, pick $c\notin A$ by a fixed convention and set $B=A\cup\{c\}$. For every ordered item tuple $i_1,\ldots,i_t$, take the determinant of the matrix with rows $a_{h_j}-a_c$ in prefix order followed by $s$, restricted to those columns in order. Use it as a signed perturbation. For other prefixes use zero. Repeats of an item give zero, and summing over the last item gives zero since each row sums to zero. A sufficiently small multiple can be added to a uniform ordered-list baseline at the last decision only. This keeps all probabilities nonnegative and all earlier choices unchanged.

On the target table, summing over tuples with reports $h$ and terminal membership in $S$ replaces the determinant columns by the corresponding class sums. This gives determinant one, since the upper left block is the identity, the bottom row vanishes on every color and sums to one on $S$. The numerator for this subset is therefore at least the scale times the number of distinct-symbol prefixes.

Fix an arbitrary recoloring $y$. In report coordinates let $P_g=(e_{y_{g+}}+e_{y_{g-}})/2$ and $s'=m^{-1}\sum_g(e_{y_{g+}}-e_{y_{g-}})$. Let $\ell$ count the mixed rows of $P$, meaning those with two distinct reports, and $\ell_A$ the mixed rows in $A$. If $\ell=0$ then $s'=0$. Otherwise the unscaled contribution of a distinct prefix to TV is

$$
 T_h=\tfrac12\sum_{b\notin A}
 \left|\det[\,P_{h_1}-P_c,\ldots,P_{h_{t-1}}-P_c,s'\,]_{\mathrm{rows},\, (h,b)}\right|.
$$

The notation lists rows and then the selected columns. A repeated output column would give zero. Three facts bound the average of $T_h$ over prefixes.

1. Each determinant equals in absolute value the determinant with rows $P_i$ for $i\in B$ and $s'$ after collapsing all output columns outside $(h,b)$ into one column. Replace the collapsed column by the sum of all columns and subtract the $P_c$ row from the other probability rows to see this. At most one mixed probability row can become a unit vector by collapsing, since otherwise two rows coincide. The other mixed rows have norm $1/\sqrt2$. By the determinant bound by the product of row norms, each term is at most $(2\ell/m)\rho^{\ell_A-1}$ for $\rho=1/\sqrt2$. The union of all these row supports before collapsing has size at most $t+3\ell$. It must contain every member of $A$ and also $b$ for a nonzero term, so at most $1+3\ell$ choices of $b$ contribute.
2. There is a fixed set $J$ of at most $3\ell$ input labels whose inclusion in $A$ forces $T_h=0$. If two unmixed rows coincide, use their indices. Otherwise let $O$ be the union of the mixed row supports. Take all mixed indices and the indices of all unmixed rows mapping into $O$. These are at most $\ell+|O|$ rows and at least $|O|$, as at most $m-|O|$ distinct unmixed rows can lie outside $O$. All selected rows and $s'$ are supported on $O$, so they are linearly dependent even before collapsing.
3. Each $j\in J$ is absent from a uniformly random $A$ with probability $L/m$. Given that absence, $A$ has $t-1$ draws from $m-1$ labels, with at least $\ell-1$ mixed labels in that population. Therefore
$$
 \mathbb E[\rho^{\ell_A}\mid j\notin A]
 \le (1-(1-\rho)(t-1)/(m-1))^{\ell-1}
 \le (1-(1-\rho)/3)^{\ell-1}.
$$
For the first inequality expand the product of $\rho+(1-\rho)1\{i\notin A\}$ over the remaining mixed labels. The probability of missing a specified set of $u$ labels without replacement is at most $(1-(t-1)/(m-1))^u$. For the second use $t\ge m/2$ and $t\ge2$.

Using the union bound for missing a member of $J$ now gives

$$
 \mathbb E_h T_h\le
 \frac{L}{m^2}\frac{3\ell^2(1+3\ell)}{\rho}
 (1-(1-\rho)/3)^{\ell-1}
 \le C_3\,\frac L{m^2}.
$$

The last constant is finite because the exponential dominates the cubic. This holds for every recoloring. The common scale and number of prefixes cancel in the ratio, yielding $\Omega(m^2/L)$ as required. The construction depends on preassigned item pairs and labels. It never inspects an unread entry.

## Exact characterization and a computable bracket

There is a way to optimize the ratio directly when a multiplicative constant matters. This is a mathematical reduction, with no claim of practical runtime.

Use $2m$ categories $(g,\sigma)$ recording the target color $g$ and membership $\sigma\in\{0,1\}$ in the target subset. In this auxiliary experiment a policy may query a category repeatedly. Each query returns an independent draw from that category's row of a stochastic matrix $P$ of size $2m\times m$. Let $d$ range over signed differences of category-policy realization weights and their positive rescalings. Equivalently use homogeneous sequence-form constraints with zero initial mass. Every such solution can be scaled into a difference of policies by perturbing a strictly positive uniform policy. See [Koller, Megiddo and von Stengel, §2](https://pdfs.semanticscholar.org/5ec2/6550509b747e3b213206b0eb668a25e9d249.pdf#page=3) for the realization constraints.

Write $v(d)$ for the signed probability of terminal membership on the deterministic channel reporting $g$, and put

$$
 G(d)=\sup_P \frac12\sum_{w\in[m]^t}
 \left|\sum_{i\in[2m]^t} d_{w_{<t}}(i)
                   \prod_{j=1}^t P_{i_j,w_j}\right|.
$$

Then $K_{m,t}=\sup\{v(d):G(d)\le1\}$. To upper-bound any original ratio, fix its maximizing table and subset. Simulate the original policy inside a category policy, remembering virtual identities. Independent reports from $P$ are equivalent to a pre-drawn random recoloring of every original item because no identity repeats. Thus the denominator of the simulated experiment can only decrease. Conversely, implement a pair of category policies using $N\ge t$ distinct clones in each category, sampling fresh identities uniformly and retaining the same target colors. On any recoloring the report laws differ from those under the empirical channel by TV at most $\binom t2/N$ per policy. Couple to sampling with replacement until a repeated clone is drawn. The target numerator is unchanged and the upper limit of the denominators is at most $G(d)$ after accounting for the common rescaling. This proves the reverse inequality. A zero denominator forces zero numerator by the same coupling and the bounds above.

Restrict $P$ to the grid with entries multiples of $1/N$ and call the resulting LP value $K^{(N)}$. Here LP means linear program. Auxiliary variables linearize the finite family of absolute-value constraints. For $N>2mt^2$,

$$
 (1-2mt^2/N)\,K^{(N)}\le K_{m,t}\le K^{(N)} .
$$

For each $P$ a grid channel $P'=(1-m/N)P+(m/N)R$ exists for some channel $R$. Round each entry of $(N-m)P$ upward and complete each row to total $N$. Fix a maximizing $P$ and signs realizing its absolute values. Along the segment to $R$ the signed expression is a polynomial of degree at most $t$, bounded in absolute value by $G(d)$. [Markov's inequality, Eq. (1)](https://www.math.u-szeged.hu/pot/23schur.pdf#page=1) rescaled to $[0,1]$ bounds its derivative by $2t^2G(d)$. Hence the grid captures at least the stated fraction of every denominator. The homogeneity of the optimization gives the bracket.

## A frozen continuation can remove an available change

For $m=2$, let a baseline choose the complete order $1234$, $2341$ or $3124$, each with probability $1/3$. Through two reports a policy can reverse the triangle after either first report. For each fixed first bit $a$, changing the clockwise edges to the reverse edges preserves the count of $aa$ transitions and hence also the count of $ab$ transitions for $b\ne a$.

Now require matching through three reports. If the alternative places positive mass on $21$ after seeing $a$, compare these fixed tables.

| Table in item order | Unique baseline path with initial $ab$ | Third report | Forced third item after $21$ and $ab$ |
|---|---|---|---|
| $(b,a,a,b)$ | $3124$ | $a$ | 3 |
| $(b,a,b,a)$ | $2341$ | $a$ | 4 |

On both tables the word $abb$ has baseline probability zero. The same positive-mass history in the alternative would require two incompatible actions. Thus $21$ has zero mass after either bit. By the [binary circulation argument](onset.tex), the only possible nonzero change at position two would reverse that triangle and would give $21$ positive mass. This freezes the second-position marginals. The uniform-extension argument at the beginning remains valid when **both** continuations may be chosen.
