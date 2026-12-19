# Exact Taylor degrees for complete binary pair tables

19 December 2026 · Local derivation for [the small-radius problem](tiny.tex) and [the displaced-means criterion](../anchors/positive.tex). The [earlier rank check](joint-referee.md) covered five through eight signs.

## Results and distinction between the two experiments

In the small-radius problem let $D_l$ be the first degree where a linear functional takes value one on $q$, kills constants and all positive-order multiples of $q$, and kills all products of one through $l$ proper nonempty moments. For $k\ge5$ and $m=\lceil k/2\rceil$,

$$
 D_1=m,\qquad D_2=m+\lfloor m/2\rfloor,\qquad
 D_3=m+\lceil 2m/3\rceil .
$$

At every degree strictly below $D_l$ the target itself is in the span of those pure nuisance products. No multiple of $q$ is needed in that representation. Consequently the small-radius theorem gives, with its assumptions and $s_d=n^{d/2-1}/\sqrt B$, $b_j=n^{j-1}h^j$,

$$
 1\wedge\min\{s_m+b_2,\ s_{D_2}+b_3,\ s_{D_3}+b_4\}
$$

as the order for both risks. Indeed each separation gives the corresponding upper bound. The preceding-degree representations extended with the higher noise columns give the lower bounds $b_2\wedge s_{D_2}$ and $b_3\wedge s_{D_3}$. Take their maximum with $1\wedge s_m$ and $b_4$ from [the same theorem](tiny.tex). The sequence $s_d$ is nondecreasing and $b_j$ is nonincreasing in this range. In particular $D_3=10$ at $k=11,12$, the first departure from $2m-1$.

For the displaced-means criterion the functional must annihilate every positive-order multiple of **each hidden moment**, including moments on smaller sets of size at least four. In this experiment $D=\infty$ for every utility of feature degree at least four. Together with [the quadratic and cubic results](../anchors/positive.tex) the sequence starting at degree two is $2,5,\infty,\infty,\ldots$.

## Graph coordinates and row spaces

Adjoin one constant sign. The features become $X_i X_j$ on every edge of the complete graph by an invertible affine change. Labels are even vertex sets, using the extra sign to complete odd sets. The target $S$ contains $2m$ vertices and leaves at most one vertex outside in the small-radius experiment. The displaced-means argument later allows arbitrary outside vertices. Work in logarithmic sign-edge coordinates $t_e$ and write

$$
 H_A=\mathbb E_{\rm unif}\left[\chi_A(X)\exp\left(\sum_{e=ij} t_e X_iX_j\right)\right],
 \qquad H=H_\varnothing,\quad M_A=H_A/H,\quad q=M_S .
$$

These coordinates preserve the filtration by Taylor degree, since taking logs at one is invertible and constant factors in the tilt cancel. One may average over all signs including the extra sign, since global sign reversal preserves every even character. For a loopless multigraph $G$ let $\partial_G$ denote the derivative taking one partial per edge occurrence at zero, and $\partial G$ its set of odd-degree vertices. Then $\partial_G H_A=\mathbf1\{\partial G=A\}$. In particular $q$ has order $m$, and any one proper moment has a different boundary, giving $D_1=m$.

For $l=2,3$ multiply every input by the unit $H^l$ before taking derivatives. A product of $l$ moments, padded with empty labels as needed, has derivative equal to the number of colorings of the **distinguishable** edge occurrences with $l$ colors that give the prescribed color boundaries. Only rows with $\partial G=S$ matter for membership of the target in the pure nuisance span. These rows already kill constants. The extra constraints for separation are

$$
 \Lambda(q t^\beta)=0\quad (|\beta|\ge1).
$$

The monomials suffice by linearity of truncated jets. In a contributing derivative the occurrences used for $t^\beta$ must form a nonempty even-degree subgraph since $H_S H^{l-1}$ has boundary $S$. Every forest row therefore kills all of these multiples.

For lower bounds retain all rows and restrict the pure columns to labels contained in $S$. This restriction can only make representation harder. For upper bounds use only graphs on $S$, so any label meeting an outside vertex contributes zero. In each argument permutations of the vertices of $S$ and of the factors preserve the target. Group columns by these orbits and sum within each orbit. If a target representation uses orbit sums, it also uses individual columns. For a separating row combination first average over vertex permutations. Vanishing on an orbit sum then implies vanishing on each member, since permuting factors does not change the derivative. Conversely if the target is outside the span of the pure orbit sums, some linear combination of rows vanishes on every pure orbit sum and is nonzero on the target. These are finite-dimensional statements through the chosen degree.

## Two colors

Record a coloring with both boundaries contained in $S$ by $u^b$ when the first boundary has size $2b$. The second boundary is its complement in $S$. In a connected component containing $2j$ target vertices, every even subset of those vertices is achievable as first boundary, equally often. The edge-to-boundary map over $\mathbb F_2$ is linear and onto the even sets of the component, since paths give all pairs. Restricting its image to subsets avoiding the outside vertex preserves equal fiber sizes. Up to a nonzero common scalar for each row, the generating polynomial is the product over components of

$$
 E_j(u)=\sum_b {2j\choose 2b}u^b
 =(1+u)^j\sum_i {j\choose 2i}4^i v^i,
 \qquad v=\frac{u}{(1+u)^2}.
$$

Ignore isolated outside vertices. Each component uses at least $2j-1$ edges, and $\lfloor j/2\rfloor\le j-1$ for $j\ge1$. A row of $m+r$ edges thus has the form $(1+u)^m P(v)$ with $\deg P\le r$. To separate the target it must be possible to combine rows to a nonzero multiple of $1+u^m$, the two endpoints. Yet $(1+u^m)/(1+u)^m$ is the power sum of $1/(1+u)$ and $u/(1+u)$, whose sum is one and product $v$. It has degree exactly $\lfloor m/2\rfloor$ in $v$. For example the recurrence $p_j=p_{j-1}-v p_{j-2}$ with $p_0=2,p_1=1$ gives leading coefficients $2(-1)^i$ at $j=2i$ and $(2i+1)(-1)^i$ at $j=2i+1$. This proves pure representation below $D_2$.

Conversely $i$ disjoint three-leaf stars and $m-2i$ independent edges yield $(1+u)^m(1+4v)^i$. For $0\le i\le\lfloor m/2\rfloor$ these span the required polynomial. All are forests, proving the upper bound with every extra constraint.

## Three colors

Use symbols $x,y,z$ for a vertex in just the first, second or third boundary and $w$ for a vertex in all three. At each target vertex these exhaust the possibilities. Retain colorings with no boundary outside $S$. Let $\Phi_G$ sum the products of the vertex symbols over colorings. This polynomial multiplies under disjoint union. Its coefficients, grouped under permutations of $x,y,z$, encode exactly the column orbits because the four membership counts determine the assignments up to a vertex permutation.

Write

$$
 A=x^2+y^2+z^2,\quad B=x^2 y^2+y^2 z^2+z^2 x^2,\quad C=x^2y^2z^2,
 \quad E=w^2,\quad W=xyzw,\quad T=B+\tfrac32 W,\qquad R_j=x^{2j}+y^{2j}+z^{2j}.
$$

Here $B$ denotes a polynomial only within this graph argument. A row combination killing the pure orbit sums and normalized on the target must yield

$$
 R_m+\sum_{j=1}^m u_j E^j R_{m-j}. \tag{1}
$$

Indeed any tuple containing $S$ has the other two boundaries identical, of size $2j$. The case $j=m$ has $R_0=3$ and an immaterial change of normalization. This condition is necessary even if one drops all the extra multiples of $q$.

### Lower bound using components

Every monomial in $\Phi_G$ has all four exponents of the same parity, because each color boundary has even cardinality. Symmetry in $x,y,z$ therefore puts $\Phi_G$ in

$$
 \mathbb Q[A,B,C,E,W]/(W^2-CE).
$$

This presentation is exact. After reducing powers of $W$ to zero or one, the two parity classes are independent and the elementary symmetric polynomials in $x^2,y^2,z^2$ are algebraically independent. The same holds over the reals. We use rational coefficients since the row matrices are integral.

For a component on $2j$ target vertices with $j+r'$ edges, assign the integer $2j-3r'$. If it includes an outside vertex then $r'\ge j$ and its integer is nonpositive. Otherwise $r'\ge j-1$. The only positive contributions are an isolated edge component, contributing two with polynomial $A$, or a tree on four odd-degree vertices, contributing one with polynomial $A^2+4T$. Indeed the latter tree must be a three-leaf star. The integers sum to $2m-3r$ on a row with $m+r$ edges.

If $r<\lceil 2m/3\rceil$, every row thus belongs to $(A,T)$, and for $m\equiv1\pmod 3$ it belongs to $(A,T^2)$ since the total integer is then at least two. These are ideals of the **color-count polynomial ring**, used only to constrain row outputs. No closure under multiplication of the pure moment span is assumed.

Invert $C$ and set $A=0$. Now $B,C,T$ are free coordinates with $C$ invertible and $E=4(B-T)^2/(9C)$. The lowest $B$-power in each $R_j$ follows from the formal identity

$$
 \sum_{j\ge1}\frac{R_j}{j}t^j=-\log(1+B t^2-C t^3)\quad(A=0).
$$

In $R_{3s}$ the term of $B$-degree zero is $3C^s$. In $R_{3s+2}$ the lowest term is $-(3s+2)BC^s$. In $R_{3s+1}$ for $s\ge1$ it is $(3s+1)s B^2 C^{s-1}/2$. For $m\equiv0,2\pmod3$, setting $T=0$ leaves the lowest term of $R_m$ in (1) uncanceled since every other term contains $B^2$. For $m=3s+1$ work modulo $T^2$. In (1) the coefficient of $TB$ is $-8u_1 C^{s-1}/3$, so vanishing would force $u_1=0$. The $B^2$ term at $T=0$ would then survive. Thus (1) cannot occur below the claimed degree. By the row-space argument this proves pure representation.

### Upper bound using small graphs

Call a homogeneous polynomial of degree $2j$ attainable at excess $r$ if a linear combination of rows on $2j$ target vertices has at most $j+r$ edges per row, gives that polynomial, and kills $q$ times every positive-order monomial for this target set. No normalization or pure cancellation is required in this definition. The polynomial $R_j$ itself imposes the desired normalization and pure cancellation after averaging.

Products of attainable polynomials are attainable with the two excesses added. Take the two linear combinations on disjoint vertex blocks and form their bilinear disjoint union. The coloring polynomials multiply. A derivative for an extra monomial involving a cross edge vanishes. With cross edges set to zero the uniform sign average factors, so $H_S H^2$ is the product of the two block versions. The extra monomial splits across blocks and has positive degree in at least one. The derivative combination on that block annihilates its factor. This proves the extra constraints on the product, even for a monomial using both blocks.

The following tree rows are obtained by counting edge colorings. In the fourth row two degree-three centers are joined and each has two leaves.

| Tree | Excess | Polynomial |
| --- | --- | --- |
| One edge | 0 | $A$ |
| Three-leaf star | 1 | $A^2+4B+6W$ |
| Five-leaf star | 2 | $A^3+12AB+48C+20AW$ |
| Two joined centers | 2 | $A^3+12AB+12C+28AW+4BE$ |
| Seven-leaf star | 3 | $A^4+24A^2B+16B^2+256AC+42A^2W+56BW$ |

For a star with $p$ leaves, a triple of color counts $(i,j,k)$ contributes the multinomial coefficient times $x^i y^j z^k$ times the center symbol determined by the three parities. For the joined centers fix the middle color and use the two leaf counts on each side. The [integer check](graph_degree.py) also enumerates these rows directly.

One extra combination on four vertices $u,v,a,b$ is needed. Let $X$ have three copies of $uv$ and one edge $ab$. Let $Y$ have two copies of $uv$, one $ua$ and one $vb$. Their polynomials are

$$
 \Phi_X=7A^2+6AE,\qquad
 \Phi_Y=3A^2+8B+24W+2AE .
$$

The only nonempty even subgraph of either, as a multiset of edge types, is two copies of $uv$. Differentiating $t_{uv}^2 H_S H^2$ gives six in $X$ and two in $Y$, because removing the two copies leaves a matching and there are respectively three choices and one choice, each with factor $2!$. Hence $Y-X/3$ kills all extra multiples. Its polynomial is $2A^2/3+16T-8B$.

The first two trees give $A,T$ at excesses zero and one. The last combination gives $B$ at two, hence also $W$ at two. The five-leaf and joined-center trees now give $C$ and $BE$ at two. Substituting $W=2(T-B)/3$ in the seven-leaf row leaves coefficient $-64/3$ on $B^2$, with every other term attainable at three. Thus $B^2$ is attainable at three. Finally

$$
 B^3=2TB^2-T^2B+\tfrac94 C(BE)
$$

by $W^2=CE$, giving $B^3$ at four. Grouping powers of $B$ in threes gives $B^b$ at $\lceil4b/3\rceil$. The symmetric polynomial $R_m$ is a linear combination of $A^a B^b C^c$ with $a+2b+3c=m$. Each is attainable at $\lceil4b/3\rceil+2c\le\lceil2m/3\rceil$. This proves the upper bound and completes both degree calculations.

## Why the displaced-means criterion fails at feature degree four

Use the criterion of [positive.tex](../anchors/positive.tex) on the full binary cube. Hidden directions have basis the Walsh labels of size at least four. Work on any finite jet space and denote the image of the product ideal there by $IJ$. Multiplying a hidden $M_A$ by a positive-order series lands in $IJ$, since $H$ is a unit. Also $M_A-H_A\in IJ$ for a hidden label.

Take an even target $S$ of size at least eight and partition it into four odd blocks $L_0,L_1,L_2,L_3$. For a base sign vector $X$, flip blocks $L_i$ according to signs $\epsilon_i$ for $i=1,2,3$, keeping the remaining vertices fixed. If the extra sign changes, globally reverse all signs to restore the convention. Each edge character depends on at most two of the three signs. Normalize each tilted atom weight by $H$. The product of the four normalized weights on the positive parity class equals the product on the negative class, since the sums of each edge feature agree. Expand each normalized atom as $1+\sum_{A\ne\varnothing}M_A\chi_A$.

Subtract the negative product and extract the Walsh coefficient of $\chi_S(X)$. The linear term is $8M_S$ because $\chi_S$ picks up $\epsilon_1\epsilon_2\epsilon_3$. All higher terms containing a hidden label belong to $IJ$. At most four edge labels remain in any other term. If $|S|>8$ these cannot cover $S$, proving $M_S\in IJ$.

For $|S|=8$ the only remaining terms come from perfect matchings on $S$. Average the identity over permutations of $S$. Each of the 105 matchings then has the same coefficient. To count it, restrict the four block signs $1,\epsilon_1,\epsilon_2,\epsilon_3$ to the positive parity class, where they form the four characters of a group of order four. Each matching edge has type the product of its endpoint characters. The edge types multiply to the trivial character. Their multiplicities are therefore four identical, two pairs, or four distinct. The coefficient in the positive product is the permanent of the four corresponding character columns, equal to $24,-8,8$ respectively by summing the 24 permutations. In the negative product one may flip $\epsilon_1$ throughout, negating the permanent since $|L_1|$ is odd.

| Block sizes | Four identical | Two pairs | All distinct | Sum of positive permanents |
| --- | ---: | ---: | ---: | ---: |
| $1,1,1,5$ | 0 | 45 | 60 | 120 |
| $1,1,3,3$ | 6 | 63 | 36 | $-72$ |

In the all-distinct case precisely one edge is within a block, then the remaining three vertices of the largest remaining block join the three singletons. This gives $\binom52 3!$ and $2\binom32 3!$ respectively. Four identical types are possible only in the second row, pairing the two singleton blocks and bijecting the triples. The remaining counts follow by subtraction.

The two averaged identities modulo $IJ$ are thus $8M_S+(2c/105)\sum_P\prod_{e\in P} M_e=0$ with $c=120,-72$ and $P$ ranging over perfect matchings. Eliminating the sum gives $M_S\in IJ$ here too. Hence $H_S$ has zero image modulo $IJ$ at **every** jet degree. A utility of feature degree at least four has a nonzero Walsh coefficient on some such $S$, since a character on $2j$ vertices has feature degree $j$. The displaced-means functional would have to take a nonzero value on this zero class, proving $D=\infty$.

## Reproducible checks

The arguments above are local derivations. [The check script](graph_degree.py) uses only generated graphs, colorings and matchings, with no corpus, split, fitted model or random seed. The starting working tree was based on `02beffb`, including uncommitted sources with SHA-256 prefixes `c26bc200d961` for [tiny.tex](tiny.tex) and `7cf61e0288a2` for [positive.tex](../anchors/positive.tex). From the repository root run

~~~bash
ulimit -v 2097152
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 taskset -c 0 \
uv run --locked --offline python agents/collaborative-memory/heterogeneity/graph_degree.py
~~~

The run verified the seven graph polynomials, the two extra derivatives $6,2$ and the permanent sums $120,-72$ on the 105 matchings. It also checked the following degrees by rational elimination.

| Signs $k$ | $D_2$ | $D_3$ |
| --- | ---: | ---: |
| 5, 6 | 4 | 5 |
| 7, 8 | 6 | 7 |
| 9, 10 | 7 | 9 |
| 11, 12 | 9 | 10 |

For each lower test the script allows an outside vertex and uses only pure columns with no boundary there. For each upper test it uses rows confined to $S$ and includes every orbit of positive-order monomial multipliers of $q$ through the proposed degree. It pads both tests to three factors. On a row with boundary $S$, the three boundary sizes determine the number of vertices in all three as half the excess of their sum over $2m$, hence determine the orbit. Graph generation distributes pairs of excess endpoints among nonleaves, tries all multiplicities between them, then attaches leaves up to relabeling. The finite tests support the counting details. The general conclusions use the arguments above.
