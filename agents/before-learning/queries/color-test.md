# Two lower bounds for testing graph colorability

25 December 2026 · Internal mathematical review, with a joint range of
parameters and finite checks. The lead researcher proposed the column
cliques, the single random graph on groups and the linear tests. This
note derives explicit versions and checks the conversion to two-sided
testing. The column construction uses heavier anchors than the column
vertices. That distinction matters for soundness.

## Claim and setting

Write \(L=\ln k\). The distance to \(k\)-colorability is the minimum
number of monochromatic **unordered** edges divided by \(n^2\).
Indeed deleting just those edges suffices, and any proper coloring after
deletions gives a lower bound on how many deletions were needed.

**Claim.** There are absolute positive constants \(c_0,c_1,C\) such
that for all sufficiently large \(k\),
\[
 0<\varepsilon\le c_0/k,\qquad n\ge C L^2/\varepsilon
 \tag{1}
\]
imply the following. There exist two distributions on simple graphs of
order \(n\), supported respectively on \(k\)-colorable graphs and
graphs of distance at least \(\varepsilon\). Their laws on the induced
subgraph of a uniform sample without replacement of
\(\lfloor c_1 L^2/\varepsilon\rfloor\) vertices have total variation
distance \(o(1)\) as \(k\to\infty\), uniformly in this range.
The bound still holds with the sample positions revealed.

In particular, for some far graph, such a sample is \(k\)-colorable
with probability \(1-o(1)\). Even an arbitrary two-sided decision on
the sample cannot have error at most \(1/3\) on every input. Its
acceptance probabilities under the two experiments would have to differ
by at least \(1/3\). The constructions count vertices, and exhaustive
computation on them is allowed.

This contradicts the order proposed in
[Kushnir and Shapira, Conjecture 1.3](https://drops.dagstuhl.de/storage/00lipics/lipics-vol392-approx-random2026/html/LIPIcs.APPROX-RANDOM.2026.35/LIPIcs.APPROX-RANDOM.2026.35.html).
Their Lemma 2.3 and lower-bound proof use density on large subsets of
a random graph and a balanced blow-up. We also use these two ideas.
The extra logarithm comes from giving a group about \(\log k\) vertices
with different lists. A small sample from that group sees independent
test outcomes even when a common color is planted. In the far graph a
color can cover only a small proportion of each group. This makes the
density argument work below the degree at which the planted graph
would become hard to color. The second construction moves most of the
vertex mass off the tested groups, so the same information bound works
for arbitrarily small \(\varepsilon\).

[Xu, v2, Theorem 1.1](https://arxiv.org/pdf/2610.31489v2#page=2)
gives the upper bound \(O(k\log k/\varepsilon)\). The
[local upper-bound argument, §E](referee-testing-arity.md#e-removing-the-accuracy-logarithm)
would match (1) up to constants. Its ordered defect for an undirected
graph is twice the distance used here. Neither lower bound depends on
that argument. The literature check on 24 December 2026 UTC covered
the named papers and searches for graph colorability testing, vertex
samples and the conjecture. It gives no assurance of priority.

## 1. Lists that hide the planted colors

Use the following common parameters, chosen for slack in the estimates.
\[
 \alpha=2^{-16},\quad t=\lceil 2^{22}L\rceil,\quad
 \ell=\lceil L/256\rceil,\quad h=\lfloor(\log_2 k)/4\rfloor.
\]
Partition the \(k\) color names into \(2^h\) fibers of sizes
\(\lfloor k/2^h\rfloor\) or \(\lceil k/2^h\rceil\). Write
\(z(a)\in\mathbb F_2^h\) for the fiber of name \(a\).
Balanced fibers avoid any restriction that \(k\) be a power of two.

Fix \(t\) linear maps \(B_i:\mathbb F_2^h\to\mathbb F_2^{16}\)
such that stacking any at most \(\ell\) of them gives full row rank.
For existence take all entries independent and fair. For any fixed
\(\ell\) maps the chance of a nontrivial row dependence is at most
\(2^{16\ell-h}\) by summing over nonzero coefficient vectors. The log
of the union bound over \(\binom t\ell\) choices is at most
\[
 \left(\frac{\ln(e\,2^{22}\,256)+16\ln 2}{256}
                    -\frac14+o(1)\right)L,
\]
whose leading coefficient is less than \(-0.12\). Smaller subcollections
inherit the property. Use the same fixed maps in all groups throughout.

There are \(M\le k^8\) groups. Group \(g\) consists of \(t\) row
vertices \((g,i)\), with no edges within the group. The list of a row is
\[
                  A_{gi}=\{a:B_i z(a)=Y_{gi}\}.
\]
In the **independent experiment** the \(Y_{gi}\) are independent and
uniform in \(\mathbb F_2^{16}\). In the **planted experiment** take
independent uniform \(Z_g\in\mathbb F_2^h\) and put \(Y_{gi}=B_i Z_g\).
All other randomness in the graph is independent of these variables
and has the same law in both experiments.

Use \(k\) anchor classes, each of the same size \(W\). They are
independent sets joined completely to each other. Row \((g,i)\) is
joined to the whole anchor class named \(a\) exactly when
\(a\notin A_{gi}\). The tester receives an ordinary graph. A proper
coloring gives the anchor classes distinct
constant colors since there are \(k\) classes and only \(k\) colors.
After renaming, each row must therefore choose a color on its list.

For the independent experiment we will use, with probability \(1-o(1)\),
\[
               \#\{i:a\in A_{gi}\}\le 2\alpha t
                     \quad\text{for all }g,a.                 \tag{2}
\]
For each fixed pair this count has law \(\mathrm{Bin}(t,\alpha)\).
The probability of exceeding twice the mean is at most
\(\exp(-\alpha t/3)\), and there are at most \(k^9\) pairs.

**Information in a small sample.** Let the base graph have \(n_0\)
vertices. Use
\[
  c_*=\exp(-3072)/(256 e),\qquad
  s_0=\lfloor c_* n_0 L/t\rfloor .
  \tag{3}
\]
For a uniform sample of at most \(s_0\) vertices the probability of
seeing more than \(\ell\) rows of any group is at most
\[
 M\binom{t}{\ell}(s_0/n_0)^\ell
       \le k^8(256 e c_*)^\ell\le k^{-4}.
\]
The first bound follows by considering each possible set of \(\ell\)
specified vertices. Conditional on any remaining choice of sample
positions, the observed \(Y\)'s have the same joint law in both
experiments by full row rank and independence across groups. This
remains true if the tester is told the groups of the sampled rows and
all of their lists. All other sampled edges are determined from these
and the independent common randomness. Thus before conditioning either
experiment on its promise, the total variation distance is at most
\(k^{-4}\). Conditioning on a graph event of probability \(1-o(1)\)
changes any observation law by \(o(1)\). We now verify those events.

**Rounding identical vertices.** An independent class whose vertices
have identical neighborhoods can be made monochromatic without
increasing the number of conflicts. Choose the color with fewest
neighbors of that color, keeping all colors outside the class fixed.
Apply this successively to the classes in question. This also shows
that a balanced blow-up by factor \(u\) multiplies the minimum
conflict count by exactly \(u^2\).

## 2. One random graph on the groups

Assume \(k L\le M\le k^8\). Put
\[
    p=\frac{k L}{10M},\qquad W=t\lceil M/k\rceil .
\]
Draw \(H\sim G(M,p)\). For each edge of \(H\), join its row groups
by a complete bipartite graph. These and the list and anchor edges
are all the edges. The order \(n_0=Mt+kW\) lies in \([2Mt,3Mt]\).

### 2.1. The planted experiment is colorable

With probability \(1-o(1)\) each fiber has at most \(2M/2^h\)
groups assigned to it. This is a binomial upper tail and a union
bound over \(2^h\) fibers. Condition on such a prefix assignment,
leaving the edges of \(H\) independent.

Process groups in a fixed order. Give each the first available color
in its fiber, using this color for every row of the group. Expose
only edges to earlier groups at that step. If the current fiber has
\(b\) colors and \(m_a\) earlier groups received color \(a\) in
this fiber, the availability events are conditionally independent
over \(a\), with probabilities \((1-p)^{m_a}\). The incident edges
being inspected are fresh and their sets are disjoint for different
colors. The expected number available is at least
\[
   b(1-p)^{\sum_a m_a/b}
   \ge b(1-p)^{3M/k}\ge b\,k^{-1/3}
   \ge \tfrac12 k^{5/12}.
\]
Here \(b\ge\lfloor k/2^h\rfloor\), the first inequality uses convexity,
and \(-\ln(1-p)\le p/(1-p)\) with \(p\le 1/10\). The chance of no
available color is at most \(\exp(-k^{5/12}/2)\) at each step, so
the union bound over \(M\) works. Every chosen color satisfies all
lists of its group. Color the anchors by their names.

### 2.2. Density on sets gives density for bounded weights

Put \(s_* =128 L/p=1280 M/k\). With probability \(1-o(1)\),
\[
         e_H(S)\ge p |S|^2/8\qquad (|S|\ge s_*).              \tag{4}
\]
For \(s=|S|\) in this range the mean is at least \(ps^2/4\).
The chance of seeing less than half this lower bound is at most
\(\exp(-ps^2/32)\). Multiply by \((eM/s)^s\le(ek)^s\) and sum
over \(s\ge s_*\), using \(ps\ge128 L\).

For any \(0\le x_g\le u\) with \(u>0\) and \(T=\sum_g x_g\),
select each group independently with probability \(x_g/u\).
Taking expectations in (4), with zero as the bound below \(s_*\),
gives
\[
 \sum_{gu\in E(H)} x_gx_u
   \ge \frac p8(T^2-u^2s_*^2)
   \ge \frac p{16} T^2\quad\text{if }T\ge2u s_* .           \tag{5}
\]
Indeed \(\mathbb E|S|^2\ge(T/u)^2\), and dropping the small sets loses
at most \(s_*^2\) in that expectation. This is simultaneous for all
weights since (4) is deterministic once \(H\) is fixed.

### 2.3. The independent experiment is far

Assume (2) and (4). Suppose a coloring has fewer than
\(\alpha M t^2 L\) conflicts. Round the anchor classes. Let \(F\)
be the colors missing on the anchors. Each missing color forces an
excess class on some occupied color, so at least \(|F|\) unordered
class pairs are monochromatic. In particular
\[
      |F|\le \alpha M t^2 L/W^2
             \le \alpha k^2 L/M\le\alpha k .
\]
For each occupied color \(a\), fix one representative anchor name
\(j(a)\) carrying it. Discard from the count of row masses every
row assigned such an \(a\) with \(j(a)\notin A_{gi}\). Each costs
at least \(W\) conflicts, so fewer than
\(\alpha M t^2 L/W\le\alpha M t\) rows are discarded.

Let \(x_{ga}\) be the number of remaining rows in group \(g\)
assigned \(a\), divided by \(t\), and let \(T_a=\sum_g x_{ga}\).
For \(a\notin F\) use (2) with name \(j(a)\) to get
\(x_{ga}\le 2\alpha\). For \(a\in F\) use \(x_{ga}\le1\).
The total mass is at least \((1-\alpha)M\). Colors below the
threshold \(2u s_*\) in (5), with their respective caps as \(u\),
carry in total at most
\[
         4\alpha k s_*+2|F|s_*\le 6\alpha\cdot1280M .
\]
Thus colors meeting their thresholds carry at least \(M/2\).
By (5) and Cauchy–Schwarz, conflicts on row edges alone number at least
\[
    t^2\frac{p}{16}\frac{(M/2)^2}{k}
               = M t^2 L/640 > \alpha M t^2 L .
\]
This contradiction allows anchors to share colors and accounts for
all the resulting unrestricted colors. In particular the distance is
at least
\[
                   2^{-20} L/M.                              \tag{6}
\]

## 3. Column cliques for the small-distance range

Take \(M=k^3\) and any integer \(w\ge M t L\). Besides the row
groups use \(64M/k\) disjoint cliques of \(k\) column positions.
Blow each position up into \(w\) identical independent vertices.
Take \(W=\lceil8 L\rceil w\) for each anchor class. Independently
for each group and each column position, join them completely with
probability
\[
                          p=k L/(4M).
\]
There are no row-to-row edges, and the only remaining edges are
the list and anchor edges. Now
\[
                 64 M w\le n_0=64 M w+kW+Mt\le128 M w .
\]

### 3.1. Simultaneous matchings in the planted experiment

In each group choose independently and uniformly one of the colors in
its planted fiber. Use this color on all its rows. Unconditionally
the chosen colors have probabilities at most \((1+o(1))/k\) each
by the balanced sizes. With probability \(1-o(1)\) no color occurs
more than \(2M/k\) times, by a binomial tail and a union bound.

Condition on these choices. Within a column clique form the bipartite
graph of its positions and the colors they can receive. Entry
\((v,a)\) is allowed when \(v\) sees no group using \(a\). These
events are independent over entries since the sets of tested
group-position pairs are disjoint. Each probability is at least
\[
             (1-p)^{2M/k}\ge k^{-2/3}
\]
for large \(k\), using \(p\le1/4\).

By Hall's criterion a failure requires \(j\) positions and
\(k-j+1\) colors with no allowed entry between them. For
\(u=\min(j,k-j+1)\) there are at most \(k^{2u}\) choices for
fixed \(j\), and the product \(j(k-j+1)\) is at least \(ku/2\).
Thus the failure probability for the clique is at most
\[
         2\sum_{u\ge1} k^{2u}\exp(-u k^{1/3}/2).
\]
This is \(o(k^{-2})\), so with probability \(1-o(1)\) all
\(64 k^2\) cliques have perfect matchings. They complete the
coloring together with the named anchors.

### 3.2. Uniformity over all column colorings

Assume a permutation of the colors on each clique. For a fixed such
choice let \(X_{ga}\) count neighboring column positions carrying
color \(a\) for group \(g\). The \(M k\) random variables are
independent with law \(\mathrm{Bin}(64 M/k,p)\) and mean \(16L\).
Again their underlying edge sets are disjoint. The probability
that \(X_{ga}<8L\) is at most \(k^{-2}\). Call such a pair light.
The probability that *some* choice has at least \(128M\) light pairs
is at most
\[
         k^{64M}\binom{Mk}{128M}k^{-256M}\le k^{-64M}.
\]
This bound permits the eventual coloring to depend on every edge.

### 3.3. Robustness of the constraints

Assume (2) and the preceding event of fewer than \(128M\) light
pairs for every choice. Round each anchor class and blown-up
column position. A repeated color on a clique or among anchors
already costs at least \(w^2\ge M t w L\). Otherwise rename by
the anchor permutation. A row receiving an off-list color costs
at least \(W\) conflicts. A row receiving a color outside the
light pairs costs at least \(8 Lw\). By (2), at most
\(128 M\cdot 2\alpha t < Mt/2\) rows can be both on-list and light.
Consequently every coloring costs at least \(M t w L\), giving
distance at least
\[
                      2^{-14}t L/(M w).                      \tag{7}
\]

If the anchor weight were just \(w\), ignoring *every* list could
cost only \(Mt w\) on the anchor edges. Moreover, with high probability
the random group colors and column matchings in §3.1 exist independently
of the lists. In that case the \(Mt w\) bound is attainable as an upper
bound on **all** conflicts. This is why the separate factor on the
anchor weights is needed in the proposed argument.

## 4. Parameters, populations and access

Take \(c_0=2^{-24}\) in (1) for large \(k\).

* For \(\varepsilon\ge 2^{-22} L/k^8\) use §2 with
  \(M=\lfloor2^{-22}L/\varepsilon\rfloor\).
  Then \(kL\le M\le k^8\) and (6) is at least \(4\varepsilon\).
* For smaller \(\varepsilon\) use §3 with
  \(w=\lfloor2^{-16} t L/(M\varepsilon)\rfloor\).
  Its unrounded value exceeds \(64 t k^5\), so \(w\ge Mt L\).
  Equation (7) is at least \(4\varepsilon\).

Both give \(n_0=\Theta(L^2/\varepsilon)\) and hence
\(s_0=\Theta(L^2/\varepsilon)\) in (3). The two experiments have
the same deterministic order in each case. Condition the independent
experiment on distance at least \(4\varepsilon\) and the planted one
on colorability. Every probability estimate above is uniform in the
specified parameter range.

For any \(n\ge n_0\), take a balanced blow-up of factor
\(\lfloor n/n_0\rfloor\) and pad with isolated vertices. At least half
the final vertices are in the blow-up, so the far promise survives.
The proper coloring extends. The occupied original positions of a
uniform sample are uniform conditional on their number by symmetry.
The positions, their multiplicities and the isolated vertices are
independent of the base graph. The sample depends on at most \(s_0\)
occupied positions, so the same total variation bound holds. This
proves (1), including all sufficiently large populations for each
choice of the parameters.

The same argument gives an adaptive lower bound on **distinct
vertices touched** by adjacency queries. Randomly relabel both
distributions. The next new name queried gets the next unseen vertex
of an independent random permutation. The transcript is consequently
a randomized function of the induced ordered sample on the maximum
number of names touched, padding with unused names as needed. It also
gives a lower bound of half this order on adjacency queries since each
uses at most two names. This argument supplies no quadratic query lower
bound and assumes no degrees, neighbor lists or other side information
are available.

For bounded \(k\ge2\) a direct two-sided argument supplies the same
order after shrinking the constants. Use a complete \((k+1)\)-partite
graph with one part of size \(r=\lceil4k\varepsilon n\rceil\) and
the other parts splitting the remainder evenly. For
\(\varepsilon\le 1/(16k^2)\) and \(n\) sufficiently large compared
with \(1/\varepsilon\), \(r\) is smallest and the next smallest has
size at least \(n/(2k)\). Rounding the parts shows distance at least
\(\varepsilon\). In the other experiment isolate the first part.
The observations agree until that part is sampled, an event of
probability at most \(s r/n\). Taking \(s\le1/(50k\varepsilon)\)
keeps this below \(1/3\). There are only finitely many \(k\) below the
large-\(k\) threshold.

## 5. Finite diagnostics

The toy example has four colors \(00,01,10,11\), one bit per
test, and three rows testing the first bit, second bit and their
sum modulo two. Every pair of outcomes has the same law in both
experiments. All three together distinguish the laws.

**A ten-vertex obstruction.** Use two groups joined completely and
four singleton anchors. Give both groups the outcome \(001\). Their
three lists are
\[
           \{00,01\},\qquad \{00,10\},\qquad \{01,10\}.
\]
Each group needs two of the same three colors, and they cannot share
a color. One conflict suffices by using \(00,00,01\) on the first
group and \(01,10,10\) on the second. Deleting any row leaves a common
color for the two remaining rows of its group. The opposite group can
use the other two colors. Deleting any anchor frees its name for all
rows of the first group, again leaving a pair for the other. Thus
every proper induced subgraph is 4-colorable. In the two-group
enumeration all 16 planted arrays are colorable. Exactly four of the
64 independent arrays have cost one, the same odd-parity outcome in
both groups. All others are colorable. The far event here is rare,
so conditioning on it does not preserve the indistinguishability
bound from §1.

**Three groups.** Now join three groups as a triangle and use anchors
of weight 28. A list-respecting coloring always costs at most 27
between groups, so the exact optimum uses distinct anchors and
respects every list by the rounding argument.

Enumerating all \(64\) planted outcome arrays gives 24 colorable
instances and 40 of cost three. The \(512\) independent arrays have
the following exact cost counts.

| Conflict count | 0 | 1 | 2 | 3 | 4 | 6 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Independent arrays | 96 | 156 | 72 | 148 | 36 | 4 |

This toy has singleton fibers, so the planted law does not usually
give a proper coloring. It checks the local indistinguishability and
the list reduction separately from the need for many colors in each
fiber. The same diagnostic checks the first inequality of (5) with
density \(1/10\) and threshold three on a cycle of length five, on
16,807 weight vectors. It also compares Hall's criterion with direct
enumeration of permutations for all 65,536 binary matrices of order
four, of which 37,823 have a perfect matching. It checks the cyclic
completion in §6.1 for all permutations of two through seven positions,
all proper nonempty pattern sizes and every positive hit count, for
236,008 trials. These checks are finite and have no bearing on the
asymptotic constants.

Run from the repository root, base revision 6e66108, root lockfile
SHA-256 prefix fbc425c3b208, CPython 3.12.16. All inputs are enumerated,
without fitted parameters, random seeds or external data.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 uv run --locked --offline python -B -W error - <<'PY'
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, e, log
from sys import version

# The three row positions test bits a, b and a+b modulo two.
triples = list(product(range(2), repeat=3))
planted = [(a,b,a^b) for a,b in product(range(2), repeat=2)]
colors = range(4)
def projection(law,I):
    counts = Counter(tuple(bits[i] for i in I) for bits in law)
    return {v:F(c,len(law)) for v,c in counts.items()}
for r in range(3):
    for I in combinations(range(3),r):
        assert projection(triples,I) == projection(planted,I)
assert projection(triples,range(3)) != projection(planted,range(3))

# Enumerate list-respecting assignments for an edge and a triangle.
# For the edge, positive list-respecting optima are exactly one, so
# even unit anchors cannot give a smaller value by violating a list.
def histograms(bits):
    choices = [[c for c in colors if planted[c][i] == b]
               for i,b in enumerate(bits)]
    return set(tuple(x.count(c) for c in colors) for x in product(*choices))
labels = {x:histograms(x) for x in triples}
def distance(x):
    return min(sum(sum(a*b for a,b in zip(u,v))
                   for u,v in combinations(assign,2))
               for assign in product(*(labels[b] for b in x)))
for groups in (2,3):
    for law in [planted, triples]:
        costs = Counter(distance(x) for x in product(law,repeat=groups))
        print(groups,len(law)**groups,sorted(costs.items()))
for x,y in product(triples,repeat=2):
    assert distance((x,y)) == int(x==y and sum(x)%2==1)

# Weighted counting on a 5-cycle, labels taking seven possible weights.
edges = [(i,(i+1)%5) for i in range(5)]
cases = 0
for w in product(range(7),repeat=5):
    # e(S) >= |S|^2/10 for |S| >= 3. We use weights in units of 1/6.
    lhs = sum(w[i]*w[j] for i,j in edges)
    assert 10*lhs >= sum(w)**2 - (3*6)**2
    cases += 1
print("weighted",cases)

# Hall's criterion, all four-by-four binary matrices.
n=4
count=0
for rows in product(range(1<<n),repeat=n):
    match = any(all((x>>c)&1 for x,c in zip(rows,order))
                for order in permutations(range(n)))
    hall = True
    for subset in range(1,1<<n):
        union=0
        for i,x in enumerate(rows):
            if (subset>>i)&1:
                union |= x
        if union.bit_count() < subset.bit_count():
            hall = False
            break
    assert match == hall
    count += match
print("perfect",count,"of",1<<(n*n))

# Cyclic completion gives distinct patterns with uniform incidences.
trials=0
for t in range(2,8):
    for d in range(1,t):
        for hits in range(1,t+1):
            incidences=Counter()
            for perm in permutations(range(t)):
                blocks=[frozenset((perm+perm)[j:j+d])
                        for j in range(0,hits,d)]
                assert len(set(blocks))==len(blocks)
                assert all(perm[i] in blocks[i//d] for i in range(hits))
                incidences.update(blocks)
                trials+=1
            assert len(incidences)==comb(t,d)
            assert len(set(incidences.values()))==1
print("cyclic",trials)

# Asymptotic coefficients. These use natural logs.
rank_loss = (log(e*2**22*256)+16*log(2))/256
assert rank_loss < 1/4
assert 6*1280/2**16 + 1/2**16 < 1/2
assert 2**(-16) < 1/640
print(version.split()[0],"rank loss",round(rank_loss,6))
PY
~~~

## 6. Optional refinement for the canonical tester at smaller orders

One can also obtain the canonical lower bound
\[
                  \Omega\big(\min(n,L^2/\varepsilon)\big)       \tag{8}
\]
at every order for sufficiently large \(k\) and \(0<\varepsilon
\le c'/k\), provided far graphs exist. Every one-sided tester must
accept a \(k\)-colorable induced sample since that sample extends to a
properly colorable graph by adding isolated vertices. Together with
random relabeling as in §4, (8) also bounds the distinct vertices
touched by a one-sided adaptive adjacency tester. The argument below
does not show two-sided indistinguishability at the
smaller orders. The point is to permit a sampled group to use several
colors when it is unusually full.

In §4 one may use \(C=2^{15}\) since \(t\le 2^{23} L\) for large
\(k\). Put \(A=2^{24}C\) and \(c'=2^{-26}/A\). If \(n\ge A k L^2\),
apply (1) with distance parameter
\(\max(\varepsilon,C L^2/n)\le 2^{-24}/k\). This proves (8) even
for a two-sided test. For smaller \(n\) we need a linear lower bound.

### 6.1. Groups of intermediate size

Let \(M=\lceil8A k L\rceil\). Suppose
\(6M/\alpha\le n<A k L^2\). In §2 replace the group size by
\(t=\lfloor n/(3M)\rfloor\), so \(2/\alpha\le t\le L/24\).
Keep \(p=kL/(10M)\) and \(W=t\lceil M/k\rceil\). Give each color
a pattern, a \(d\)-subset of \([t]\) for \(d=\lfloor\alpha t\rfloor\).
Divide the \(k\) names as evenly as possible among all
\(J=\binom td\le2^t\le k^{1/4}\) patterns. A row in position \(i\)
allows exactly the names whose patterns contain \(i\). Thus (2)
holds deterministically, and the proof of (6) still applies as it
only used the cap. The base order \(n_0\) lies between \(n/3\) and
\(n\). Blow up and pad as in §4. With probability \(1-o(1)\) the
final distance is at least \(2^{-20} L/(4M)\ge c'/k\).

Consider first a uniform sample of at most \(\alpha n_0/8\) base
vertices. Conditional on the hit counts \(s_g\), the sampled positions
are independent uniform subsets within the groups. In each group use
a random permutation of the \(t\) positions with the sampled positions
first, ordering both parts uniformly. Given just the counts these are
independent uniform permutations. Divide the first \(s_g\) positions
into successive pieces of length \(d\), the last possibly shorter.
Extend each piece to a pattern of size \(d\) by continuing around the
permutation cyclically from its start. These patterns are distinct
within each group since the starting points are distinct and \(d<t\).
Each group will use one color for each piece. The number of pieces is
at most
\[
      M+\sum_g s_g/d\le M+\alpha(3Mt)/(8d)\le 2M .
\]
For any fixed pattern, the number of groups using it is a sum of
independent indicators with mean at most \(2M/J\) by symmetry.
A Chernoff bound and a union bound over \(J\) show that with
probability \(1-o(1)\) every pattern occurs at most \(4M/J\) times.

Condition on the resulting patterns. Color groups in a fixed order
as in §2.1, exposing only the edges to preceding groups at each step.
For a particular pattern the \(b\ge\lfloor k/J\rfloor\) candidate
colors have independent availability events. Indeed an earlier
group uses at most one color of this pattern. Their total number of
previous uses is at most \(4M/J\). Thus the expected number of
available colors for this piece is at least
\[
          b(1-p)^{4M/(Jb)}
          \ge b(1-p)^{5M/k}
          \ge \tfrac12 k^{3/4-5/9}.
\]
Availability between different pieces of the same group can be
dependent. A union bound on failures, taken before exposing any
incident edges at that step, suffices. There are at most \(2M\)
pieces. The sampled rows are therefore colorable with probability
\(1-o(1)\) over \(H\), the sample and the auxiliary permutations.
Any sampled anchors can receive their named colors. Since the far
event also holds with probability \(1-o(1)\), a fixed far base graph
has this property by averaging. The sample transfer of §4 preserves
it at a sufficiently small absolute multiple of \(n\).

### 6.2. Orders near or below \(k\log k\)

For \(2k\le n<6M/\alpha\) put \(B=64A/\alpha\), \(D=100B\).
Then \(n\le B k L\). Use the random graph \(G(n,1-q)\) with
\(q=k^{-Dk/n}\le e^{-100}\). Any fixed coloring has at least
\(m\ge n^2/(4k)\) same-color vertex pairs by Cauchy–Schwarz.
The chance that fewer than half appear as edges is at most
\[
                 2^m q^{m/2}\le q^{m/4}
                           \le \exp(-D n L/16).
\]
A union bound over \(k^n\) colorings gives distance at least \(1/(8k)\)
with probability \(1-o(1)\). On the other hand a uniform sample of
\(\lfloor n/(2D)\rfloor\) vertices can be colored greedily. At
each step the fresh edges give independent availability events over
colors with total mean at least \(kq^{n/(2Dk)}=\sqrt{k}\).
The failure probability is at most \(n\exp(-\sqrt{k})=o(1)\).
Again average over the graphs. For \(n<2k\) use the complete graph
whenever the far promise is nonempty. It maximizes distance by
edge inclusion, and every sample of at most \(k\) vertices is
colorable. This proves (8).
