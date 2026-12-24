# Deterministic approximation of multiplayer free games

25 December 2026 · Internal review of the algorithmic consequences of
[the free-game example](alphabet.md#8-a-matching-alphabet-obstruction-in-arity-two)
and [the sampling review](referee-freegames.md).

**Verdict.** Separate the two time bounds in
[Aaronson, Impagliazzo and Moshkovitz (AIM), Corollary 54, (140)](https://arxiv.org/pdf/1401.6848#page=43)
([author copy, Corollary 51](https://www.scottaaronson.com/papers/ammm.pdf#page=43)).
Write \(X=\prod_i|X_i|\) for the number of question tuples,
\(A=\prod_i|A_i|\) for the number of answer tuples and \(N=XA\) for the
number of entries in the verifier table. AIM use \(Y_i,B_i,n\) for our
\(X_i,A_i,N\).

* There is a deterministic algorithm taking
  \(N^{O(1+\varepsilon^{-2}\log A)}\) time for additive error
  \(\varepsilon\), uniformly in the number of players. This gives the
  \(N^{O(\varepsilon^{-2}\log N)}\) bound asked for in
  [AIM, §8, question (3)](https://arxiv.org/pdf/1401.6848#page=44).
  With perfect completeness the exponent improves to
  \(O(1+\varepsilon^{-1}\log A)\) for a gap of \(\varepsilon\).
* The first expression in (140),
  \(\exp(O_\varepsilon(\log X\log A))\), follows at fixed accuracy
  when \(A\le X^{O(1)}\) and all answer sets have at least two elements.
  For unrestricted sizes it would **contradict ETH** even at two players
  with a fixed positive gap and Boolean verifier. Section 3 gives the
  reduction. This conditional obstruction is independent of the failure
  of the sampling estimate.

Take \(0<\varepsilon<1\). The input here is explicit. For rational data, include a polynomial
factor in their encoding length, including the error parameter. All
logarithms in entropy formulas are natural.

## 1. A local marginal LP and its rounding

Questions are drawn independently across players from known laws,
uniform as in AIM or arbitrary rational product laws. A strategy
chooses one answer for each question of its player, maximizing expected
payoff \(V\in[0,1]\). Call the optimum \(\omega\). Assume \(k\ge2\)
and \(|A_i|\ge2\). One player can be optimized directly. Players with
only one answer can first be averaged out of the table.

Order the players arbitrarily. Let
\[
 L=\sum_{i=2}^k\log|A_i|,\qquad
 M_i=|X_i||A_i|,\qquad M=\prod_{i<k}M_i.
\]
For any integer \(t\ge1\) we get a deterministic strategy of value \(w\)
and a rational upper bound \(u\) in time
\(\operatorname{poly}(N,M^t)\) with
\[
 w\le\omega\le u,\qquad
 d(u\Vert w)\le L/t,\quad
 d(p\Vert q)=p\log(p/q)+(1-p)\log((1-p)/(1-q)).             \tag{1}
\]
Use the usual continuous or infinite endpoint conventions. The first
player saves one entropy term. The last player needs only one question
in each local distribution. One may choose the order to exploit both
savings. The proposed symmetric LP with \(t+1\) questions **per player**
also works, since every solution restricts to the smaller LP below.

**Relaxation.** Introduce a variable for each player's answer at each
question, indexed by the pair (player, question). For every set of
indices having at most \(t\) questions per player \(i<k\) and at most
one for player \(k\), introduce the entire joint probability table on
that set. Require nonnegativity, normalization and exact consistency
under deleting any one index. Maximize the expected payoff on a fresh
question tuple using the corresponding local tables. Deterministic
strategies induce feasible point masses, so the LP optimum \(u\)
upper bounds \(\omega\).

There are at most
\[
 (1+M_k)\prod_{i<k}\sum_{r=0}^{\min(t,|X_i|)}
       \binom{|X_i|}{r}|A_i|^r
 \le (1+M_k)\prod_{i<k}(1+M_i)^t\le (1+M_k)M^{2t}
\]
entries. The constraints have polynomial total description length in
this count and the input length. Polynomial-time rational linear
programming suffices. There is no need to optimize an entropy objective.

**Random experiment for the proof.** Fix an optimal LP solution.
A seed \(C_j\) consists of \(j\) independent draws of the questions of
players \(1,\ldots,k-1\), together with their answers. Take a fresh
question tuple \(Q\) of all players with answers \(Z\).
For each experiment draw all questions independently first, then use
the LP law on their union. Repeated indices use the same answer.
Only experiments fitting the stated caps will occur. Consistency means
that after discarding some observations the retained answers have
exactly the LP law on the retained indices. In particular the seed
is independent of the fresh questions. Conditional on a positive-mass
seed and \(Q\), the marginal law of \(Z_i\) depends only on \(C_j,Q_i\).
No distribution on the set of global strategies is presumed.

Write \(h_i(j)=H(Z_i\mid C_j,Q_i)\), with entropy averaged over the
conditioning variables. For \(0\le j<t\), let \(D_j\) be the expected
KL divergence of the conditional fresh answer law from the product of
its marginals given \(C_j,Q\). The entropy chain rule gives
\[
 D_j=\sum_{i=2}^k
 \left[h_i(j)-
 H(Z_i\mid C_j,Q_i,Q_{<i},Z_{<i})\right].                    \tag{2}
\]
Unused question coordinates drop out by consistency and independence.

For \(j<t-1\), retain \(Q_i,Z_i\) as the test coordinate. Only the
question is required to be independent of the seed.
Use \(Q_{<i},Z_{<i}\) as the beginning of a new seed tuple. Complete
it with independent questions for players \(i,\ldots,k-1\) and
their LP answers, including a **separate draw** for \(i\) if \(i<k\).
All these answers are sampled jointly with the retained coordinates.
The separate draw may equal the test question. The union fits since
\(j+2\le t\) and player \(k\) is never seeded. Before completion the
entropy is the second term of (2). After conditioning on the completion
it is \(h_i(j+1)\), which can only be smaller. For \(j=t-1\) simply
lower bound that second term by zero. Thus
\[
 \sum_{j=0}^{t-1}D_j\le\sum_{i=2}^k h_i(0)\le L .            \tag{3}
\]
This argument charges an entire prefix of the other players' fresh
answers in one step. Charging each pair separately could miss
higher-order dependence.

**Rounding.** Take \(j\) uniformly from \(0,\ldots,t-1\). Compare two
experiments with the same law on \(j,C_j,Q\). One uses the conditional
joint answer law, the other the product of its conditional marginals.
Their KL divergence, in that order, is at most \(L/t\) by (3). Apply
the same randomized map in both experiments, returning a bit with
success probability \(V(Q,Z)\). By the log-sum inequality,
\[
 d(u\Vert \bar w)\le L/t ,
\]
where \(\bar w\) is the second experiment's mean payoff. The first
mean is exactly \(u\) by marginal consistency after averaging over
seeds. A particular seed need not preserve the LP score.

For fixed \(j,C_j\), the second experiment is implementable by local
response functions. Independently draw an answer for every (player,
question) from its conditional marginal. Derandomize by fixing one
answer at a time to maximize remaining expected payoff. This is a
weighted average over the explicit table and cannot decrease the
score. Enumerate all \(j\) and positive-mass seeds and keep the best
result. There are at most \(\sum_{j<t}M^j\) candidate sequences.
The probabilities and score comparisons are rational with polynomial
bit length in the LP description. Hence \(\bar w\le w\le\omega\le u\),
and \(d(u\Vert q)\) decreases for \(q\le u\). This proves (1).

**Accuracy.** Pinsker gives \(u-w\le\sqrt{L/(2t)}\). Taking
\(t\ge L/(2\varepsilon^2)\) suffices. For the promise
\(\omega=1\) versus \(\omega\le\delta<1\), with \(0<\delta<1\),
take \(t>L/\log(1/\delta)\). If \(u=1\), (1) gives
\(w\ge\exp(-L/t)>\delta\). Otherwise the perfect case is impossible.
The strict inequality can be tested exactly by
\(\delta^t\prod_{i=2}^k|A_i|<1\). At \(\delta=1-\varepsilon\),
\(t>\!L/\varepsilon\) suffices. Integer upper bounds on \(L\) from
binary lengths also suffice for the additive and gap bounds.

**A finite check with no global extension.** Take \(k=3,t=2\).
The first question is uniform on three positions \(x\). The other two
questions are independent fair bits \(y,z\). The answers are \((a,s)\),
\(s'\), and a three-bit word \(b\). Require \(s=s'\), \(a=b_x\) and
parity of \(b\) equal to \(z\). Use a shared fair bit for all copies
of \(s,s'\). Independently choose \(b\) uniformly of parity \(z\),
and use its queried bits for \(a\). Any two distinct positions are independent
fair bits under either parity, so the prescription is consistent upon
deleting the third player. It attains \(u=1\). A global first-player
answer list fixes three bits. One parity forces at least one mismatch
or full rejection, giving \(\omega=5/6\), attained by changing one bit
for that parity. Here \(D_0=2\log 2\) and \(D_1=(2/3)\log 2\), since
the fresh position repeats the seed with probability \(1/3\). The
product scores are \(1/4\) and \(1/3+(2/3)/2=2/3\) respectively.
This checks both the role of repeated questions and the locality of
the entropy argument.

## 2. Which conclusions need the sampling theorem?

The displayed average bound for product restrictions is
[AIM, Theorem 52, (125)](https://arxiv.org/pdf/1401.6848#page=41).
The two-player example in [the draft, (21)](alphabet.md) satisfies
the sample caps for large \(h\) and fixed accuracy. For example, at
\(\varepsilon=1/16\) and any fixed power of inverse accuracy, the
prescribed subgames have \(O(h)\) questions per player. Their average
optimum tends to one while the full optimum is \(3/4\). Thus the
specific averaging algorithm in Corollary 54 fails for growing alphabets.
Moreover, even if the sample claim held, enumerating and solving all
restrictions by the stated search costs up to \(X^\kappa A^\kappa\)
times polynomial overhead. With \(\kappa\) proportional to \(\log A\)
this calculation retains a \(\log^2 A\) term in the exponent.

[AIM, Theorems 48 and 49](https://arxiv.org/pdf/1401.6848#page=36)
give separate recursive algorithms with an explicit \(k^2\) factor
in the stated exponents. The LP proves the uniform bounds without
any sample theorem. It needs access to the full verifier table.
The collapse \(\mathsf{AM}(\mathrm{poly})=\mathsf{AM}\) has a different
requirement, a polynomial bound on the questions communicated to
the single prover. See
[Bernasconi et al., Theorem 6.1](https://arxiv.org/pdf/2608.00203#page=25).

For [AIM, Corollary 55](https://arxiv.org/pdf/1401.6848#page=43),
let \(c\) be total bits in the challenges and replies and \(n\) the
size of the 3SAT input. Messages have fixed lengths and the challenges
are independent uniform strings. The table has
\(N=2^c\) entries. Consequently a constant-gap simulation takes
\(2^{O(1+c^2)}\operatorname{poly}(n)\) time. For perfect completeness
and soundness \(1-\varepsilon\), the analogous time is
\(2^{O(1+c^2/\varepsilon)}\operatorname{poly}(n,1/\varepsilon)\).
A deterministic verifier gives the table exactly. For a randomized
verification step, average \(O((1+c)/\varepsilon^2)\) independent
trials per entry, using constant \(\varepsilon\) for a constant gap.
Hoeffding and a union bound give simultaneous error at most a quarter
of the gap with probability at least \(2/3\). Every strategy's value
then changes by at most that amount. Perfect completeness is preserved
exactly on a winning strategy. Use the LP with the reduced promise gap.
In particular for inverse-polynomial or larger gaps, communication
\(o(\sqrt{\varepsilon n})\) with perfect completeness would contradict
ETH for deterministic verification or randomized ETH for randomized
verification. For general constant gaps the excluded communication is
\(o(\sqrt n)\). The substitution is \(\log N=O(c)\), even when \(c\)
is polynomial in \(n\).

## 3. Why the separated exponent fails under ETH

The obstruction is already implicit in
[Deligkas, Fearnley and Savani, Definition 2 and Theorem 2](https://arxiv.org/pdf/1608.03574#page=10).
Here are the counting details with slack in the block capacities and
an argument covering **every** clause player's strategy.

Start from [sparse 3SAT under ETH](https://arxiv.org/pdf/2609.07136#page=5)
of size \(n\). By the bounded-occurrence gap
PCP in [AIM, Theorem 24](https://arxiv.org/pdf/1401.6848#page=18),
obtain \(m\le n\operatorname{polylog}n\) three-variable clauses with
maximum variable degree \(d=O(1)\). The alternatives are satisfiable
and at least \(\gamma m\) violated clauses under every assignment for
an absolute \(\gamma>0\). Drop unused variables. Put
\(b=\lceil\sqrt m\rceil\). Partition variables into \(b\) indexed
blocks of size at most \(3b\), allowing empty blocks. Partition clauses
into \(b\) indexed blocks of size at most \(2b\) so each pair of blocks
has at most \(K=36d+3\) incidences.

To see feasibility, insert clauses greedily. At most \(b/2\) blocks
are full. Each variable block has at most \(3db\) incidences, so at
most \(b/12\) clause blocks already have at least \(36d\) incidences
to it. Exclude those for each of the at most three variable blocks
touched by the new clause. At least one choice remains, and insertion
adds at most three incidences to any pair.

Choose a uniform independent block on each side. The variable player
assigns its variables. The clause player assigns the variables of its
clauses. Pad answers to \(3b\) and \(6b\) bits. Accept if the clause
player satisfies its clauses and both players agree on the overlap.
A satisfying assignment wins always. In the other case, any variable
strategy gives a global assignment falsifying at least \(\gamma m\)
clauses. For each such clause, either its block fails the local check
or at least one of its variables is assigned differently by the clause
player. Charge a rejected pair to any incident variable in the first
case and a disagreeing variable in the second. A pair receives at most
\(K\) charges. Thus the loss is at least
\(\gamma m/(Kb^2)\ge\gamma/(4K)\).

Now \(X=b^2,\ A=2^{9b}\), and the Boolean table can be written in
\(2^{O(b)}\operatorname{poly}(n)\) time. At additive error below
\(\gamma/(8K)\), the proposed separated exponent would decide 3SAT
in \(2^{O(b\log b)}\operatorname{poly}(n)=2^{o(n)}\) time. The same
contradiction holds with polynomial input overhead, with logarithms
floored at one, or after duplicating each question equally often on
each side to meet a fixed logarithmic sample cap. A polynomial factor
in \(b\) suffices. Uniform copies induce local randomization, which
cannot raise the optimum.
This is a conditional time lower bound. The sampling counterexample
alone entails no time lower bound.

## 4. Precedents and limits

* [Brandão and Harrow, Corollary 4](https://arxiv.org/pdf/1210.6367#page=11)
  give the two-player asymmetric relaxation via non-signaling
  extensions. Putting the copied player first in §1 gives the same
  parameter dependence. The present proof works with consistent
  local tables and extends the entropy calculation to one fresh
  question from each of arbitrarily many parts.
* [Manurangsi and Raghavendra, §§5.1–5.3](https://arxiv.org/pdf/1607.02986#page=25)
  use total correlation, conditioning and independent rounding for
  dense CSPs, including KL-based guarantees near value one.
  [Jain, Koehler and Risteski, Theorem 3.2 and Appendix A](https://arxiv.org/pdf/1808.07226#page=7)
  give a proof for uniform subsets and discuss local distributions.
  A uniform subset of the union of the parts need not hit each part
  exactly once. For equal large parts the limiting probability is
  \(k!/k^k\). Equation (3) uses independent draws **within each part**
  to avoid paying for that event.
* [Bernasconi, Castiglioni, Celli and Farina, Corollary 6.2](https://arxiv.org/pdf/2607.25693#page=19)
  use polynomial covers with a degree-dependent factor \(\rho(k)\)
  and dimension \(k|Y||B|\) for common alphabets.
  [Golowich, Theorem 1.2](https://arxiv.org/pdf/2609.07136#page=2)
  gives a separate ETH lower bound for two players in a specified
  vanishing-accuracy range. Section 3 uses constant accuracy only.

The checks covered the linked AIM versions and searches on free games,
multiple Merlins, non-signaling extensions, total correlation,
Sherali–Adams rounding, dense CSPs and hardness with small question
sets. They do not establish priority. These conclusions do not rely on
the proposed width lemma in the sampling draft.

## Reproducing the finite check

Base `5311ca5`, root lock, CPython 3.12.16, no external data or split.
The first line of output is `5/6`. The next two give the seed length,
number of equally weighted contexts, product payoff and KL in bits,
`0 12 1/4 2` and `1 288 2/3 2/3`. The likelihood ratios here are
exact powers of two.

~~~bash
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 uv run --locked --offline python -B - <<'PY'
from collections import Counter
from fractions import Fraction as F
from itertools import product
bits = range(2)
words = list(product(bits, repeat=3))
questions = list(product(range(3), bits, bits))
def ok(x,z,a,s,b):
    return a[1] == s and a[0] == b[x] and sum(b)%2 == z
def score(f,g,h):
    return sum(ok(x,z,f[x],g[y],h[z]) for x,y,z in questions)
strategies = product(product(list(product(bits,bits)),repeat=3),
                     product(bits,repeat=2),product(words,repeat=2))
print(F(max(score(*t) for t in strategies),len(questions)))
for j in [0,1]:
    scores, gaps = [], []
    for x,y,z in questions:
        for c in product(*(range(3),bits,bits,bits)[:4*j]):
            law = [((b[x],s),s,b) for b,s in product(words,bits)
                   if sum(b)%2 == z and (not j or (b[c[0]],s) == c[2:])]
            assert all(ok(x,z,*t) for t in law)
            n = len(law)
            r,g,h = [Counter(row) for row in zip(*law)]
            scores.append(F(sum(r[a]*g[s]*h[b] for a,s,b in product(r,g,h)
                                if ok(x,z,a,s,b)),n**3))
            ratios = {F(n*n,r[a]*g[s]*h[b]) for a,s,b in law}
            assert ratios in ({1},{2},{4})
            gaps.append({1:0,2:1,4:2}[ratios.pop()])
    print(j,len(scores),sum(scores)/len(scores),F(sum(gaps),len(gaps)))
PY
~~~
