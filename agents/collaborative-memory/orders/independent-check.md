# Independent replay

I wrote [independent.py](independent.py) using the [protocol](protocol.md) at
`9df4f9e` before inspecting the main implementation, the source archive, split
files or any real results. The default invocation exercises synthetic inputs.

```sh
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 uv run --locked --offline python \
  agents/collaborative-memory/orders/independent.py
```

Only after the primary study has opened E, append
`--released-archive /path/to/sushi3-2016.zip` for a retrospective replay. This
reads the digest-checked order member, uses the protocol's permutation of body
positions and keeps all rows and policies in memory. Standard output is aggregate JSON.

## What the check covers

The six-item estimator uses the binary Gram on each six-subset. It removes affine
dependencies by SVD, whitens at the uniform law and applies damped Newton steps
to fit the 720 probabilities. For ME3 the free direction preserving the six
moments is the product of the three signs. Bisection equates the products of
the four probabilities in each parity class. The script also recovers the
empirical law from the public moments and the count for 111.

Each decision fingerprint hashes 37,800 unsigned bytes in C order. The axes
are the 3,150 matchings in protocol order, the three targets in sorted edge
order, and the two observed signs in remaining edge order (00, 01, 10, 11).
One means choosing the smaller identifier. Each list fingerprint hashes a
3,150-byte membership mask in the same matching order. Both use SHA-256.
Paired differences use respondent totals. Counts of helped and harmed requests
and people exclude charges. The sixth comparison deducts any charge from the
mean and both interval endpoints.

## Synthetic verification on 19 December 2026

The command above passed with the locked root environment. It checked the
order parser, direct conditional voting over 9,450 queries on a small synthetic
sample, exponential-family recovery, concentrated synthetic rankings, tie
ordering, the point gate at 472 and 473 extra hits, and agreement between the
two ways of summing list gains. On the generated 5,000-row fixture with seed
88237 the largest moment residuals were 1.28e−13 for ME6, 3.33e−16 for ME3 and
1.08e−13 for refreshed ME6. These are numerical checks on synthetic data only.

## Released replay on 19 December 2026

I replayed the original independent program at `e017ffb` after the evaluation
split was opened. I then reviewed the main code and the saved records from
[selection](select.json) at `bb2b294`, [acquisition](gate.json) at `da53ec5`
and [evaluation](test.json) at `c47b365`. These commits record the intended
ordering. External blinding cannot be established from this history.

From the repository root I used the same environment as above.

```sh
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
uv run --locked --offline python agents/collaborative-memory/orders/independent.py \
  --released-archive artifacts/collaborative-memory/orders/sushi3-2016.zip
uv run --locked --offline python agents/collaborative-memory/orders/cross.py --released
```

The archive digest matched the [protocol](protocol.md). The 12 policy
fingerprints, five list masks and all evaluation hit totals agreed exactly.
The six primary contrasts agreed on changed cells, helpful and harmful requests
and people gaining or losing hits. Their estimates, paired standard errors and
interval endpoints agreed within 1e−11 hits per 1,000. The same check passed
for all five fitted list forecasts and G and E list gains, and for the E
hindsight value of +0.22804 per 1,000. I also checked G gain standard errors,
the controls against ME6, the cost arithmetic, and T and S list totals.
The independent moment residuals were at most 8.27e−14 for ME6, 2.78e−16
for ME3 and 6.76e−14 for refreshed ME6.

**One fingerprint differed across solvers.** Recomputing the main fitted scores
reproduced the saved `fitted_score_digest_1e12`. The independent implementation
used a binary Gram and SVD where the main one used signed moments and an
eigendecomposition. Both used damped Newton updates. The largest absolute
difference across 3,150 fitted values was 4.61e−14 or less. Two values rounded
differently at the twelfth decimal by one unit each. All 3,150 positions in the
stable sorted order agreed. The 2,487 matchings with no possible change shared
the intercept score at the selection boundary. The nearest distinct score was
more than 6.60e−6 away. The tie rule selected the same 174 inactive entries.

I found no outcome-changing departure from the protocol. I checked the split
and fit inputs, the uniform pseudo-ranking on overlapping comparisons, the
use of only the public Gram for both entropy fits, the list cutoff, and the
per-respondent aggregation. The implementations differ at the literal threshold
of −1e−10 for a signed joint mass, where the main one predicts positive. All
observed actions agreed. Both gates declined at both prices. The cautious
statistic was 0.25418 at the stated charge and 0.62274 at zero versus the
threshold of 20. Consequently comparison 6 evaluates the unchanged ME6 against
the refit. Its interval includes both gains and losses. It cannot establish
equivalence, or a general advantage of gating over refitting.

Comparison 1 concerns the empirical conditional vote on this training sample.
It provides evidence of a loss against ME6 for that vote. A learner with all
training rankings can itself compute ME6, so the result cannot show that access
to rankings is intrinsically harmful. Comparison 2 leaves the gain from ME6
over ME3 unresolved. The intervals condition on training, selection and gate
outcomes. They do not measure variation across refits or across survey sources.

## Why primary comparisons 3, 4 and 5 agree

On E, projected calibration lost 600 hits relative to ME6 across 18,900,000
requests. Frequency lost 2,096 and training lost 1,794. Thus projected won
1,496 and 1,194 hits against those lists. The three simultaneous intervals
in [test.json](test.json) answer different questions.

| Primary contrast | Net hits per 1,000 before price | Approximate simultaneous 95% interval |
| --- | ---: | ---: |
| 3 · Projected minus ME6 | −0.03175 | [−0.08662, +0.02313] |
| 4 · Projected minus frequency | +0.07915 | [+0.00349, +0.15482] |
| 5 · Projected minus training | +0.06317 | [+0.00639, +0.11996] |

Under the independent-respondent interpretation and conditional on the fitted
policies, the intervals support a relative advantage over both named lists.
The projected gain over ME6 remains uncertain and its upper endpoint lies below
the 0.1 charge. Comparisons 4 and 5 control the number of entries. They leave
the number of changed recommendations free to vary.

### Exploratory diagnosis after seeing E

An active matching changes at least one of its 12 decisions. Of 315 entries,
projected had 141 active, compared with 315 each for frequency and training.
The lists changed 57,836, 185,410 and 136,576 requests respectively. The
following partition uses active matchings. Each row reports the change from
ME6 on just that subset. Common contributions cancel in the pairwise contrast.

| Comparator | Active subset | Matchings | Changed E requests | Net E hits |
| --- | --- | ---: | ---: | ---: |
| Frequency | Shared | 78 | 46,943 | −367 |
| Frequency | Projected only | 63 | 10,893 | −233 |
| Frequency | Frequency only | 237 | 138,467 | −1,729 |
| Training | Shared | 137 | 56,257 | −535 |
| Training | Projected only | 4 | 1,579 | −65 |
| Training | Training only | 178 | 80,319 | −1,259 |

In each contrast projected avoided a larger loss on the other list's exclusive
entries. Its own exclusive changes also lost hits, even at a higher loss rate
per changed request. This rules out an explanation based on a positive net
return from the newly selected entries on this file.

To check the effect of changing fewer recommendations, keep each comparator's
list and follow it with probability $p$, falling back to ME6 otherwise. Set
$p$ to projected's count of changed requests on **T** divided by that
comparator's count on T. This matches the expected T change count and uses
no E outcomes in the probability. I chose this diagnostic after seeing E.
For each E respondent I evaluated the exact expected difference
$D_{\mathrm{projected}}-pD_{\mathrm{comparator}}$ with both gains relative to
ME6, averaging over the hypothetical randomization. The expected E change
counts were 58,203 and 58,151, close to projected's 57,836.

| Comparator | T ratio | Remaining projected advantage per 1,000 | Paired SE |
| --- | ---: | ---: | ---: |
| Frequency | 58,166 / 185,292 | +0.00307 | 0.01585 |
| Training | 58,166 / 136,611 | +0.00867 | 0.01339 |

Under this particular comparison, reducing how often the other lists intervene
removes about 96% and 86% of their deficits. The small residuals do not establish
that projected identifies better corrections at equal exposure. They also
cannot prove that change frequency explains the entire advantage. This is a
diagnostic on fixed policies, outside the six confirmatory contrasts. The
hindsight bound uses E to choose the list and carries no prospective guarantee.

<details>
<summary>Reproduce the numerical discrepancy and exploratory tables</summary>

Run from the root with the exports above. The script prints aggregate checks only.

```sh
uv run --locked --offline python - <<'PY'
import hashlib, json, sys
from pathlib import Path
import numpy as np
root = Path('agents/collaborative-memory/orders')
sys.path.insert(0, str(root))
import study as main, independent as alt

read = alt.archive_reader(main.ROOT / 'sushi3-2016.zip')
T, S, E = [alt.summarize(read(k)) for k in 'TSE']
gram, counts, _ = T
me6 = alt.SixItemModel().fit(gram, 2000)[0]
zero, me3, _ = alt.public_models(gram, 2000)
a = dict(full=alt.predict(counts / 2000), me6=alt.predict(me6))
_, pred, _, change = alt.choose(a, counts/2000, me6, me3, zero, S[1]/500)
x = main.cohort('T')
pol, law, _ = main.fit(x)
weight = (pol['full'] - pol['me6']) // 2
freq, train = main.empirical(x)
X = np.column_stack([np.ones(main.NB), abs(weight).mean(axis=(1,2)),
    main.expected(abs(weight), freq), main.expected(weight, train),
    *[main.expected(weight, law[k]) for k in ('me6', 'me3', 'zero')]])
sel = json.loads((root / 'select.json').read_text())
score = X @ [sel['coefficients'][k] for k in
             ('constant','changed','frequency','training','me6','me3','zero')]
assert hashlib.sha256(np.rint(1e12 * score).astype('<i8').tobytes()).hexdigest() == sel['fitted_score_digest_1e12']
print(abs(score-pred).max(), sum(score.round(12) != pred.round(12)))
assert np.array_equal(*[np.argsort(-z.round(12), kind='stable') for z in (score,pred)])
def active(k):
    return (a[k] != a['me6']).any(axis=(1,2))
def count(mask, split):
    return int(np.sum(abs(change[mask]) * split[1][mask,None,:]))
def delta(k):
    return alt.hits(a[k], E[2]) - alt.hits(a['me6'], E[2])
P = active('projected')
print('T projected changes', count(P, T))
for name in ('frequency','training'):
    B = active(name)
    for mask in (P & B, P & ~B, B & ~P):
        print(name, mask.sum(), count(mask,E), int(np.sum(change[mask] * E[1][mask,None,:])))
    p = count(P,T) / count(B,T)
    d = (delta('projected') - p * delta(name)) * 1000 / alt.QUERIES
    print(name, count(B,T), p, d.mean(), d.std(ddof=1)/np.sqrt(len(d)))
PY
```

</details>
