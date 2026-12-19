# Independent check of the post-evaluation ranking exchanges

19 December 2026 · [Protocol](protocol.md) · [Original results](test.json)

## What was fixed

The original evaluation file E contains 2,000 rankings. Each contributes
9,450 equally weighted queries. I used the digest-checked archive, order
member and seed 461903 split from the protocol. I rebuilt the two policies
with [independent.py](independent.py) at `e017ffb`. T determines ME6 and the
empirical corrections. S selects the projected list. The resulting list mask
and both decision tables matched the fingerprints recorded in
[select.json](select.json) and [gate.json](gate.json) before E was opened.

[verify_trades.py](verify_trades.py) gives copies of those policies and the E
comparison signs to [trades.py](trades.py) to generate an alternative file
in memory. The candidate generator is shared. The following checks use the
returned comparisons, independently of the solver's objective or its reported
constraints.

1. Build a complete directed tournament for each row. Require the ten defeat
   counts to be a permutation of 0 through 9. Sort by those counts and
   regenerate all 45 signs from the resulting order. Reject any mismatch.
2. Group identical orders and retain positive integer multiplicities summing
   to 2,000. Recompute the 1,035 upper-triangular binary Gram entries including
   the diagonal, using integer arithmetic. Also count all 37,800 signed query
   contexts. For the position-constrained search check all 100 item-by-rank
   totals.
3. Count the eight sign patterns in every matching. Split each context into
   its two possible answers and sum the counts for the item chosen by each
   policy. Independently accumulate the projected gain by distinct ranking
   and weight by multiplicity to verify the total and the product statistic.
4. For a pass in which each moved edge occurs once, the changed signs at that
   edge identify the affected rows. Replay every step in order, checking
   adjacency, the number of swaps, balance against the other 44 comparisons
   and exact agreement with the final orders. For repeated moved edges the
   program reports that this additional path check was unavailable.

All calculations use the locked root Python environment. Run from the
repository root on a single allowed CPU. The commands print aggregates only.

```sh
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
taskset --cpu-list 0 uv run --locked --offline python agents/collaborative-memory/orders/verify_trades.py \
  --mode direct-score --nodes 32 --trials 45 --direction 1
taskset --cpu-list 0 uv run --locked --offline python agents/collaborative-memory/orders/verify_trades.py \
  --mode direct-score-position --nodes 48 --trials 45 --direction 1
taskset --cpu-list 0 uv run --locked --offline python agents/collaborative-memory/orders/verify_trades.py \
  --mode direct-score-position --nodes 48 --trials 45 --direction -1
```

The candidate generator had SHA-256
`1a0b1815fee3c4cfc160b48f47fffdb5b7f35605fd6eaf549932d71d16991761`.
The independent verifier had SHA-256
`3055e53359955989bab7ad0d45c657b4329cadb8c8ba2b80f187a375be3ed98b`.
Each run checks the input archive digest and the policy fingerprints.
A different integer solver version may propose other candidates. The recount
checks feasibility and scores. There is no claim of optimality.

## Original and constructed files

The charge for 18,900,000 queries is 1,890 hits. Here the product statistic
applies the cautious formula to the 2,000 evaluation rankings as a diagnostic.
The original G acquisition decision remains fixed. Both registered gates
declined on G.

The initial `direct-score` run with 32 nodes and 24 trials yielded 1,941
distinct orders in 2,000 rows and +2,412 hits. My preliminary check rebuilt
the policies and counted both hit totals and the full Gram directly. It
confirmed a crossing of the price threshold. The product statistic was only
1.89089, below 20. The full checks below use the 45-trial commands.

All three 45-trial paths passed the stepwise adjacency and balance checks.
Every row is a legal strict order. Counting multiplicity, each file has
2,000 rows and the same 1,035 Gram entries, 37,800 context frequencies and
12,671,476 ME6 hits as E. The projected policy changes 57,836 recommendations
in each file. The 45 separate ME6 hit totals by target vary. Only the two
position-constrained candidates preserve all 100 item-by-rank totals.

| File | Distinct orders | Steps | Adjacent swaps | Projected hits | Gain before charge | Product statistic |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Original E | 1,981 | 0 | 0 | 12,670,876 | −600 | 0.0328463 |
| Score fixed, upward | 1,912 | 16 | 3,318 | 12,675,032 | +3,556 | 408.21963 |
| Score and positions fixed, upward | 1,909 | 22 | 4,322 | 12,676,282 | +4,806 | 597,292.509 |
| Score and positions fixed, downward | 1,916 | 23 | 4,530 | 12,664,558 | −6,918 | 0.00023948 |

These are different multisets, even after disregarding row order. For example,
the number of matchings whose 111 count changed from E was 2,145, 2,583
and 2,633 in table order. All three searches began independently from E.

## What identical summaries can establish

Fix the two policies and allow the evaluator to see the file size, every
comparison single and positive conjunction count, all food-by-rank totals
and the total ME6 hits. The two position-constrained files give identical
answers to all these queries. Even all 37,800 context counts coincide because
the observed signs in each query form a pair. These summaries leave the
projected list's empirical value undetermined.

The following bounds compare just these two feasible files. They apply to any
rule restricted to the shared information. They are exact for this pair and
lower bounds if other feasible files are allowed. All totals are in hits.

* **Estimation.** The same estimate must cover −6,918 and +4,806. The triangle
  inequality gives a worst-case absolute error of at least
  $(4{,}806+6{,}918)/2=5{,}862$, or 0.310159 per 1,000. A midpoint estimate
  attains it for the pair. Taking expectations gives the same lower bound
  for randomized estimates under expected absolute error.
* **Deterministic purchase.** Subtracting 1,890 yields net gains of −8,808
  and +2,916. Compared with choosing the better of ME6 and this specific
  paid list after seeing the whole file, buying loses 8,808 on the low file.
  Declining loses 2,916 on the high file. The smaller worst-case regret is
  2,916, or 0.154286 per 1,000.
* **Randomized purchase.** For a shared purchase probability $q$ the two
  expected regrets are $8{,}808q$ and $2{,}916(1-q)$. Their maximum is
  minimized at $q=2{,}916/11{,}724$. The resulting worst-case expected
  regret is at least 2,190.7308 hits, about 0.115912 per 1,000. The file is
  chosen before the random draw. No distribution over files is assumed.

These are retrospective finite-file constructions. Searching on E intentionally
selects orders that alter the evaluation score. The alternative rankings have
no status as observed survey responses or independent population draws.
Consequently the displayed product statistics certify no false-buy probability.
The bounds depend on the stipulated information and action set. Extra summaries,
a known data-generating model or a different policy menu may change them.
They imply neither the prevalence of such differences in future surveys nor
the necessity of storing individual rankings.
