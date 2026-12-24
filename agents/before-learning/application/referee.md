# Independent audit of the reciprocal lookup experiment

25 December 2026 · [Frozen protocol](protocol.md) · [Findings](results.md) · [Validation](referee.py)

**Verdict.** Both archive contrasts survive independent computation and adversarial tie choices. The compelling result concerns measurement. A rule chosen before seeing the focal answers can change the probability of retrieving a mutually approved pair while every score based only on that person's two binary answers stays fixed in expectation. A direct search with the same first draw and at most **one** reverse lookup has a higher probability of confirming a match than the matched replacement. The data do not establish that the replacement increases later dates.

I reviewed the protocol, code and reported findings before this check. It is a second implementation on the same records. All additions to the [original comparisons](protocol.md) are exploratory. Results use participant-event means within groups, equal groups within a source and equal weights across sources unless stated otherwise. Differences are in percentage points (pp).

## What reproduced

[The validator](referee.py) reads complete logical CSV records by header, computes attendance connectivity from event overlaps and checks the original copies of each decision where available. It imports no study code. The primary denominator is 5,773 linked pairs in 37 events, yielding 871 participant-events. All had at least two candidates. No linked pair in the selected tables failed the decision checks.

* Mixmosa has 258 reserved registrations across 247 IDs, 1,974 directional swipes, 284 without a reverse and 845 paired dyads. The published interactions cover 844 of those pairs and 210 participant-events across 199 IDs. **48 registrations** are outside that roster. No registered ID spans development and reserved components.
* Columbia has 3,837 linked pairs and 474 participants after excluding ten directional rows missing a partner ID. Northwestern has 1,092 pairs and 187 participants. The wider nonquota Columbia sensitivity has 3,988 pairs and 523 participants.
* The choice functions receive only the candidate counts from dyads excluding the focal person in both directions. Sorting participant IDs facilitates alignment. The rules mix within identical types. The roster is taken as given. Nonresponse or publication selection might itself depend on interest.

For discovery I used [Karp's cycle mean characterization](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1977/ERL-m-77-47.pdf#page=3) with signs reversed and all starts allowed. After subtracting the maximum mean, longest-path labels give a nonnegative slack on each arc. The cycles of zero-slack arcs are exactly the maximizers. For replacement I reimplemented the frozen tie order using integer pair masses, node prices and Dijkstra searches. On all 871 problems, separate linear programs on **individual** arcs agreed within $10^{-9}$ on the model cycle mean and both forced-answer replacement objectives. The latter programs constrain first marginals and unordered pair probabilities directly. The validation also checks the four observed report probabilities, skew differences and zero row sums.

The primary cluster contrasts, alternative participant weighting, deletion ranges and levels of both primary pairs and the two direct product controls agree with the saved numbers within $10^{-10}$. This includes the wider Columbia analysis. The observed strict gains/losses reproduce at 153/32 and 373/181. I did not independently re-fit the learned variants or reproduce every secondary policy.

### What if the optimizer chose different ties?

I allowed an adversary to see each focal outcome and select among **all model-optimal choices symmetric within identical count types**. This bounds variation without offering such information to a deployable rule. A mixture of optimal cycles gives a weighted average of their contrasts. In the replacement problem an optimal reorientation can use only residual arcs of zero reduced cost. I fixed the other pairs and reoptimized the observed contrast on those arcs, separately for each forced answer. Uniform within-type mixing gives the observed coefficient $\bar X_s\bar Y_t-\bar Y_s\bar X_t$ between distinct types. The bounds include tied cycles of other lengths. The original frozen solver makes a single deterministic choice given counts.

| Source | Discovery, worst / frozen / best (pp) | Replacement, worst / frozen / best (pp) |
|---|---:|---:|
| Mixmosa | 4.769 / 4.793 / 4.894 | 0.390 / 0.477 / 0.590 |
| Columbia | 9.203 / 9.249 / 9.249 | 1.580 / 1.625 / 1.697 |
| Northwestern | 9.145 / 9.232 / 9.322 | 1.023 / 1.147 / 1.291 |
| Equal sources | 7.706 / 7.758 / 7.822 | 0.998 / 1.083 / 1.193 |

The realized contrast can change by more than $10^{-9}$ for 5 and 142 participant-events respectively. Even the lower endpoints retain 22 positive groups each. The upper endpoints give 22 and 23.

### Independence and missing information

The same four groups are negative on both comparisons. The tests concern frequencies of positive groups. Their unweighted estimand differs from the main equal-source mean. Under independent, potentially nonidentical group indicators, [Hoeffding's Theorem 5](https://repository.lib.ncsu.edu/bitstream/1840.4/2268/1/ISMS_1955_128.pdf#page=2) applied to $0\le S\le21$ gives the same worst tail as the protocol at the observed threshold. Monotonicity permits the boundary mean 13, giving $\Pr(\operatorname{Bin}(26,1/2)\ge22)=0.00026676$. The two-test Bonferroni value is 0.00053352.

Independence is a substantive assumption. For instance, give every group in a source the same fair binary sign, independently across sources. Each group still has a 50% chance of being positive. The two largest sources contain only 20 groups, so the probability of at least 22 positives becomes **1/8**. This example illustrates sensitivity to shared shocks. It does not estimate their degree. Participants sharing dyads are dependent. Permuting reverse labels within a person would additionally assume away candidate differences in propensity to say yes.

In the 16 Columbia waves, 179 linked directional rows have all nine ancillary fields blank (`attr`, `sinc`, `intel`, `fun`, `amb`, `shar`, `like`, `prob`, `met`). Their recorded decisions include 177 zeros and two ones. Removing the 117 affected dyads before recalculating all counts leaves 3,720 dyads, 474 participants and 12 positive nights on both contrasts, with gaps of +9.173 and +1.654 pp. Missing ancillary fields are an imperfect signal of missing decisions.

## A smaller audit and a stronger competing policy

Keep both focal queries. **Only check the reverse of a sole yes, skipping double yes.** No pair can succeed after double no. On double yes, the mass of each unordered pair is the same across matched arms because the forced-yes difference is skew. Any symmetric payoff on that pair cancels. Hence the change in the chance of verifying a sole yes equals the change in finding any mutual approval, for every fixed card table.

| Contrast | Sole yes verified, two arms | Mean reverse checks per arm | Full contrast (pp) |
|---|---:|---:|---:|
| Discovery | 17.622% → 25.380% | 0.452 | +7.758 |
| Replacement | 20.696% → 21.779% | 0.399 | +1.083 |

These are unconditional rates. This identifies the difference alone. Absolute success rates still require the missing double-yes contribution. Precision at a finite audit sample size requires separate analysis. If on double yes we instead check the larger $b$ first, mixing ties, and check the other only upon failure, the distribution of lookup counts still agrees across arms by the same symmetry.

To maximize **verified success** with two focal queries and at most one reverse check after them, use the protocol's smoothed estimates of approvals received ($a$) and given ($b$). Under the independent working model, after a first no at $i$ choose $j\ne i$ maximizing $a_j b_j$. After a first yes the value of checking $i$ is $b_i$. Asking about $j$ adds $a_j(b_j-b_i)_+$, since the larger $b$ among yeses gets the sole check. Maximize that increment. Keep the first product draw or optimize the first choice using the two conditional values weighted by $1-a_i$ and $a_i$. Mix ties within $10^{-12}$.

| Rule | Any mutual among queried | Verified success | Mean reverse checks |
|---|---:|---:|---:|
| Matched replacement, check until first success | 40.893% | 40.893% | 0.839 |
| Matched replacement, at most one check | 40.893% | 38.157% | 0.701 |
| Direct, same first draw, at most one check | 49.336% | 47.818% | 0.766 |
| Direct, optimized first, at most one check | 52.879% | 51.806% | 0.787 |

The same-first direct control confirms more matches at lower mean reverse cost than checking the replacement until success in all three source means. It changes the focal answer law. The reverse cost ordering is an average, with no per-person guarantee. The controls still require peer information.

## Are overlapping reference panels essential?

For each event split each part of its bipartite graph uniformly into halves, rounding the first size down. Use one half's dyads with the opposite part for the reference panel and the other half for evaluation. Reverse the halves, then repeat separately from the opposite part. These are **four separate batches**. Within a batch, no test dyad in either direction supplies any reference answer. Freeze the panel throughout. Across batches the same encounters are reused. Each participant-event is focal once per draw. Use the primary cluster and source weights.

I specified the seed and 32 draws before this post hoc replay. Monte Carlo standard errors (MC SE) are empirical standard deviations over draws divided by $\sqrt{32}$, conditional on the archive. Each policy is averaged exactly for a given partition.

| Source | Discovery pp (MC SE) | Replacement pp (MC SE) |
|---|---:|---:|
| Mixmosa | 3.755 (0.217) | 0.441 (0.041) |
| Columbia | 6.746 (0.200) | 1.288 (0.019) |
| Northwestern | 8.853 (0.280) | 1.158 (0.035) |
| Equal sources | 6.451 (0.116) | 0.962 (0.020) |

The same-first single-check rule confirms 45.066% (MC SE 0.166 pp), exceeding the replacement's full 39.682% (0.053 pp) in the combined result and in each source mean. Counting the relevant peer dyads each time costs 75.879 per focal evaluation. Charging all reference dyads once within each batch and dividing by its number of focal evaluations gives 11.620. Each reference dyad includes two answers. The latter figure depends on reuse. The experiment leaves shared recipient capacity and behavioral responses unresolved.

## Later contact, calculation fixed before computing the bound

This is an exploratory check motivated by outcome validity after the primary results were known. I inspected the follow-up field definitions, aggregate response codes and count consistency before specifying these bounds. The [Columbia key](https://sites.stat.columbia.edu/gelman/arm/examples/speed.dating/Speed%20Dating%20Data%20Key.doc) in “followup2/ Time3” describes a survey 3–4 weeks after participants received their matches. It asks if they had been on a date with any such match and how many of their matches they had dated. It does not name the partners.

Use the same 16 waves and cluster weights as the primary analysis. Keep the frozen policy probabilities and both queries. Ask about **retrieving a recorded mutual match with whom the focal participant would report having gone on a date by that follow-up**. There is no intervention on dating. For each focal participant consider a hypothetical subset $D$ of their linked mutual matches. Do not impute individual relationships or link reports across partners.

Use the codebook values 1 for yes and 2 for no, requiring agreement across the participant's rows. Assume the recorded matches are exactly the ones received only for the purpose of constraining this subset. In any wave with an unlinked row, leave all subsets admissible. In other waves, a yes with an integer count from 1 through the number of matches requires exactly that many. A yes with a blank count requires at least one if possible. A no with a blank or zero count requires none. Missing or unrecognized answers, conflicting information or impossible counts permit every subset. Also compute bounds with no follow-up constraints at all.

For each matched comparison, let $d_j$ be the change in the probability of selecting candidate $j$ second given the focal answers. The change in finding a member of $D$ on either query is $\sum_{j\in D} d_j$. The first-query law is unchanged, and both queries in $D$ imply a first yes, whose unordered pair mass is unchanged. For each admissible cardinality $k$, the extremes sum the $k$ smallest or largest $d_j$ over the linked mutual matches. Take extrema over admissible counts, then the protocol-weighted means. These are bounds allowing independent per-focal subsets, with no assertion that the extremes are jointly realizable if partners must agree. Report only aggregated counts and ranges. An interval straddling zero leaves the direction unresolved under these restrictions.

### Follow-up results

All 474 participants had internally consistent repeated fields. There were 85 ones, **245 blanks**, 144 zeros and no twos in `date_3`. The zero encoding disagrees with the negative code in the supplied key. It stays unrestricted. After the incomplete-wave and consistency rules, 65 participants have exact constraints from `numdat_3`, 15 require a nonempty subset and 394 remain unrestricted.

| Columbia, possible difference (pp) | Any subset | With follow-up restrictions |
|---|---:|---:|
| Discovery | −5.973 to +15.223 | −5.788 to +15.223 |
| Replacement | −2.367 to +3.992 | −2.152 to +3.831 |

These ranges concern historical self-reports. The bounds leave both signs possible under the per-focal relaxation. [Fisman et al., notes 20 and 24](https://business.columbia.edu/sites/default/files-efs/pubfiles/867/fisman%20iyengar.pdf#page=19) report that roughly half the matches in their analysis led to actual dates. That aggregate from a different analytic sample cannot identify which subset the policies would find.

## What the experiment adds

* [Yang et al., KDD 2024, §6.2.2 and Fig. 4](https://arxiv.org/pdf/2408.09748#page=8) is the closest evaluation precedent I found. They manually replace matched pairs to alter duplicate recommendations across sides while preserving conventional recall, precision and NDCG. The present contrast is selected before the focal answers are known and equalizes the law of ordered binary reports for **every** answer table. It measures a focal person's retrieval success. It cannot count distinct couples across the event.
* [Zhao et al., §4](https://www.biz.uiowa.edu/faculty/kangzhao/pub/IEEE_IS_2014.pdf#page=14) already show disagreement between initial-contact and reciprocal-contact performance and examine users with at least one reciprocal contact. [Vitale et al., §2](https://papers.neurips.cc/paper/8047-online-reciprocal-recommendation-with-theoretical-performance-guarantees.pdf#page=3) already optimize sequential discovery of mutual interest from fixed binary preferences. [Sekiya et al., “Dating Probability”](https://www.mdc.e.u-tokyo.ac.jp/wp/wp-content/uploads/2026/02/UTMD-124.pdf#page=10) describe at least one match as an operational objective alongside congestion-aware measures. None establishes that a live system deliberately discards all identities and reverse outcomes or needs to preserve the full focal answer law.
* [Eastwick et al., Table 1](https://web.mit.edu/ariely/www/MIT/Papers/SpeedDate.pdf#page=2) distinguish a person's general tendency to express and receive interest from reciprocity unique to a dyad. Their study of romantic desire motivates a skeptical interpretation. Candidate-level differences in those general tendencies can produce the present result without predicting individual chemistry. The working model makes that possible even with independent responses.

I would retain a measurement claim and the low-disclosure contrast. A practical recommender claim would need a reason to impose this exact constraint, evidence about how queries affect subsequent responses, a simultaneous burden model and verified downstream outcomes.

## Reproduction

Start at the repository root with [the pinned inputs](README.md) and the root lockfile. The primary code was frozen at `79eaf1c`, the archived aggregates at `87c6564`. The independent code in this note's commit uses CPython 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. It checks hashes for all CSV inputs and the Columbia key for follow-up. The panel run uses NumPy `default_rng(2026122501)`. No other sampling enters the audit. All outputs are aggregates.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
audit=agents/before-learning/application/referee.py
taskset --cpu-list 0 uv run --locked --offline python -W error "$audit"
taskset --cpu-list 1 uv run --locked --offline python -W error "$audit" --panels
taskset --cpu-list 1 uv run --locked --offline python -W error "$audit" --followup
~~~

During implementation the independent parser initially expected a text boolean for Mixmosa's numeric joint field. A panel graph check initially assumed every vertex was reachable in two hops. These checks stopped before the respective estimates. I corrected the field type and expanded the traversal to connectivity, retaining the split, seed and estimands. The post hoc work changes no primary output.
