# Prospective transfer to complete food preference rankings

19 December 2026 · [Collaborative memory investigation](../README.md) · Confirmatory design within this session

## Question and commitments

Can a compact list of training interactions improve recommendations for new respondents after retaining all pairwise agreements among elementary comparisons? Can the system recognize useful blocks before it sees the target answers? Is this worth doing compared to spending the same additional respondents on updating the model?

The [Jester decision reversal](../aggregation/panel-results.md) and [later refitting check](../aggregation/transfer-results.md) motivate the design. The [archive estimates](../partition/plan.md) concern fixed files. Here the action is scored on different people. I chose the source for its complete rankings of the same ten alternatives. Thus a pair of observed answers can be evaluated against both actions for a third comparison. This remains an offline stated-preference task. It gives no estimate of effects of displaying particular items or of economic deployment costs.

I checked the author's documentation and the downloaded archive directory, digest and English readme before specifying this experiment. The response lines have not been decoded or examined for this investigation. A public archive cannot be externally blinded. Record the protocol locally, implement and test on synthetic rankings, and record the implementation before decoding the training and selection rows. Keep the evaluation order below. Log technical corrections and deviations.

## Source and sampling

Use [Toshihiro Kamishima's SUSHI preference data](https://www.kamishima.net/sushi/) and acknowledge [Nantonac Collaborative Filtering, KDD 2003](https://www.kamishima.net/archive/2003-p-kdd.pdf). Only member sushi3-2016/sushi3a.5000.10.order of [sushi3-2016.zip](https://www.kamishima.net/asset/sushi3-2016.zip), SHA-256 4f8bbf3acd6f796cb3d0add6c73c394664982c57d3b48e75e92014e5278558a8. The order-file format says the first listed item is preferred. Confirm a header 10 1, body records 0 10 and permutations of 0 through 9. Do not use personal attributes or other response files. Use for research only. Do not redistribute the rankings or any profile-level outputs. Keep all intermediate policies and per-person quantities outside Git.

Freeze a NumPy default_rng(461903) permutation of the 5,000 zero-based body positions. By position in that permutation:

- T, training, first 2,000. Fit the policies.
- S, calibration, next 500. Estimate the value of storing each candidate correction.
- G, gate, next 500. Evaluate the proposed list and decide whether to buy it. Also permit direct updates on all T,S,G.
- E, evaluation, last 2,000. Open after locking the proposed decision and all comparison policies. No respondent crosses roles. Use every row, including coincident rankings.

Draw three disjoint unordered pairs of alternatives. All 210 six-subsets and all 15 perfect matchings per subset are equally likely. Each of the three pairs in a matching is equally likely to be the target. Reveal the respondent's preference on the other two pairs. A positive sign means preference for the smaller item identifier. The recommendation predicts which of the target pair is preferred. For each respondent average all 9,450 queries, including queries on which the two rules agree. There are 37,800 possible signed input cells. This is a uniform hypothetical question process, independent of the profile.

## Information and baselines

The public archive gives exact single and pair counts on all 45 comparison signs. It counts agreements between two comparisons on the same person. This is a different use of the word pair from counting how often one food defeats another. Encode as the upper triangle of a binary Gram including its diagonal. Store T's table unchanged unless a baseline explicitly refreshes it.

For every six-subset, fit a distribution of rankings on its 720 permutations by maximum entropy under all within-subset comparison singles and pairs from T, smoothed by adding one uniformly distributed pseudo-ranking. Call its decision **ME6**. Use only public statistics. Fit an unconstrained three-sign maximum-entropy law separately on each matching, with the same pseudocount uniformly on its eight sign patterns, as **ME3**. This narrower fit ignores the other twelve comparisons between the six foods. Verify fitted moments to absolute error below $10^{-6}$. If numerical accuracy fails, fix the solver before using the next split and preserve the predefined objective.

**Full** uses T's empirical choice conditional on the observed comparisons. The same uniform pseudocount makes no difference to its sign. Three comparison signs have seven nonconstant product moments, of which only the last is missing from the public table. Giving the full positive triple count per matching therefore suffices to reproduce all three directions of prediction in that matching, for either sign of both observations. Ties predict the smaller identifier, ignoring numerical errors below $10^{-10}$ in the signed joint mass.

Additional controls are (i) T's winner of each target pair ignoring the answers, (ii) a linear signed joint-mass score that sets the triple product moment to zero after incorporating T's observed first and second moments, (iii) the empirical rule and ME6 directly refitted on all 3,000 T,S,G rows. The last two spend the extra respondents on learning the answers directly. They also require an updated archive and can change the recommendation everywhere.

## Selective storage

Keep T's ME6 as fallback. A supplement at a matching switches all its changed cells to T's Full rule. A list holds exactly 315 of the 3,150 matchings. A supplement needs one exact count 111 per chosen matching. The code for arbitrary matching identities is an enumeration index costing ceil(log₂ choose(3150,315)) bits, plus 315 ceil(log₂(2001)) count bits. The list can include irrelevant matches. A fixed charge for authorizing this whole list is 0.0001 expected hits per request (0.1 per 1,000). This is a sensitivity scale near the previous small gains, not a market price. Keep the public table's cost and the cost of preserving all training rankings visible. The comparison is for this encoding. If one only wants a fixed response map, the whole map can be sent in 37,800 bits.

For matching i write $d_i$ for Full's hit indicator minus ME6's, averaged over its three choices of target for one respondent. All list values are contributions to the overall mean, including the matching probability 1/3150. Compute the following lists at the same cardinality. Resolve equal scores by lexicographic order of the six-subset and the sorted list of sorted pairs.

- **Frequency** ranks by T's fraction of changed contexts encountered by a person, averaging all three targets.
- **Training** ranks by T's mean $d_i$.
- **Raw calibration** ranks by S's mean $d_i$.
- **Projected calibration** (primary) regresses the 3,150 S means on a training-only feature matrix, by unweighted least squares using the minimum-norm solution, relative singular-value cutoff $10^{-10}$. Columns are a constant, fraction of the 12 cells changed, frequency above, training gain above, expected $d_i$ under the matching marginal of ME6, expected $d_i$ under ME3, and the expected $d_i$ using the zero-triple score masses. Fit only to the S means. Rank by fitted values. The pooling is a choice of a simple forecaster. No independence across matching scores is assumed.
- **Public order** uses an independent random order from default_rng(461911). Its identities need no description.

Rank list scores after rounding to 12 decimals. The main list correction identities and forecast are locked before opening G. T's choices are fixed once learned. No tuning based on G or E.

## Acquisition, independent forecast and scoring

On G measure the average incremental reward for the fixed projected list. The **point gate** buys if that mean strictly exceeds the charge. The **cautious gate** uses a one-sided level .05 test. Let $D$ be the per-person gain of that fixed list and $u$ its deterministic maximum absolute value, the number of matching-target pairs at which a change is possible divided by 9,450. At cost c test with the mean over factors $b\in\{.125,.25,.5,.75,1\}$ of the products over people in G of $1+b(D-c)/(u+c)$. Buy if that mean is at least 20. Under independent G draws with expected gain at most c, these products are nonnegative and have expectation at most one, so the false-buy probability is at most .05. The guarantee assumes a population expectation; it does not concern a specific finite complement. Separately report what happens at zero price descriptively, skipping when $u=0$. Neither gate sees any evaluation answer before its decision. Freeze both outcomes before opening E.

The following six primary paired comparisons on E are in hits per 1,000 uniform requests. Report differences of the respondent means, their paired standard errors and approximate simultaneous 95% normal intervals with Bonferroni across six, conditional on all fitted policies and an independent-respondent interpretation. If the policies are identical for every possible input the difference is identically zero. If observed differences have zero variance but the policies differ, use a two-sided bounded-variable Hoeffding radius. Keep the exact file averages separate from inference.

1. Full minus ME6.
2. ME6 minus ME3.
3. Projected calibration list minus ME6, before list charge.
4. Projected calibration list minus frequency list.
5. Projected calibration list minus training list.
6. Cautious gate net of any charge minus refreshed ME6.

Also report the other specified controls, G forecasts vs E, action-change counts, paired benefits/harms, and a diagnostic hindsight bound for the best 315 corrections from the same T menu on E. The latter is an upper bound on this file, with no inferential or prospective interpretation. Raw score differences at the level of one request involve the same underlying ranking, so no item-level independence assumption is valid. A positive answer would concern the tested policy and costs, not the necessity of access to full rows under all possible aggregate algorithms. Regardless of the result, report failures and the cost of estimation itself.
