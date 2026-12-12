# Does less context change the cost of erasing a negative pair?

2026-12-12. This is a new mechanism experiment prompted by the observed Foursquare–Brightkite difference. The old cohorts remain open. We have already examined the Foursquare random-mask and Brightkite outcomes, the exploratory support substitutions, and the counts of unused users by length. We have not drawn any of the new cohorts. A reviewer challenged a bare comparison of intact versus fragmented rows and proposed the expected-Gram control and an explicit support step. These are now part of the design. This experiment can distinguish two interventions on one platform. It cannot establish the origin of a difference between two platforms.

## Population and interventions

Use the fixed Foursquare catalog. Exclude every dictionary user and all original training, development, random-mask, chronological and suffix users by identity. With fresh permutations within training length k, seed 116801+k, draw the following new numbers of 18 through 29 item users.

| Length | 18 | 19 | 20 | 21 | 22 | 23 | 24 | 25 | 26 | 27 | 28 | 29 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| First fit | 2 | 21 | 2035 | 1900 | 1622 | 1566 | 1335 | 1205 | 1171 | 1025 | 939 | 889 |
| Available | 4107 | 3966 | 1731 | 1823 | 2007 | 1817 | 1949 | 2013 | 1801 | 1834 | 1793 | 1705 |
| Second fit | 4 | 221 | 1731 | 1823 | 1812 | 1566 | 1335 | 1205 | 1171 | 1025 | 939 | 878 |

An integer allocation replaces 392 length slots. It minimizes the sum of absolute differences subject to availability and equality of the three sums with weights 1, k and k(k−1). The totals of 13,710 users, 325,096 edges and 7,493,226 ordered co-visits match exactly. The row histogram, item identities per user and item degrees can change.

Permute these new training users with seed 116842. Form six disjoint fits on blocks of 2,285 people each. Each block has three treatments.

1. **Intact.** Keep each user's training history in one row.
2. **Fragmented.** Permute each row's observed items with a single generator seeded 116860+block (blocks numbered 1 to 6). Split it into six nearly equal nonempty rows, larger pieces first. This keeps the exact labeled item degrees, distinct-item coverage, total interactions, and item order. It changes the number of rows, co-occurrences and effective regularization. The six pieces are not new people.
3. **Expected Gram.** For a row of length $l=6q+r$, the probability of a given pair staying together is $p_l=[6q(q-1)+2rq]/[l(l-1)]$. Fit once on the matrix with the original diagonal and off-diagonal counts $\sum_u p_{l_u}\operatorname{off}(x_u^\top x_u)$. Every original common pair remains present. This matches the expected strength of each off-diagonal count, not a realized zero pattern or an expectation of the inverse. Fragmented minus expected combines variability, sparsification and the effects of nonlinear inversion and pruning.

The unused 10–16 length band contains 34,895 users. Permute with seed 116901. Use 1,024 for screening, 2,048 more for development adjudication and the next 12,000 for a separate test. Keep the remainder unused unless the pre-test precision check below requires more. Use seeds 116911, 116912 and 116913 respectively. Choose a random ordered sequence of six distinct visits for each user. Compare scoring these six with the mean of scoring its three disjoint pairs separately. Exclude the **same six** from the catalog in all four rankings and use exactly the same remaining targets. This is a controlled change in available information with identical candidate eligibility. It does not model a live service which knows only two visited places. All six can be cold and every user remains in the denominator.

## Scores

Use the same exact 256-ridge EASE and 1% full-catalog magnitude rule throughout. In each block use the scores $hP+hX$ for X in M (empirical negative magnitude), S (mean magnitude restricted to actual negative positions), C (mean outside positive positions applied there), G (that same mean broadcast everywhere), and $M+G-C$. Include hP alone. Compute S, C and G with source-degree weights, always excluding the target. The cluster labels for the controlled comparison come only from the **original**, independent training graph. Combine its 64 visit labels with each block's item degree octave and apply the same small-group backoff. The original fit's cold label is an extra cluster. Since block item degrees agree across treatments, these codes are identical within a block.

Dropping the original empirical and degree priors here keeps the common background from changing with the treatment except for P itself. For intact and fragmented graphs, also recompute visit clusters on each fit and report the corresponding G; test at the original slopes after matching the number of retained positive and negative entries separately to the smaller count in that block across the three treatments. Retain the strongest entries, breaking cutoff ties by row-major catalog order in this count sensitivity. Give M and G their own slopes on hP with the same positive/negative grid and nominee procedure as the other supplementary checks. Use the appropriate history size for calibration, averaging the three short outcomes first. Include unit slopes and zero explicitly. Keep the unit-slope results.

For both complete 13,710-person fits apply the previously selected coefficients a=−1.5, c=2.5, b=1 with fit-specific κ and D, own trained visit groups and the full background. Refit D on the new graph with four independent degree-only starts at length 128 using namespace 302. Use the original fit's stored D unchanged. Compare with the pure unit scores as well. Include the original fitted α=0.5, target penalty 0.1875 walk, centered hard 64 and static prefix 4 with original coefficients as transfer diagnostics only. The new experiment does not tune these graph methods.

## Decision and uncertainty

Let Δ(t,k) be the broadcast minus full empirical score **in per-user NDCG@100**, averaged equally over six fixed fitted blocks, then over users. Define I, R and A as intact, fragmented and expected treatments, respectively. Short k=2 denotes the average of the three two-item queries. Use simultaneous two-sided Bonferroni 95% paired t intervals on these sixteen contrasts.

1–4. Δ(I,6), Δ(I,2), Δ(R,6), Δ(R,2).

5–8. The query effect Δ(I,2)−Δ(I,6), the training effect Δ(R,6)−Δ(I,6), the interaction [Δ(R,2)−Δ(I,2)]−[Δ(R,6)−Δ(I,6)] and the combined change Δ(R,2)−Δ(I,6). An interaction alone does not show a reversal. A reversal requires supported opposite signs at the two ends.

9–12. At k=6 and then k=2, Δ(A,k)−Δ(I,k) and Δ(R,k)−Δ(A,k).

13–16. Broadcast minus full at the original background recipe, original complete fit k=6 then 2 and new complete fit k=6 then 2.

Report each block and leave-one-block-out results. The intervals condition on the six fits. Repeated evaluation of a profile, query or mask never increases the sample size. Use ±0.001 for a small-effect interval, and 0.002 as a material point difference. Report outcomes relative to P, the signed support steps and changes in support size, including implicit singleton recovery. These contextual comparisons are descriptive.

Before opening the test, verify margins, target coverage, activation, and stability of the proposed endpoints on development rows. Estimate $2.8s/\sqrt{12000}$ for the interaction with paired user standard deviation s. If larger than 0.002 use up to the remaining reserved users based on this calculation and record the change before opening. If more than half of a condition's queries have no positive scores or M and G both change fewer than 1% of lists in all six blocks, preserve the test and diagnose the issue first. If the intact subset result departs by at least 0.002 from the full-size result for the same pure formula on both masks, check the change with fixed original codes and separately attribute fit size before extrapolating. No criterion depends on obtaining the desired direction. Preserve a null or opposite result.
