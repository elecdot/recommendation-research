# Does a second pass through the positive table remove the need for paired negatives?

2026-12-12. The Yelp development screen and adjudication gave 0.167770 for the 128-pivot score, 0.161298 for all pivots and 0.160952 for full M, under B+b(X−D). This also changes the coefficient of the degree reference as b varies. The Foursquare and Brightkite degree screens were known at design time. Between drafting the first eight comparisons and adding the centered family below we also saw the Brightkite development results of the original coupled B+b(X−D) arm, with b=16 at the edge. The Foursquare pivot screens and all external final rankings have yet to be inspected. This decision is separate from the earlier broadcast comparisons.

## What changes

Let s=hP use the positive part of the same pruned EASE fit. Select the T highest strictly positive elements of s, breaking ties by archive order, then compute v_T=TopT(s)P. Seen pivots are eligible before the second pass. Mask all observed inputs only in the final output. The same sparse table supplies both passes. For each fixed set of pivots the score is linear, but a different user can select a different path set. This is a candidate inference rule with roots in truncated walks and pseudo-relevance feedback. The claim to test is the value of query-specific intermediate selection and the remaining value of negative coefficients under that stronger scorer.

1. Fit the pure score s+λv_T without E or D. Include s alone, all pivots and T in 8, 16, 32, 64, 128, 256, 512, 1024. Give the same procedure to an independently tuned direct co-occurrence walk. Include a subtract-threshold truncation at the (T+1)th pivot score and a row-truncated first pass before aggregation. Compare unseen pivots only, uniform surviving weights and a deterministic, query-independent pivot list. Inspect coverage, actual passes, ranking stability, bytes and runtime.
2. For T=32,128 and all pivots, decouple the coefficient of the second pass from the degree penalty on the same frozen background. Compare the jointly calibrated score with and without access to actual pair-specific M. Show the fixed +1.75 addition and nonzero challengers when the selected coefficient is zero. Retain controls for pure degree adjustment, row-wise compression and the complete ridge grid. A stronger comparison may favor an inexpensive direct graph or a full negative table.
3. Freeze tuning and operating points, then evaluate in a new cohort. Use the last 16,789 Foursquare eligible users from the previously reserved suffix (seed 874501, positions 27,072 onward) with the original random input proportion and independent uniform mask seed 874514. This cohort is disjoint from all original fit, dictionary, screening, validation and both 12,000-person test cohorts. Its user hash is already recorded in the [split](results/fsq/split.json). It will be used only once, after the score definitions and competitors are fixed. Apply the selected versions as descriptive transfer checks on the previously registered chronology and Brightkite cohorts.

## Evaluation family

The new cohort's primary outcome is paired NDCG@100. Use simultaneous two-sided 95% t intervals over the following eight comparisons. The first five are a primary test of the pure positive 256-ridge two-pass rule with a development-chosen finite T and λ. Compare it to (1) the same P alone, (2) the calibrated all-pivots pure rule, (3) the independently tuned static first-pass truncation, (4) the best independent direct graph and (5) the independently tuned calibrated full EASE. Also compare (6) the pure finite-pivot rule to the corresponding dynamic direct graph, (7) the conditional value of adding M−D to the calibrated, degree-aware pivot winner, and (8) the selected degree-aware pivot winner against the original paired-negative winner at the same fixed P. For 7 and 8 the best T is nominated from 32,128 and all. For 7 first fix the winning non-pair score and screen δ separately. Include scores with the two background coefficients and the second pass re-estimated jointly with access to M as a sensitivity if feasible. Report +0.002 as a practical magnitude and 0.001 as the tolerated loss for a storage-based substitution. Measure total payload and single-user latency for the actual fused competitors. The fully independent protocol fixes the new treatment contrasts without relying on held-out rankings to nominate winners.

## Positive-table-only correction, decided before Foursquare propagation screening

An independent reviewer tried a one-vector background on the Yelp screen. Its fixed λ=6, ν=24 gave 0.17037 over the 3,072 development users. We will reproduce this and test it separately. Write π_i=d_i/Σd, g=πP, v=TopT(hP), and m=Σv. Apply

$$
s=hP+\lambda vP-\nu m g=(h+\lambda v-\nu m\pi)P.
$$

If pivot identities were drawn independently by π with these same weights, their expected second-pass score would be mg. The case λ=ν subtracts that expectation. Free coefficients also allow stronger or weaker popularity correction. This explanation is algebraic; the pivot draw is a diagnostic reference. Use only P and a single precomputed item vector in this rule. The same row table must serve both passes. P itself is derived from the signed fit and the global absolute cutoff.

Use a separate, explicitly labeled family for the T=128 **centered** candidate on the same suffix. To avoid inflated coverage, use the 95% Bonferroni quantile over **all eighteen** comparisons (the previous eight plus these ten) for joint claims. Retain the original unadjusted and first-family intervals for reference. The ten paired differences compare the fixed-T centered candidate with:

1. the same T=128, ν=0, λ tuned,
2. the single pass with a calibrated global vector (user scale is the mass of the entire first pass),
3. no pivot truncation with λ,ν calibrated,
4. a static per-source truncation with λ,ν calibrated,
5. a query-specific truncated **direct walk** with the same λ,ν search,
6. the strongest direct graph,
7. calibrated full EASE with its own ridge,
8. the strongest ordinary positive group mean with a calibrated candidate mean term,
9. a soft beam that subtracts the (T+1)th score before the second pass, with λ,ν calibrated,
10. the rule after adding a separately screened δ(hM−hD) on the same score (report this difference in the direction of adding M).

Report the selected finite T candidate, known-input exclusions, a matched-mass control and coarser alternatives as diagnostics. The first nine comparisons are centered minus competitor. A useful accuracy claim requires a positive interval against the strongest direct graph and tuned full EASE plus a point gain of at least 0.002. A storage or speed claim additionally requires the measured cost comparison with explicit operating points. If a cheaper alternative wins, bound its difference and qualify the algorithm conclusion. Keep the random-mask and chronology results in the earlier 12,000-user cohorts distinct from this decision.
