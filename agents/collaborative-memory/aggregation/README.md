# What can a learner infer from a table of co-occurrences?

Part of the [collaborative memory investigation](../README.md). Started 2026-12-19.

## Question

Consider people whose choices agree on every pairwise probability but disagree about the best response to an item combination. Do the **sample** pair counts still tell the two populations apart? How does the answer change if additional items never used at prediction time are kept in the table? A model builder deciding how to aggregate past feedback could use the answer before any new target labels arrive.

## Evidence

The [opening example](../example.md) fixes the realized counts, and [Bu et al., Appendix D](https://arxiv.org/pdf/2610.07981#page=37) supply the underlying construction. Identical population moments imply no such equality of the observed count laws. For independent binary rows, the covariance of the counts of AB and C divided by the row count is the probability of ABC minus the product of the probabilities of AB and C. [Bernstein and Sheldon, sections 3–5](https://proceedings.mlr.press/v51/bernstein16.html) estimate transitions from fluctuations in population counts. [Steel, Beh and Chambers, chapter 2](https://doi.org/10.1017/CBO9780511510595.004) analyze information in aggregate tables. [Bresler et al.](https://proceedings.mlr.press/v291/bresler25a.html) show exact recovery of certain sparse random hypergraphs. None of those observations alone quantifies the decision value of retaining a seemingly irrelevant item in a pair table.

## Judgment

**Later sample, 2026-12-19.** [A new eight-question test](transfer-results.md) shows why the comparison matters. In the larger later file current pair counts predicted a reversal between two frozen policies. Updating those counts and refitting improved far more than choosing between the old rules. An updated popularity rule recovered much of that gain. The smaller later file has only 78 eligible profiles and reverses the refitting result.

**2026-12-19 panel result.** The [fixed Jester comparison](panel-results.md) reverses across two rating cohorts, from +0.594 to −0.681 extra positives per 1,000 choices. Updating just the lower moments reproduces the sign reversal in a post hoc analysis. Unbalanced groups improve the unregularized triple estimate relative to balanced groups, yet at 1,024 groups both lose to the pairwise maximum-entropy rule. Preserve the distinction between recoverable information and the decision value of a particular estimator.

Study a fixed, finite set of binary choices with positive cell probabilities. Suppose an ancillary item records group membership, independent of preferences. The table contains pooled pairs and group-wise single counts. A conjecture to test is that for a hidden interaction of order k, pooling all N users supplies information of order N raised to 2 minus the ceiling of k/2. A group of size b independently supplies order b raised to 2 minus k through its single counts. The hard part is to rule out a learner extracting much more from the dependent combination. Sparse, growing catalogs may behave differently. No general efficiency claim follows.

## Next step

**Transfer check, 2026-12-19.** The ten-item reversal disappears in the eight questions common to later data. Test whether refreshing lower-order statistics can improve value forecasts on later releases. [Fixed protocol](transfer-plan.md)

**Fixed before new labels, 2026-12-19.** The [Jester panel protocol](panel-protocol.md) uses ten shared questions from a dense anonymous rating survey. We froze the rules and the audit before decoding the second and third volumes. With two answers on the development volume, the empirical and pairwise maximum-entropy rules differed in only eight of 180 cells. The empirical rule gained 0.000526 in positive ratings on the 8,569 development users. The estimated value of choosing which cells to change also needs out-of-sample testing. [Development comparisons](panel_results/dev-1-choices.csv) · [Selection diagnostics](panel_results/dev-overrides.csv)

Prove or disprove a joint bound for the complete released table, check finite likelihoods independently, and test whether the signals matter to a held-out choice. Compare with saving a random sample of complete records when that is an available alternative. Look for existing results on reconstruction from grouped samples and on estimating functions of higher moments before assigning novelty.
