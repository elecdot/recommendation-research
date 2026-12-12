# Independent assessment decisions

2026-12-12. Before any final cohort is constructed. We have inspected extensive Yelp development results, the Brightkite degree screen and the training and cohort counts on both external platforms. The original fixed-mask group and its alternatives remain separate. The single new hypothesis below was prompted by the 3,072-person Yelp selection pool. Its best slope gave 0.16049 for broadcasting a masked-denominator mean, 0.15946 after correcting positive entries, and 0.16095 for M. It has not been tested on any new assessment cohort. [Definitions](model-plan.md) · [Cohort boundaries](external-design.md)

## Intervention and rival explanations

Let positive support be Z. For warm source i and candidate j, group g(i) combines a 64-cluster spherical partition of normalized training visits with a floor-log2 frequency bin, backing off if fewer than nine sources or effective sources are present before exclusion. Cold sources contribute zero. Within a cell, weight by training degree and omit j. Let T be total available weight, ρ its weighted fraction on Z, Q the ordinary mean of the negative magnitude M, and Q₀ the mean restricted to Z=0, including pruned zeros. Set empty means to zero. Then Q=(1−ρ)Q₀. We test the value of broadcasting Q₀ to every source in the group, including those in Z, versus using Q or correcting each known zero. In the code the broadcast has identifier `alt:visits-64:nonzero_mean`; the denominator includes many zero entries. The score for representation X is B + b(hX−hD), with the same fixed degree background B and separately selected b per arm. The physical table-level increase in weighted squared error of broadcast over Q is Tρ²Q₀², and over corrected is TρQ₀². This follows by completing the square or counting the newly nonzero predictions on Z.

For the same fixed b chosen for broadcast compare Q, Q₀, Q₀−ZQ₀, Q−ZQ₀, and the contribution of ZQ₀ alone. Allow its coefficient to vary in a separate calibration. Include a minimum-eight-effective-sources sensitivity computed after all exclusions. Also test positive-value and support-density means divided by 1−ρ, with zero for empty cells, and unsplit graph or positive substitutes. Those probes use only P or its support in constructing their proxy. The common B itself uses aggregate negative information. Include stand-alone positive-only and direct-graph controls.

## Population and uncertainty

Use the 12,000 random-mask Foursquare users as the primary independent cohort. The other 12,000 have a per-user chronological split. Brightkite has 3,226 short-profile users. Apply the same frozen rules to both Foursquare cohorts. No future test subset is a model selection set. The primary family uses simultaneous 95% two-sided intervals for the following **eight** per-user NDCG@100 differences, by Bonferroni t quantiles. Use conditional user pairs on each cohort, keeping the other two cohorts as transfer checks. Report unadjusted and adjusted values and do not call a descriptive ablation confirmatory.

1. Full table F minus B. Check for a point gain of at least 0.002 and lower limit above zero.
2. F minus the market×octave backoff without positive correction.
3. F minus the 64-cluster, positive-corrected model.
4. Broadcast G minus B.
5. F minus G. Test a tolerated loss of 0.001 and separately report the 0.002 reference.
6. (G−B)−0.75(F−B). Test whether 75% retention has positive lower support.
7. The additional contribution of restoring M on the broadcast rule, B + b(hQ₀−hD) + δ(hM−hQ₀), minus G, with δ screened including zero and b. Include the best positive and negative nonzero nominees as diagnostics.
8. Broadcast minus the positive-corrected score using the same broadcast slope. This is the directional test for the error/ranking reversal.

To support preservation by G require checks 1 and 4, the upper bound in 5 below 0.001, and a measured reduction in total serving bytes. Treat item 6 as a stronger relative statement. Report 2 and 3 under the same 0.001 margin with the corresponding G−B checks as supporting evidence. Check 7 bounds the specific additional rule selected. A zero slope is a constructed tie, so a zero difference does not exclude a useful nonzero alternative. Limit claims of geographic specificity to what the label controls and missingness checks can establish.

## Whole-model and cost checks

All independently tuned graph, signed/absolute/positive EASE and compressed models remain challengers. Use a separate adjudication to nominate the practical candidate and its strongest direct, regularized and matched-budget rivals before looking at the tests. Storage-sensitive ranking is an engineering comparison. Register the exact deployment lock and costs separately. A smaller table with lower ranking value than an even smaller direct rule supports a within-model explanation only. Key fixed-threshold conclusions will also be checked with paired resampling.
