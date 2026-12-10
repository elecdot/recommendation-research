# Ranking protocol

Recorded 2026-12-10 after the MovieLens-1M development pilot and before inspecting any study test rankings. The unit of inference is one held-out user. Training users, validation users, and test users are disjoint within each release.

## The intervention

Fit EASE to the binary training matrix. Write the fitted coefficient for history item $i$ and candidate $j$ as $B_{ij}=P_{ij}-D_{ij}$, with $P=\max(B,0)$ and $D=\max(-B,0)$. A profile $h$ receives positive score $p=hP$ and negative magnitude $m=hD$. Define a candidate background $e$ by replacing each history item with an independent draw from training items in its popularity octave. Draw probabilities are proportional to training user counts and exclude the candidate itself. A cold source contributes zero. With $d_i$ the number of training users for item $i$, $g(i)=\lfloor\log_2 d_i\rfloor$ on warm sources, and $n_{ug}$ the counts in the observed history,

$$
e_{uj}=\sum_g n_{ug}\,
\frac{\sum_{i:g(i)=g,\ i\ne j} d_iD_{ij}}
     {\sum_{i:g(i)=g,\ i\ne j}d_i}.
$$

An empty reference group contributes zero. The numerator is computed from the fitted weights and training inputs alone. Define the residual $r=m-e$. The scoring rule $p+a e+b r$ lets the expected magnitude for a candidate and its departure for the particular history move the score in different directions. The tied family $a=b$ includes signed EASE at −1, clipping at 0, and absolute EASE at +1. The background family sets $b=0$. Positive weights retain their original scale. Here and in the code, the sign refers to the fitted ridge parameterization. Adding a source-specific constant to all its off-diagonal weights preserves every unseen-item ordering.

Two controls challenge this interpretation. One replaces each candidate's background with the average background for targets in the same quarter-octave of training popularity. The other keeps exactly which fitted links have negative sign and replaces their magnitudes by training-frequency-weighted means within each candidate and source octave. Its observed mass replaces $m$ in the same formula. This second control retains pair identities through the negative support. A residual also reflects deviations from our selected reference distribution. A score difference does not by itself identify a listener's aversion or a causal response to exposure.

## Tasks and comparisons

| Primary task | Training and evaluation | Why this setting matters |
| --- | --- | --- |
| MovieLens-20M, dense | Ratings above 3.5, users with ≥5 positive ratings, Liang et al.'s seed 98765 and user partition, 20% held-out warm positives. All 20,108 training-known movies enter scoring. | Steck's dense signed-versus-clipped comparison. [Data](https://grouplens.org/datasets/movielens/20m/) · [Original split code](https://github.com/dawenl/vae_cf/blob/master/VAE_ML20M_WWW2018.ipynb) |
| Yelp2018, 1% | Published AbsEASE train/validation/test user assignments, 20% of test-user events as history, remaining 80% as targets. Include the entire release catalog. | A naturally sparse graph on which the authors compared both signs without thinning training profiles. [Source, code and results](https://github.com/matospiso/recsys24-abs-ease/tree/041eb644707b42d48b0207e1093d12eaac804641) |
| BeerAdvocate, 1% | The same authors' sparsified release and assignments. Use positive history, mask previously observed likes and dislikes, predict unseen positives. The most recent rating resolves repeated user–beer events before the 20%/80% split by polarity. | The published sparse example includes actual dislikes and much shorter training profiles. Inspect withheld dislike recall as well. [Author files](https://osf.io/bjmuv/) · [Original study](https://doi.org/10.1145/3640457.3688179) |

The 1% operation retains the global top 1% of absolute weights over the full square catalog before splitting signs, keeping ties at the boundary. Also evaluate the opposite storage condition on all three tasks with identical training and test users. As a training intervention, compare the unthinned MovieLens-1M fit, its uniform cap of eight positives per training user, and a random sample of complete training profiles with the identical number of interactions (uniform partial last profile). Hold the MovieLens-1M catalog, histories, and targets fixed across these evaluations. This intervention changes how many pairs a training interaction can support. The comparison is descriptive about this data-generating intervention.

## Selection and inference

Use validation NDCG@100 to select the ridge and scoring parameters separately for signed, clipped, absolute, tied, background-only, free two-coefficient, target-degree, and negative-support scorers. Start at the published ridge scale and span both sides. Search $a,b\in\{-2,-1,-0.5,0,0.5,1,2\}$. Examine boundary choices and challengers using validation data before freezing. Use the same seeded subset of up to 1,024 validation users for screening every rule. Save every candidate result and the final selections. At the signed model's selected ridge also test the factorial crossing $a,b\in\{-1,0,1\}$. This fixed-fit comparison avoids ascribing a change in ridge to a change in sign.

Primary outcomes are free two-coefficient minus best tied and free two-coefficient minus best background-only NDCG@100 on each of the three primary tasks. Report paired differences and simultaneous 95% intervals across these six contrasts using Bonferroni-adjusted user-level standard errors. The intervals condition on the trained models and validation choices. A gain of 0.002 absolute NDCG@100 is a practical reference, about one ninth of the original MovieLens-20M clipping gap. Report the estimate and interval even if they cross the reference. Full-catalog ranking removes every known input from eligibility. Fixed randomly permuted catalog order resolves ties. Also report NDCG and positive recall at 10, 20, 50, 100 and 500, plus recall scaled by the smaller of the cutoff and positive count for comparison with the original movie benchmark.

Validation refinement expands a boundary coefficient in geometric steps, then searches locally at half, quarter and eighth scales. The best three candidates per model family and ridge advance together with the fixed-sign cells. Where available, up to 2,048 additional validation users adjudicate those finalists. The final criterion pools the two validation samples. MovieLens-1M and BeerAdvocate use all of their validation users in screening. The candidate popularity challenger scales the tied score by training frequency raised to a validation-selected power. The independent three-step graph challenger tunes the transition exponent, target-degree penalty and retained neighborhood size. These comparisons test whether a much simpler rule suffices. If the two nested families select the very same scorer, also retain the best adjudicated alternative with coefficients separated by at least 0.25. An identical selection gives no population bound on unselected alternatives. For a mechanism claim about indirect paths, compare ranking changes conditional on direct training co-occurrence with the input. If the proposed explanation fails an alternative, narrow the claim or follow the new distinction.

## Mechanism checks on the three primary tasks

For each fitted source–target pair, record whether any training user interacted with both items. Split the negative mass and its reference into these two parts. At the validation-selected free model's ridge and background coefficient, independently add, drop or subtract the direct and indirect residuals. Validate the two multipliers and compare their joint choice to the common multiplier on test users. A target can receive contributions from both kinds of history items.

Hold the recipient's positive score and background fixed and substitute the residual from each of eight validation users with the closest combination of log warm-history length and square-root popularity-bin proportions. Rescale the borrowed vector to the recipient's warm history length. Average the eight ranking outcomes per recipient. This keeps realistic residuals for a different user. A deterministic zero residual controls for the ranking cost of borrowing a noisy vector. Also average 32 neighboring validation residual profiles before ranking to estimate a smoother history-summary correction. Report conditional paired uncertainty on test users, with the donor pool fixed.

Refit nonnegative zero-diagonal ridge on both sparse primary tasks, checking the Karush–Kuhn–Tucker stationarity conditions separately for every target. With nonnegative input and coefficients, the optimal weight on any pair lacking direct training co-occurrence is zero. Its linear term in the loss is zero and all cross-terms and the ridge penalty are nonnegative. Consequently the optimizer needs to visit only direct neighbors. All these fitted links fit inside the 1% pair allowance for the two sparse releases. Compare the selected ranker on the same held-out users. Use the published fitted nonnegative result as external context for MovieLens-20M.

The sparse tasks also compare an unsigned walk that can reach a candidate through a mediator. Tune a mixture of one and two item transitions, retaining 50, 200 or all neighbors, with a separately tunable final target-degree penalty. Allow the two-transition coefficient to be negative as in redundant-correlation elimination. Three- and five-step walks are established recommendation baselines. This particular mixture gives both direct and indirect positive evidence access to the same catalog. [Cooper et al.](https://kclpure.kcl.ac.uk/portal/en/publications/random-walks-in-recommender-systems-exact-computation-and-simulat/) · [Christoffel et al.](https://doi.org/10.1145/2792838.2800180)

For the training-history intervention the anchor fit is λ = 80 in both equal-interaction graphs. For the storage crossover the common anchor is λ = 500 in MovieLens-20M, 128 in Yelp, and 32 in BeerAdvocate. Compare residual signs while holding the anchor and background multiplier fixed. The fully tuned comparison answers the separate algorithm-selection question.

## A challenger derived before opening the tests

The first sparse validation runs favored increasing the history-specific magnitude. A large-ridge expansion suggests a direct check against an inverse-free model. Let $G=X^\top X$. For $i\ne j$, expanding the EASE formula gives

$$
B_{ij}=\frac{G_{ij}}{\lambda}+
\frac{G_{ij}G_{jj}-(G^2)_{ij}}{\lambda^2}+O(\lambda^{-3}).
$$

Thus $\lambda P_{ij}\to G_{ij}$ and $\lambda^2D_{ij}\to (G^2)_{ij}\,\mathbf{1}\{G_{ij}=0\}$ off the diagonal. The hierarchy also follows from the determinant ratio in Spišák et al.'s signed path expansion. Scaling the negative-component multipliers proportionally to $\lambda$ can retain both components in the ranking limit. In both sparse tasks all direct edges fit in the top 1% budget. Keep all of them, then fill the remaining slots with the largest missing-pair two-hop counts. Sample ties at the boundary at a recorded seed. Higher-order terms of a finite inverse can resolve those ties differently. Normalize the second-hop field once by its training-frequency-weighted mass and tune its two coefficients on the same validation users as EASE. An equal-slot alternative permits two-hop mass on direct pairs too. An accuracy tie between two scorers would support a simpler scoring choice in that setting. Their corresponding coefficients can still differ. [Authors' path formula](https://github.com/matospiso/recsys24-abs-ease/blob/041eb644707b42d48b0207e1093d12eaac804641/poster.pdf)

## Sensitivity to labels and the candidate pool

The BeerAdvocate sensitivity selects from the same validation finalists with the authors’ discounted liked-minus-disliked metric and its uncapped ideal denominator. It retains the deduplicated unseen-item protocol. For all primary tasks, account for the positive NDCG contributions of training-cold targets, warm targets with observed co-occurrence to any history item, and all remaining warm targets. Also rank warm candidates against warm targets with the frozen models. These checks address whether a sign effect arises from untied scores displacing cold zero-score items.
