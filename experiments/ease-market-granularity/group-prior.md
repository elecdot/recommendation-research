# A cheaper challenge from the same market constraints

Exploratory follow-up after seeing that the provenance of conditional groups matters on development cases. It uses development data to decide whether a further, genuinely different method merits a test. No change to the frozen questions.

## Two forms of market scoring

Let $X$ be the binary training matrix with row length $\ell_u$ and item degree $d_i$. Write $n_{ug}$ for the number of items of user u in market g and $D_g=\sum_u n_{ug}$. Set
$$
 W_{ij}=d_i^{-\alpha}d_j^{-\beta}\sum_u\ell_u^{-\alpha}X_{ui}X_{uj},\qquad i\ne j
$$
with diagonal zero and zero output for zero training degrees. The strongest independently tuned, untruncated direct walk already has this form. Consider a simpler random allocation than the primary binary Curveball study. Keep the $n_{ug}$ labeled slots, distribute all $D_g$ item stubs uniformly among the slots within each group, and allow a venue to occur twice in a profile. Keep degrees and lengths as counts, even when a multiplicity exceeds one. For two distinct items in the same market the probability of a specified ordered pair on distinct slots is $d_i d_j/[D_g(D_g-1)]$. In different markets it is $d_i d_j/(D_gD_h)$. By linearity the expected off-diagonal score table is
$$
 V_{ij}=d_i^{1-\alpha}d_j^{1-\beta}
 \frac{\sum_u\ell_u^{-\alpha}n_{ug}(n_{uh}-\mathbf1_{g=h})}
 {D_g(D_h-\mathbf1_{g=h})}.
$$
Zero denominator gives zero. The one-group formula supplies a global reference R. The two-end group totals, per-item powers and codes suffice to score this expression. The diagonal can be ignored on unseen candidates. This gives a closed-form alternative to evaluate directly or add to W. It is **not** the expected EASE magnitude or the simple-binary market reference.

A simpler competitor gives every target j a score proportional to $n_{H,g(j)}d_j^\gamma/D_{g(j)}^\eta$, where H is the input history. It needs a code and one scalar per item. The count can include fit-cold inputs when locations are supplied. Compare these to direct recommendation, to a global candidate term with no groups, and to replacing the market labels by training-derived or randomized labels. No unobserved location of a future target is used at scoring time.

## How close is the precedent?

[Regional popularity in Liu et al., §2.4.2](https://binbenliu.github.io/papers/poi_kdd13.pdf#page=3) and [the category-then-popularity baseline of Noulas et al., §IV](https://www.cl.cam.ac.uk/~cm542/papers/socialcom12_noulas.pdf#page=5) rule out treating local preference plus popularity as a new idea. The second paper uses visit frequencies in categories and within-category popularity. The present grouping is over markets. [Guimerà et al.](https://arxiv.org/pdf/1210.1048#page=2) model ratings from user and item group membership. [Karrer and Newman, Eqs. 18–20](https://arxiv.org/pdf/1008.3926#page=4) show how a degree-corrected block model retains expected degrees and expected edge totals. Degree factors times a block intensity have clear precedent. The expected weighted projection here uses the same per-user market constraints as our graph intervention in a multigraph version. For predictive use, the important evidence would be an advantage over the closest cheap rule when both get the same validation effort. Deriving an expectation is not itself an accuracy result.
