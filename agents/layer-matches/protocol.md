# Design and chronology

## Decision and deployment unit

The server can precompute and transform item profiles before a device ranks a fixed candidate list. Different local user states may score the same representation. An issued block contains a fixed-size header, ordered uint32 item IDs, item codes, one prepared user state and any decoder parameters that this block needs. Transformations used solely in producing the transmitted vectors can run on the server. This experiment conditions on prepared user states and measures ranked held-out interactions. A server that knows the precise query and complete display contract can also send its ranking. Off-device training cost and observed behavior after displaying a new list are separate outcomes.

The primary capacity comparison uses 256 candidates and item representation allowances of 24 or 48 bytes each, plus one 256-byte local user state and common framing/IDs. A 64-dimensional fused query can occupy float32, and two 64-dimensional query components can occupy float16. This gives a new layer term its best chance without charging a high-precision profile once per item. Account for actual serialized components, including codebooks. Preserve the smaller physical sizes when a contender uses less than the cap.

## Data roles before confirming a method

The earlier small LastFM split is discovery evidence. The study uses the pinned LightGCN project's four data releases. LastFM and Gowalla are development corpora. Yelp2018 and Amazon-Book are the external confirmation corpora. Refit the locked procedure on each external training and validation partition. Keep their official test ranking outcomes closed until the method choices, comparison and inference rule are recorded. A follow-up motivated by opened results must be identified as such.

Split the published training positives uniformly within user, retaining at least one training interaction. The validation target count is the rounded 12% of the row, at least one for rows of size two or more. Construct the graph from fitting edges only. A seeded permutation assigns distinct users to backbone stopping, calibration, nomination and confirmation. Primary evaluation excludes all previously observed fitting and validation positives. The independent cloud retrieval procedure uses a 48-component randomized SVD of the normalized fitting matrix. It takes the highest-scoring eligible items without inserting held-out targets. Each arm reorders identical candidates. Absent positives count against recall and NDCG. Compare the original cloud order, coverage ceilings and an alternative inventory size or full catalog to interpret conditional ranking gains. [Data preparation](data.py) · [Backbone training](train.py) · [Candidate construction](retrieval.py)

| Source | User × item dimensions | Graph edges | Validation pairs | Official test pairs |
| --- | ---: | ---: | ---: | ---: |
| LastFM | 1,892 × 4,489 | 37,063 | 5,072 | 10,533 |
| Gowalla | 29,858 × 40,981 | 714,105 | 96,023 | 217,242 |
| Yelp2018 | 31,668 × 38,048 | 1,089,492 | 147,767 | 324,147 |
| Amazon-Book | 52,643 × 91,599 | 2,095,894 | 284,836 | 603,378 |

On the stopping partition many initial 1,400-update fits peaked at the last checkpoint, including all three one-layer Amazon-Book fits. Before codec calibration the ceiling was increased to 7,000 updates, testing stopping NDCG every 100 updates with patience eight. The trainer uses exact symmetric sparse propagation and its transpose gradient, user-uniform BPR triples with rejection of known positives, 64 dimensions, and seeds 2020, 2027 and 2034. A dense reference graph checks the implementation of the gradient. [Numerical and packet checks](checks.py)

## Mechanism

For odd depths 1 and 3, split the propagation layers by parity. Within each parity take the mean. Write $P$ for the mean of the two parity vectors and $D$ for half their difference. $P$ is exactly the usual uniformly pooled LightGCN vector at these depths. A general two-channel score has the form

$$
(P_u+aD_u)^\top P_i + (bP_u+cD_u)^\top D_i .
$$

If $c=ab$, it equals $(P_u+aD_u)^\top(P_i+bD_i)$. The server can precompute independent depth mixtures for the user and item sides. Both need only one deployed vector. For general weights, $c-ab$ is the coefficient of the remaining $D_u^\top D_i$ term after removing that rank-one product. The algebra is a control on claims about layer storage. A gain from changing the floating-point scoring rule and a gain from its compression behavior require separate estimates.

Calibration on development interactions can restore a score term's scale. Restoring floating-point precision to one component while holding other terms fixed tests additional ordering error near the top-ten cutoff. Equal-byte fusion, scalar quantization, separate channels and compact encoding of a more expressive teacher compete for the deployment decision. An improvement obtained by restoring costly full-precision item coordinates is evidence about the source of error.

## Outcomes

Macro user NDCG@10 on held-out positives is primary. Recall@10, agreement with the full floating-point ranking, bytes, hits recovered and hits displaced describe the decision. The three seeds are paired across methods. Report their separate effects and quantify uncertainty over users of the fitted checkpoints. Independent initializations and independent corpora address different sources of variation. For a negative result, compare simultaneous upper bounds with a stated practical margin and confine inference to the methods, inventories, budgets and data measured.

**2026-12-02, before external test evaluation.** The study started with user-level roles, explicit payload accounting and the rank-one compilation control. The pilot raised a possible sign reversal, and the independent design review identified scoring-rule changes, codebooks, query precision and insufficient precision of upper bounds as competing explanations. A second compilation control suggested by review is a rank-64 SVD of a higher-rank teacher's score factors. A scalar depth mixture is only one way for a single-vector model to approximate that teacher.
