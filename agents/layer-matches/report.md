---
title: "Should a device keep separate LightGCN layers?"
subtitle: "A byte-matched study of fixed-candidate recommendation"
author: "Agent-led study, LightGCN research repository"
fontsize: 10pt
---

## The deployment decision

A server has a user–item graph, a trained recommender and enough compute to transform embeddings before sending them. The device receives a candidate inventory and a prepared local profile. Its job is to rank those candidates. What do the bytes allocated to the second propagation layer buy at that point? They can describe a second collaborative score component, or make the first component more accurate.

LightGCN makes this question unusually tractable. It averages the embeddings from the propagation layers on each side and scores with an inner product. For a fixed graph, the server can compute both averages ahead of time. The phone has no graph propagation to accelerate in this contract. At the other extreme, a server that knows the entire current profile and display contract can send ordered IDs. We isolate the ranking primitive for applications that already require local scoring, such as a cached inventory serving a locally selected profile. The offline evaluation supplies trained, known-user profiles. It measures the quality and encoded storage of that primitive. [LightGCN, equations 3–5](https://arxiv.org/pdf/2002.02126#page=4)

A one-layer LastFM pilot motivated the study. The inner product of the one-hop user vector with the candidate's initial vector adds a weighted vote from the user's historical items. Adding that term to same-layer matching gained 23 held-out top-ten hits with floating-point vectors and lost 7 after binarization. We reproduced both numbers with the original graph and weights. On disjoint users of that same checkpoint, the term gained 31 and 7 hits respectively. Restricting those users to 256 cloud candidates gave gains of 26 and 11. Thus the change of sign was specific to the opening cohort. Its deployment question survives that check. A signal can help a binary scorer and still earn less than a more accurate pooled code at the same cost. [Opening experiment](../../experiments/layer-matches/README.md) · [Disjoint-user replay](results/opening-followup.csv)

### Relation to earlier work

NGCF already concatenated layers. LightGCN reported that changing its NGCF control from concatenation to summation had little effect in that floating-point experiment. L²Q-GCN explicitly sums binary codes before the inner product, preserving all cross-layer products. BiGeaR and BiGeaR++ concatenate scaled binary depth blocks, giving explicit inner products between matching depths. Both study removing layer-wise quantization. An alternative that only quantizes the last propagated output answers a different question from compressing a mixture of all layers. We compare both allocations on identical candidates and measure the bytes required to score them. [LightGCN, §2.2](https://arxiv.org/pdf/2002.02126#page=2) · [L²Q-GCN, §§3.2 and 5.6](https://arxiv.org/pdf/2112.01944#page=3) · [BiGeaR++, §4.4](https://arxiv.org/pdf/2506.02750#page=18)

Node-specific aggregation followed by a single dot product also has a precedent in ApeGNN. Product quantization, fitted scalar thresholds, graph-aware quantization and trading embedding rank for precision all offer serious alternatives to spending a second code on a raw depth. The study includes a compiler for an alternative scorer, even when that scorer was fitted with separate layer codes. This distinguishes the value of using layers on the server from the value of retaining them on the device. The literature record identifies which components follow earlier methods and which comparisons required new experiments. [ApeGNN](https://keg.cs.tsinghua.edu.cn/yuxiao/papers/www23-zhangdan-apegnn.pdf#page=5) · [Rank and precision under a byte cap](https://arxiv.org/abs/2610.36267) · [Source-by-source comparison](related-work.md)

## What the server can compile

Let $U_l$ and $I_l$ be the user and item embedding matrices after $l$ rounds of symmetric degree-normalized propagation on the fitting graph. In a one-hop model, $u_1^\top i_0$ aggregates item–item inner products over the user's history, while $u_0^\top i_1$ aggregates user–user inner products over the candidate's historical audience. A change in these terms can reflect either a new scoring preference or an error introduced by compression.

For one or three hops let $P$ be the average of the even- and odd-depth means, and $D$ half their difference. $P$ equals ordinary LightGCN pooling at both depths. A two-component score can be written

$$
s=(P_u+aD_u)^\top P_i+(bP_u+cD_u)^\top D_i
  =(P_u+aD_u)^\top(P_i+bD_i)+(c-ab)D_u^\top D_i .
$$

When $c=ab$, the server can compile the score into one vector on each side, potentially using different weights. If the item mix depends on the item, it can still be compiled before transmission. A nonzero residual coefficient can require a second component for exact representation in this scalar-mixture family. It does not determine whether the second component affects the top ten, or whether a more general single vector can absorb it.

The deployed two-component scores also factor as $XY^\top$, where each row of $X$ and $Y$ concatenates the decoded components. Thin QR factorizations reduce the SVD of this potentially enormous score matrix to the SVD of $R_XR_Y^\top$. Truncation gives the best rank-64 approximation under unweighted squared score error. We also fit an item-frequency-weighted approximation and, for the final layered contender, ridge corrections on earlier retrieved query–item pairs. These objectives emphasize different pairs. The confirmation endpoint remains held-out ranking quality. A rank-128 factorization can likewise be evaluated as one longer dot product. The storage decision concerns the directions represented and their precision.

### An item-level allocation test

Suppose a teacher's score is $q^\top x+z^\top y$. Regress $z$ on $q$ over the fitting profiles and absorb its predictable part into $x$. This preserves every teacher score. In the resulting coordinates, the query cross-moment is zero on the fitted distribution. The first item code approximates $x$. For the second code, compare the reduction in expected squared score error from refining $x$ with the reduction from encoding $y$. The comparison can be made per candidate before the future query is known.

The exact reduction for an added score $g$ is $E[2eg-g^2]$, where $e$ is the teacher score minus the base prediction. This form also works after rounding the query. An estimate over uniformly drawn users can differ from the estimate conditional on retrieving an item. We test both and shrink sparse historical exposure estimates toward population moments. The chosen tag occupies the sign bit of an otherwise nonnegative scale. All-refinement, all-detail and a degree-stratified shuffle use the same teacher, query and layout. A pooled-only rival uses the same bit to choose which basis encodes its residual. These controls distinguish a useful layer signal from a useful extra encoding choice. [Allocation implementation](routing.py) · [Exposure-conditioned test](exposure.py)

## Study design

**Data and selection.** The four published splits cover LastFM, Gowalla, Yelp2018 and Amazon-Book. We reserved validation positives from each user's original training history, retaining at least one fitting edge. Backbone stopping, coefficient calibration, nomination and primary confirmation use disjoint user groups. LastFM and Gowalla were development corpora. Yelp2018 and Amazon-Book tested the locked procedure with their own fitting and validation partitions. No held-out target was injected into a shortlist. A common rank-48 SVD retriever used only fitting edges and excluded previously observed items. Missing targets count against both NDCG and recall. [Splits and chronology](protocol.md) · [Source fingerprints](results/data.json)

We trained one- and three-hop LightGCN at 64 dimensions with user-uniform BPR, rejection of fitting positives, three paired initializations, and validation stopping. Each candidate scorer receives the same item inventory for a user. Two physical rates provide a low-precision decision and a more generous alternative. Three sources of variation are distinguished throughout: whether the score itself changes in floating point, how that score survives encoding, and which calibrated method could actually be nominated from validation data. [Training records](results/training.csv)

| Deployment component | Primary accounting |
| --- | --- |
| Common framing | 16-byte header and 256 uint32 candidate IDs |
| Local query | 256 bytes, including both components when present |
| Item representations and any decoder table | Exactly 24 or 48 bytes per candidate on average |
| Total primary payload | 7,440 or 13,584 bytes |

A grouped scalar code stores its row scales or reconstruction levels. For example, 64 two-bit assignments and four FP16 levels total 24 bytes. Product quantization pays for its centroids in each block. Sixteen subspaces with 16 four-dimensional FP32 centroids cost 4,096 bytes, and the 256 eight-byte item rows cost 2,048 more. This uses exactly the same allowance as 256 independently decodable 24-byte rows. Offline transforms that produce both prepared sides incur no device-side matrix storage. A device that must construct its query from raw history would have a different contract.

**Competing procedures.** The pool-first family tests side-specific and degree-dependent layer mixtures, row-wise affine and symmetric scalar quantization, fitted Lloyd levels, residual signs and common rotations. Its residual decoders can use separate query weights while their item input is one pooled vector. We also identify the best strict one-query, one-vector scorer. The layer-aware family tests separate parity blocks, the pooled vector plus a depth contrast, residual codes carrying both refinement and contrast, four distinct depth codes, and per-item allocation. Both families can fit their scoring coefficients, adapt their embeddings with quantization in the training loop, and use teacher logits and fitting-only hard negatives. We include a memory-bounded adapter for the released BiGeaR++ model as a separate symmetric-profile comparison. [Search](search.py) · [Quantization-aware training](qat.py) · [Four-depth challenge](fourqat.py) · [Author-source comparison](published.py)

**Inference.** The primary endpoint is paired macro NDCG@10. For each user, average the three within-seed layer-minus-pool differences. Multiplier resampling keeps the same user together across rates and depths within each corpus. The two-sided intervals and one-sided upper bounds have simultaneous 95% coverage across the eight external primary contrasts under the user-resampling model. A working practical margin of 0.0015 absolute NDCG was specified before confirmation. Bounds condition on the fitted checkpoints. We report seed variation separately and give the independent corpus results individually. The larger challenger menu, local-profile budget, catalog transfer and temporal stress test have their own comparison families. [Statistical procedure](inference.py) · [Full design and limits](protocol.md)

## Confirmation on two external corpora

All eight external point estimates favored pooling the item representation before compression. The largest simultaneous one-sided upper bound for an advantage from the nominated layer-aware policy was **0.000181 NDCG@10**, on one-hop Yelp at 48 bytes. This bounds the gain of the deployable selection procedure at the checkpoints studied. Seven of the eight two-sided intervals excluded zero in favor of pooling. [Primary effects](results/external-256-paired.csv) · [Absolute quality, recall and bytes](results/external-256-quality.csv)

| Corpus | Hops | Item bytes | Pool-first NDCG | Layer-aware NDCG | Difference ×1,000 | Simultaneous 95% interval ×1,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Yelp2018 | 1 | 24 | 0.03360 | 0.03294 | −0.658 | [−1.266, −0.051] |
| Yelp2018 | 1 | 48 | 0.03375 | 0.03335 | −0.395 | [−1.026, 0.236] |
| Yelp2018 | 3 | 24 | 0.03427 | 0.03346 | −0.809 | [−1.373, −0.244] |
| Yelp2018 | 3 | 48 | 0.03457 | 0.03360 | −0.964 | [−1.422, −0.507] |
| Amazon-Book | 1 | 24 | 0.01968 | 0.01868 | −0.995 | [−1.355, −0.636] |
| Amazon-Book | 1 | 48 | 0.02044 | 0.01939 | −1.057 | [−1.451, −0.663] |
| Amazon-Book | 3 | 24 | 0.02093 | 0.01939 | −1.537 | [−1.949, −1.125] |
| Amazon-Book | 3 | 48 | 0.02153 | 0.02066 | −0.869 | [−1.148, −0.590] |

![Paired NDCG differences on the primary users. Bars show simultaneous two-sided intervals. The dashed line marks the prespecified practical gain for retaining layers.](results/paired-effects.png)

The primary cohorts comprised 15,833 Yelp users and 26,319 Amazon users. The same policies gave eight negative point estimates on another 11,132 and 19,521 users respectively. The highest one-sided upper bound on the additional cohort was 0.000418. On the union of 72,805 users it was 0.000095. These results describe two graph datasets. On the small LastFM development corpus the one-hop 48-byte point estimate was +0.00280 with an interval of [−0.00036, +0.00596] over 932 users. The uncertainty on that result warrants a separate music-domain check. [Additional cohort](results/disjoint-paired.csv) · [Combined estimates](results/combined-paired.csv) · [Development corpora](results/development-256-paired.csv)

**Candidate coverage and profile size.** The 256 candidates contained a mean 30.03% of each Yelp user's targets and 15.18% on Amazon. At least one target was reachable for 84.04% and 57.03% of users respectively. Restricting to reachable users and normalizing by the number of reachable targets gave a maximum external upper bound of 0.00102. Giving the query the same 24 or 48 bytes as an item also yielded eight negative point estimates after re-nomination. The highest upper bound was 0.000172. [Coverage analysis](results/coverage-paired.csv) · [Small-profile comparison](results/profile-paired.csv)

**Selection versus the individual candidates.** One credible counterexample to a blanket claim about all layer scorers was the three-hop Yelp model using four 32-bit depth codes at 24 bytes. It gained 0.000809 over the pool nominee on the primary cohort and 0.000766 on the additional cohort. Its quantization-aware counterpart gave the same NDCG difference. Across the combined named menu, the one-sided upper bound was 0.001576, just above the 0.0015 margin. All predefined subgroup upper bounds were below the margin on the combined users. Choosing an encoding by its validation rank, establishing an effect for a particular encoding and attributing that effect to independent depth information are three different questions. [Named candidates](results/external-256-menu.csv) · [Combined menu replication](results/combined-menu-replication.csv) · [Combined subgroups](results/combined-strata-replication.csv)

## Mechanism

**Local ordering errors are real.** On one-hop Yelp at 24 bytes, quantizing the history-item term on both sides reversed 13.18% of its non-tied pairwise orders near the reference cutoff. The corresponding fraction on Amazon was 20.16%. At 48 bytes these fractions fell to 7.38% and 11.12%. Each pair straddles the floating-point reference cutoff, with one candidate originally ranked 6–10 and the other 11–15. Positive rescaling leaves the sign of an isolated term's pairwise margin unchanged. [Cutoff-pair interventions](results/mechanism.csv)

**A distorted term can already have the wrong weight in floating point.** Adding the unit-weight history-item match to the full-precision same-layer score reduced NDCG by 0.00409 on one-hop Yelp and 0.00112 on one-hop Amazon. With the 24-byte binary same-layer score fixed, adding the binary history term gave −0.00487 and −0.00113. Restoring both sides of that term to floating point gave −0.00454 and −0.00077. By comparison, choosing a nonnegative scalar for the binary term on calibration users reduced the loss to −0.00038 and −0.00023. Those interventions show how a model can suffer measurable boundary inversions while reweighting accounts for more of the recommendation loss. [Mechanism results](results/mechanism.csv) · [Paired uncertainty](results/mechanism-bounds.csv)

**Most of the deployed score could be compiled.** On the final chosen layer-aware models, the best unweighted rank-64 factorization discarded at most 0.20% of squared score energy on Yelp and 0.38% on Amazon. These are catalog-wide errors. Top-ten margins can still be small. On the natural, degree-calibrated three-hop teacher at 24 bytes, using two separately encoded score components reduced teacher top-ten agreement by 10.9 percentage points on Yelp and 13.1 points on Amazon, compared with encoding the rank-64 approximation. The one-channel representation could spend twice as many item bits per coordinate. [Score-rank diagnostics](results/score-rank.csv) · [Natural and constructed teachers](results/spectrum.csv)

We tested that explanation by changing the singular values while preserving the learned singular directions and total score energy. At **every** setting the rank-64 contender was compiled anew. At 24 bytes, the two-component fidelity advantage changed sign between 4.9% and 12.2% discarded energy on the Yelp three-hop construction, and between 7.0% and 15.4% on Amazon. In the deliberately flat 128-dimensional positive control, the gain in teacher-list overlap was 20.4 and 19.2 percentage points respectively. At 48 bytes the crossover occurred sooner. These are observed brackets for a constructed target. A high effective score rank can justify more encoded directions for fidelity. Real held-out interactions determine whether that fidelity has recommendation value. [Spectrum interventions](results/spectrum.csv)

![Change in teacher top-ten agreement for the constructed three-hop score targets. Each point uses the same byte budget for both encodings. The left end of each curve is the natural fitted teacher.](results/score-spectrum.png)

**What a per-item tag bought.** The exposure-calibrated allocator improved held-out squared score error relative to always refining the first component in 17 of 24 external checkpoint/rate combinations. Its measured detail share ranged from less than 0.01% to nearly 98% of retrieved pairs. Across the eight relevance contrasts, its mean NDCG difference against matched all-refinement ranged from −0.000473 to zero. It beat all-detail in seven contrasts by simultaneous two-sided intervals. Neither this allocator nor its uniform-user counterpart demonstrated a relevance gain over matched refinement or the degree-stratified shuffle. Adaptive coding's squared-error criterion and its recommendation value can be tested independently in the same payload. [Exposed-pair error](results/allocation-audit.csv) · [Matched scoring controls](results/route-paired.csv)

## Changing the inventory

The original cloud order scored 0.03550 on Yelp and 0.01568 on Amazon. It was already competitive with the standalone learned scorers on Yelp. This matters for a device that receives ordered IDs and can blend the two rankings. It also matters how many items the device can score. The parameter choices above were made for 256 candidates.

Transferring the same choices to larger inventories produced a concrete exception. On the same 4,096 one-hop/48-byte Yelp users, the layer-minus-pool difference increased from +0.000441 at 256 to +0.002498 at 1,024 candidates. On the same 1,024 users, it was +0.001036 at 256, +0.003561 at 1,024 and +0.003825 over the full unseen catalog. The simultaneous intervals at the two larger sizes were [0.001270, 0.003726] and [0.001358, 0.006292]. These comparisons use nested users and inventories. Seed 2034 supplied most of the gain, and at that seed the transferred full-catalog pool scored only 0.02126 against 0.03062 for the uncompressed backbone. We therefore asked whether choosing the method for the intended inventory would change the conclusion. [Matched user and seed effects](results/matched-inventory-seeds.csv) · [1,024 candidates](results/external-1024-paired.csv) · [Whole-catalog transfer](results/catalog-paired.csv)

## Forward-time transfer

A further study used Retailrocket views, keeping the graph and displayable item vocabulary fixed on 1 August 2015 UTC. August selected among post-training recipes from the development corpora. September provided 7,642 novel user–item pairs for 1,639 visitors with fitting profiles. Of these pairs 4,203 had an item in the fitting catalog. Targets outside that catalog stayed in the denominator. [Temporal source and counts](results/temporal-data.json) · [Twelve locked choices](protocol.md)

At 256 candidates, the four depth/rate point estimates for layer minus pool ranged from −0.000736 to −0.000268. The largest simultaneous one-sided upper bound was +0.000820. The average fraction of each user's targets in the list was just 4.62%. Only 143 users had a reachable target. Restricting to those users left wide intervals. On the complete fitting catalog, mean target coverage rose to 53.77% and the largest upper bound was +0.001130. Thus the all-target, forward-time decision also favors the simpler default at the working margin. This is a transfer of **post-training** recipes on a warm-profile population, with low visibility of new products. [Forward-time paired effects](results/temporal-paired.csv) · [Inventory and reachable-target checks](results/temporal-inventory-paired.csv)

## A matched-width test with the published BiGeaR++ model

We also ran the authors' teacher and student model classes on the study splits. At the original two-hop depth, widths 32 and 96 spend exactly 24 and 48 bytes on each endpoint once the three float32 scales are counted. The teacher started from a fitted floating-point model of the same width. It retained the release's synthesized negatives, dataset-specific regularization and layer weights. The student used the released Gaussian sign gradient and its two rank-distillation lists. Validation selected the checkpoint. For the matched pooled head, we combined the student's floating-point layer vectors and spent the same bytes encoding the result. We also allowed the pooled head to select a different checkpoint on the same training trajectory. [Pinned author source](https://github.com/QueYork/BiGeaR-SS/blob/5730af066d183486066029b25c1df1c6958f83b0/src/model.py) · [Exact byte and gradient checks](results/reference-kernel-check.json)

| Corpus | Bytes per endpoint | Native diagonal head | Pool on the same student weights | Pool choosing its own checkpoint | Independent pool-first pipeline |
| --- | ---: | ---: | ---: | ---: | ---: |
| Yelp2018 | 24 | 0.03433 | 0.03750 | 0.03737 | 0.03462 |
| Yelp2018 | 48 | 0.03913 | 0.04079 | 0.04079 | 0.03552 |
| Amazon-Book | 24 | 0.01947 | 0.02233 | 0.02233 | 0.02110 |
| Amazon-Book | 48 | 0.02158 | 0.02403 | 0.02388 | 0.02044 |

Entries are held-out NDCG@10 for seed 2020. On Yelp at 48 bytes the native head exceeded the independently nominated pooled pipeline by 0.00361, yet pooling its own student weights improved NDCG by a further 0.00166. The upper bounds for native minus same-checkpoint pooling were below zero in all four external cells. This paired comparison separates the benefit of specialized training from the serving decision. The adapter used the target widths, common inventories, fitting-only graph, validation stopping and up to 6,000 teacher and 8,500 student updates with batch size 2,048. Yelp's 96-dimensional student selected the last checkpoint. The original paper used different widths and longer epoch schedules, which limits extrapolation from these fits. [Published-model scores](results/published-quality.csv) · [Paired external bounds](results/published-paired.csv)

## Reproduction and independent checks

The main freeze commitment is `268b225`. It preceded external scoring and includes 1,229 authenticated packed models across 1,760 named entries, plus the smaller-profile and temporal nominations. An independent reviewer reconstructed the primary top-ten metrics from official labels, checked 12,288 sampled user rankings with a separately written decoder, and reproduced simultaneous interval endpoints within $3.3\times10^{-11}$. The two sample packets below have identical lengths and can be decoded independently of LightGCN training. [Freeze audit](results/core-freeze.json) · [Example packets](results/example/expected.json) · [Reproduction commands](reproduction.md)

A separate source export refitted the entire LastFM one-hop, seed-2020 comparison. All three data splits, user roles, calibration, selection and test candidate files matched byte for byte. The checkpoint's maximum absolute weight difference was $4.77\times10^{-7}$ and its stopping NDCG agreed at every check. The refitted layer-minus-pool effects were −0.003629 versus the original −0.003303 at 24 bytes and +0.004162 on both runs at 48 bytes. Some ordered top tens differed. Frozen packet replay and fresh training answer different reproducibility questions. [Independent refit evidence](results/independent-refit.json)
