# What should a phone cache between recommendation refreshes?

## Question

A server sends ranked item IDs to a phone. Before the next refresh, the phone observes new interactions. Given a fixed cache size, when should it store more candidates, richer information for reranking, or a long ID list with extra detail for selected items?

On 2026-12-01, elecdot commissioned an independent study with the depth expected of a strong publication. The cache question is the agent's starting point. The agent owns the choice of ideas, methods and experiments, including pivots within the thesis scope. elecdot accepted a substantive phase that changes a research decision, including a well-tested finding in favor of a simple method. [Research charter](../../docs/01_research_charter.md)

The initial compute budget is elecdot's local RTX 4060 Laptop GPU. On 2026-12-01, the host reported 8,188 MiB of GPU memory with `nvidia-smi --query-gpu=name,memory.total --format=csv`. GPU access in this session required running on the host, where the LightGCN environment completed a CUDA tensor sum with PyTorch 2.11.0+cu128. Chronological replay and sparse item-transition baselines can start on CPU. If a comparison that could change the conclusion exceeds local capacity, use its measured peak memory and runtime to size a request for additional compute.

## Evidence

- The study now has reproducible timestamped session data for YOOCHOOSE, Retailrocket and Globo G1. G1's authors removed repeated article views when constructing their release. Whether an observed item may be shown again is a study condition with direct consequences for the comparison. [Data and checksums](data.md) · [Session baselines](baselines.md)

- Prior work has measured how pruning item neighborhoods affects prediction coverage, allocated embedding space across items and reranked cloud shortlists using local behavior. A contribution here must explain a decision that these comparisons leave open. [Closest work](related-work.md)
- The pinned LightGCN reader loads user and item IDs from the Gowalla train and test files. These can support a static ranking comparison. A study of behavior between refreshes needs event times. [Pinned data reader](https://github.com/gusye1234/LightGCN-PyTorch/blob/947ca2b3b1d2d3545b114145710cb06c4e57b3d2/code/dataloader.py#L233-L270)
- YOOCHOOSE records timestamped clicks within anonymous sessions. It supports replay from a session prefix. MIND records displayed news and click labels at the impression level. Its published split constructs the history field from earlier weeks. A replay on MIND could recover fresher signals from strictly earlier labeled impressions, subject to checking that enough users have repeated impressions. These logs support claims about predicting recorded behavior. Measuring the effect of a different display policy on clicks would require other evidence. [YOOCHOOSE, §2](https://dbs-home-page.s3.amazonaws.com/dbs/papers/recsyschallengeyc2p.pdf#page=1) · [MIND, §3.1](https://aclanthology.org/2020.acl-main.331.pdf#page=4)

## Judgment

Start with the stored recommendation state. Count serialized IDs, representations, lookup tables and method-specific parameters. If extra candidates require display assets, include their incremental cost. Hold refresh times fixed across alternatives. If an extra refresh is feasible at comparable traffic, compare that option. Account for peak working memory and refresh traffic separately. Support phone latency or energy claims with measurements of the relevant operation on the named device.

In the opening replay, give every method the same earlier browsing events, assuming those events are observable independently of the proposed display. Specify what the phone can do with an observed item that has no cached features. A longer server list can improve coverage while leaving its first *K* items identical. For single-target events, keep off-cache targets in the denominator and report coverage, overall top-*K* hit rate and hit rate among covered targets. Coverage bounds what even a perfect reranker could achieve.

Compare encodings on identical candidate IDs, replay the same events with and without fresh history, then vary the pool size at fixed encoding. Compare matched-byte alternatives including server order, a repeat/recency rule and a small item-transition table. If gains appear to come from preserving collaborative structure, identify the relation, such as item-to-item transition frequencies learned from prior sessions. Measure how well the stored representation retains that relation and disrupt it while keeping candidates, bytes and access to recent clicks fixed.

## Next step

**Primary evidence, 2026-12-01.** Across the 18 confirmation blocks, the paired fresh Hit@10 differences at 1 KiB with browsed-item redisplay were +5.77 percentage points on YOOCHOOSE, +0.34 on Retailrocket and +2.71 on G1. An independent reconstruction from event-level files reproduced the five distinct primary intervals. Use the additional category comparison and resource-matched retuning to challenge these results. An audit identified a cache-key error in the two-click packet-specific factor comparator. Its results require a corrected rerun. [Primary effects](results/effects.csv)

**Confirmation handoff, 2026-12-01.** Development found that locally redisplayable clicks can reverse the apparent advantage over a static packet on Retailrocket. Two-hop candidate expansion and stronger, packet-specific factors also changed the comparison. The primary margin, 18 held-out blocks, two availability settings and controls are frozen. Run the selected layouts on the held-out blocks, decompose gains and losses, and assess the decision against the prespecified margin. [Protocol](protocol.md) · [Chosen layouts](choices.csv)

**Handoff, 2026-12-01.** Begin with chronological session replay. Freeze training, item eligibility and the server order at their respective cutoffs. Measure the coverage ceiling and a simple local update against the server list at different times since refresh. A binding ceiling motivates work on candidate selection. Reordering gains on identical candidates justify investigating which collaborative information preserves them. If prior work or the diagnostic undermines this premise, record why and pursue a more consequential question.

Use the exploratory results to choose a plausible budget and refresh cadence, a strong deployable baseline and an effect large enough to change the decision. Freeze the comparison before testing on an untouched period or independent setting, with paired uncertainty estimates across users or sessions. Follow a credible improvement through implementation and comparison. An imprecise null or a first win calls for a test that would distinguish the remaining explanations.

At close, deliver a paper-style report and reproducible experiments. Explain the motivation, method, choice the result changes, strongest alternative explanation tested and conditions under which the judgment could reverse. Preserve commands, data and code versions, configurations and limitations so another researcher can challenge it.
