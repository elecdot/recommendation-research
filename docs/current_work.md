# Current work

**As of 2026-12-01.** The immediate aim is to turn the initial reading and implementation work into a question worth investigating with the supervisor.

## Starting evidence

The researcher's account at charter creation records two pieces of prior work.

- The foundations covered include recommendation and collaborative filtering, embeddings and matrix factorization, Bayesian Personalized Ranking (BPR), negative sampling, data pipelines, and experimental evaluation. An initial MF/BPR learning implementation was completed.
- An initial LightGCN study and a small-scale reproduction were completed. A rigorous baseline comparison, reproduction of published benchmark numbers, and validation on a device remain open. The recorded local software environment is available for follow-up. [LightGCN setup](../environments/lightgcn/README.md)

## Open choices

The application task, device/server split, definition of collaborative structure, method, and review checkpoints are open. Datasets, baseline configurations, candidate sets, target devices, and resource budgets have yet to be selected. At the starting date, the researcher had identified no clear compute bottleneck.

## Next discussion

Use the two reading entry points to identify a trade-off that matters at a particular stage of on-device recommendation.

- For graph collaborative filtering, identify the collaborative information used and which stage performs the graph computation. He et al., SIGIR 2020. [LightGCN: Simplifying and Powering Graph Convolution Network for Recommendation](https://arxiv.org/abs/2002.02126)
- For binary representations, identify where the proposed efficiency benefit arises and what information may be lost. Chen et al., 2025. [BiGeaR++ — Learning Binarized Representations with Pseudo-positive Sample Enhancement for Efficient Graph Collaborative Filtering](https://arxiv.org/abs/2506.02750)

A possible starting point for the discussion is a candidate question that names a device-side operation, the assumptions needed for a paper's result to apply, and a comparison that could change our judgment. After the discussion, record the agreed next step and its rationale here.
