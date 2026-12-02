# When does preserving LightGCN layer information improve compact rankings?

## Question

Suppose the server precomputes graph embeddings and a device scores a given set of candidates. At the same encoded storage budget, when does keeping individual propagation layers improve ranking over combining the layers first and compressing the final vector? Which error explains the difference, and can a method use that information within the same budget?

## Evidence

The opening LastFM experiment used one seed and one propagation layer. Adding the history-item term gained 23 held-out top-ten hits in floating point and lost 7 after layer-wise sign quantization. Encoding the combined vector with two codes gave the highest Recall@10 and NDCG@10 among the compact controls at 24 bytes per vector. This is a starting observation for the agent-led study. [Opening experiment and reproduction](../../experiments/layer-matches/README.md) · [Dated framing note and related work](2026-12-02-lightgcn-questions.md)

The formal comparison has 24 validation-selected LightGCN checkpoints. An independent reviewer reconstructed the exact serving bytes and all ordered top tens for 5,592 development packets. The unrounded score used to search coefficients changed some within-top-ten ordering after query rounding. Nomination uses the transmitted query precision. [Data fingerprints](results/data.json) · [Training records](results/training.csv) · [Encoding and algebra checks](checks.py)

## Judgment

Adding a quantized term can change its scale relative to the same-layer score or change the order it gives candidates near the cutoff. Those explanations favor different remedies. A scalar weight fitted on development data is a useful rival to spending extra bits on a layer. A fused code is the direct deployment comparator. Any resource claim needs an explicit account of the user state, item codes, scales and shared tables required at scoring time.

The agent will choose evaluation methods to match the research question. The starting preference is held-out ranking quality at matched encoded bytes, with agreement with the floating-point ranking as a diagnostic. The study should specify and justify its primary outcome before confirmatory evaluation. Actual byte counts, cross-dataset evidence and controlled mechanism tests can support a phase on their own. Handset measurements can support later claims about device latency or energy.

## Next step

**2026-12-03.** The opening sign reversal disappeared on disjoint users of the same checkpoint. The four benchmark corpora now have 24 backbone fits. The independent forward-time dataset has 59,304 fitting users and 32,748 items, with 1,639 warm users having a novel September target. August has nominated its twelve depth, seed and rate combinations. Complete the main budget-matched nominations, freeze the scoring bytes, then evaluate external users. The separately scoped two-hop published-model challenge and an independent raw-data refit are underway. [Pilot follow-up](results/opening-followup.csv) · [Design and chronology](protocol.md) · [Prior work](related-work.md) · [Reproduction](reproduction.md)
