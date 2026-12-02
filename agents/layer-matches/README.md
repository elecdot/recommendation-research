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

**2026-12-02.** The original checkpoint's binary sign reversal disappeared on disjoint users while keeping the model and catalog fixed. First development nominations favored pooling at both rates. The current challengers include four separately trained depth codes, continued adaptation, a score compiler for the actual layer nominee, and item-specific bit allocation. Complete and freeze the remaining nominations before opening external rankings. A distinct pre-August Retailrocket graph will also test recipe transfer into September. [Pilot follow-up](results/opening-followup.csv) · [Design and chronology](protocol.md) · [Prior work](related-work.md) · [Reproduction](reproduction.md)
