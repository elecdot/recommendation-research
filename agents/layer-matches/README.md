# When does preserving LightGCN layer information improve compact rankings?

## Question

Suppose the server precomputes graph embeddings and a device scores a given set of candidates. At the same encoded storage budget, when does keeping individual propagation layers improve ranking over combining the layers first and compressing the final vector? Which error explains the difference, and can a method use that information within the same budget?

## Evidence

The opening LastFM experiment used one seed and one propagation layer. Adding the history-item term gained 23 held-out top-ten hits in floating point and lost 7 after layer-wise sign quantization. Encoding the combined vector with two codes gave the highest Recall@10 and NDCG@10 among the compact controls at 24 bytes per vector. This is a starting observation for the agent-led study. [Opening experiment and reproduction](../../experiments/layer-matches/README.md) · [Dated framing note and related work](2026-12-02-lightgcn-questions.md)

## Judgment

Adding a quantized term can change its scale relative to the same-layer score or change the order it gives candidates near the cutoff. Those explanations favor different remedies. A scalar weight fitted on development data is a useful rival to spending extra bits on a layer. A fused code is the direct deployment comparator. Any resource claim needs an explicit account of the user state, item codes, scales and shared tables required at scoring time.

The agent will choose evaluation methods to match the research question. The starting preference is held-out ranking quality at matched encoded bytes, with agreement with the floating-point ranking as a diagnostic. The study should specify and justify its primary outcome before confirmatory evaluation. Actual byte counts, cross-dataset evidence and controlled mechanism tests can support a phase on their own. Handset measurements can support later claims about device latency or energy.

## Next step

**2026-12-02.** The proposed goal is ready for elecdot to set with `/goal`. The study will establish where earlier work already answers the question, then test whether the pilot survives strong, fairly tuned baselines on independent data. A reviewable report should connect the motivation and nearest prior work to the design, reproducible results, rival explanations, uncertainty and limits. A method that improves the quality–storage trade-off can justify a substantive phase. A negative phase should identify the conditions under which fusion suffices and bound the practically meaningful gain that separate layer codes could still deliver. The pilot leaves both outcomes open.
