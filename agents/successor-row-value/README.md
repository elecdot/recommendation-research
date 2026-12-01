# Which successor rows earn their bytes at refresh?

## Question

On 2026-12-01, elecdot chose to prioritize reducing the bytes sent per synchronization while preserving both Hit@10 and NDCG@10. Ranking quality at a fixed 1 KiB cap is the secondary comparison. The server must choose what to send from information available at refresh. The phone receives subsequent browsing events and uses the packet to predict the next item. A useful outcome is a validated selection rule or a well-supported boundary on when a simple rule suffices. [Research charter](../../docs/01_research_charter.md)

## Evidence

On the original Retailrocket confirmation events with redisplay, the simple list used 48 downlink bytes against a mean of 1,002.59 for the routed reference. Its observed losses were 0.344 percentage points of fresh Hit@10 and 0.001703 of fresh NDCG@10. The two systems used different server generators. Phase I's one-point threshold priced the engineering value of a gain. Its 0.003 NDCG cutoff screened pruning variants on development data. [Measurements](../on-device-candidate-budget/results/metrics.csv) · [Paired effects](../on-device-candidate-budget/results/effects.csv) · [Phase I protocol](../on-device-candidate-budget/protocol.md)

The existing same-packet experiment distinguishes a row being activated from its use recovering a hit or displacing one. Those retrospective outcomes motivate testing whether either quantity is predictable at refresh. The previous 18 confirmation blocks now serve as development evidence. [Paired hit changes](../on-device-candidate-budget/routing-hit-changes.md)

## Judgment

Use a deployable, development-selected 1 KiB reference frozen for each declared information setting. For the mechanism comparison, give the policies the same cloud ranking, initial displayed top ten, redisplay rules and sequence of later observations. Compare value-based selection against storing the most frequently reached rows, the earlier pruning rule and the cheapest simple policy that satisfies both quality constraints. Holding the candidate inventory fixed tests what a row contributes. Repacking the real bytes tests what it costs to keep that row in place of another row or item.

Evaluate ranking after at least one new click has been observed since refresh. The analyst's primary working margins are **0.0025 absolute Hit@10** (one hit per 400 predictions) and **0.001 absolute NDCG@10** on its 0–1 scale. Freeze the policy and reference before confirmation. Count a saving as quality-preserving only if paired one-sided confidence bounds jointly support both loss limits at 95% confidence. Report byte savings with uncertainty, the zero-loss case and sensitivity to tightening or relaxing each limit. A deployment-supplied tolerance can replace the working point before the independent test is examined.

Measure actual serialized downlink bytes per refresh, including headers and method-specific state, with the usual 1 KiB per-packet persistent-state cap including the common history buffer. Price every issued refresh, including those followed by no useful local update. Document any sessions the publisher removed before release. For the secondary comparison, reinvest saved bytes under the same cap and report the achieved payload and both quality metrics.

## Next step

**Handoff, 2026-12-01.** Use earlier snapshots to estimate how often each possible source will be observed and how its successors change the fallback ranking. Reconstruct plausible unsent rows as well as those selected previously. Test whether this predicts value beyond frequency and existing pruning. Lock the selection and calibration procedure before evaluating a new log or untouched time blocks. OTTO's timestamped sessions are the first external candidate. A full deliverable includes a standalone report, reproducible packet encoders and evaluations, and a thesis decision with its conditions for reconsideration. [OTTO publisher's dataset description](https://github.com/otto-de/recsys-dataset)

The source review found earlier Markov-state pruning and prefetch utility rules that make frequency-weighted marginal gain an essential baseline. The new design also includes a lossless compilation of the reference table. [Closest work](related-work.md) · [Comparison design](design.md)

**Development handoff.** A model-free decoder can retain the ordered first ten fallback items (fifteen when suppressing the five observed IDs) and send source-keyed successor lists. The exact-encoding baseline materially reduces bytes in all three discovery logs. OTTO training-period experiments therefore compare each row-selection policy to this baseline and to individually tuned frequency, conditional probability mass and legacy pruning. The official test packet choices are frozen separately. [Design](design.md)

**Confirmation freeze, 2026-12-02.** OTTO calibration nominated a simple adaptive prefix rule using predicted access and target probability mass, and a signed full-row utility rule. Their mean payloads were 458.49 and 458.60 bytes on the calibration sample. The news log nominated reach-based prefix selection and signed-utility whole-row selection. Calibration is not the new-log finding. The full packet roles and primary confidence test are recorded before reading the external confirmation events. [OTTO decisions](frozen-otto.json) · [News decisions](frozen-adressa.json)

**News confirmation.** Both primary Adressa nominees exceeded the two loss margins. A subsequent history-only control also surpassed the original target when it promoted recently browsed articles. The on/off mechanism contrast holds the history rule fixed; the cheap-system comparison must let the history-only policy compete. Additional gates, calibration-daypart coverage and equal-history overlays address this distinction. [Primary news comparisons](results/adressa-policies.csv) · [Follow-up specification](design.md)

**OTTO confirmation, 2026-12-02.** Both frozen nominees satisfy both quality limits on the official test week. The simple expected-transition-mass rule uses 468.54 downlink bytes per issued refresh. The signed-value rule uses 469.13. A separate equal-cap comparison gives signed utility a small quality advantage. Independent reconstruction verified all 15 external blocks. An anchor-specific historical-replay estimator and an earlier, disjoint OTTO period are explicitly secondary challenges. [OTTO measurements](results/otto-policies.csv) · [Paired differences](results/otto-paired.csv)
