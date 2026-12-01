# What should a phone cache between recommendation refreshes?

## Question

After a server sends a ranked list, what collaborative information earns its bytes when the phone observes fresh browsing events? On 2026-12-01, elecdot commissioned an independent, publication-standard study and accepted a consequential positive or negative phase as an outcome. The cache question was the agent’s starting choice. Smartphones motivate the system boundary. The experiment measures encoded recommendation state and next-item prediction. [Research charter](../../docs/01_research_charter.md)

## Evidence

Read the [standalone research report](report.md) or its [printable PDF](report.pdf) for the decision, methods, primary evidence and limits. The 18 held-out blocks in three public click logs yielded 323,700 predictions after at least one fresh observation. The five primary contrasts, controls and 1-point practical margin were frozen before confirmation in `b2ecd75`. An independent reviewer reconstructed all five paired effects and simultaneous intervals from event records. [Frozen protocol](protocol.md) · [Primary effects](results/effects.csv) · [Figure](results/budget-curves.png)

The code serializes and decodes conditional successor lists, global or packet-specific factors and inexpensive list baselines. Follow-up tests charge display metadata, refit news models hourly, permit a locally observable category and physically pack source and destination factors at different bit widths. A clean checkout reproduced all 11 numerical tables, both figures and the event-output fingerprints. A separate development run regenerated all four selection files. [Release audit](results/release-audit.json) The two-click factor-cache correction and its rerun are documented in the report. [Reproduction instructions](reproduction.md) · [Additional protocol](category-protocol.md) · [Replication evidence](results/replication.csv) · [Related work](related-work.md)

## Judgment

An event-level follow-up counts the hits recovered and lost by consulting the same packet and bounds the gain from a session-wide switch. These observations motivate testing what the server can predict at refresh. [Paired hit changes](routing-hit-changes.md)

At a 1 KiB cap with recently browsed items eligible for display, the selected sparse packet adds 5.77 percentage points of fresh Hit@10 on YOOCHOOSE and 2.71 on G1. Retailrocket gains 0.34 points with a simultaneous 95% upper bound of 0.64. Its simple ten-ID list and recent history occupy 68 bytes. In the packet-only Retailrocket case, expanding the flat server list accounts for much of the advantage over a single-hop shortlist. The remaining 1.06-point gain has an interval spanning the chosen decision threshold. Amount of per-item presentation data and cloud freshness can materially change a recommendation-system decision. [Budget and resource comparisons](results/metrics.csv) · [Repriced layouts](results/repriced.csv) · [Hourly news update](results/news_refresh.csv)

## Next step

**Handoff, 2026-12-01.** The offline phase provides evidence for thesis adoption. elecdot owns that decision. If adopted, prototype the target application's actual redisplay and refresh contract. Measure the bytes accompanying an additional displayable item, decoder peak memory, latency and energy on the intended phone. Compare against history-aware IDs and the strongest affordable cloud refresh under the same contract. Reopen the design choice if the application supplies other information, its item costs fall in another regime, or its quality threshold differs from one hit per 100 fresh predictions. The local RTX 4060 Laptop GPU was available. The reported experiments used the CPU and required no additional allocation.
