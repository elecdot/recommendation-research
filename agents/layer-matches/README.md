# Should a device keep separate LightGCN layers?

[Read the study (PDF)](report.pdf) · [Read the Markdown report](report.md) · [Reproduce the experiments](reproduction.md)

We study fixed-candidate scoring with server-prepared user and item representations. The device receives the same candidates and an encoded query under each policy. The primary comparison counts every byte in the packet and evaluates held-out NDCG@10. Tests with compact user profiles, revised inventories, a trained BiGeaR++ reference and two additional graph releases probe where the decision changes.

## Results for choosing a representation

- **Start with a well-trained pooled item representation at these rates.** At 24 and 48 item bytes, validation-nominated layer-aware models lost all eight primary comparisons on 42,152 Yelp2018 and Amazon-Book users. The largest simultaneous 95% upper bound for their gain was 0.000181 NDCG@10. A separate 30,653-user cohort confirmed the decision at the prespecified 0.0015 margin. [Primary effects](results/external-256-paired.csv) · [Additional users](results/disjoint-paired.csv)
- **Use available layers selectively.** With both binary one-hop codes already present, adding the candidate-audience term improved NDCG by 0.00657 on Yelp and 0.00207 on Amazon. Four 32-bit item depth codes also contained information beyond a linear prediction from a pooled item on three-hop Yelp. Changing a readout with an existing representation and paying to transmit that representation are distinct decisions. [Cross-term effects](results/mechanism-bounds.csv) · [Controlled depth substitutions](results/depth-source-paired.csv)
- **Fit the query to the item codes the device actually decodes.** On three new Yelp seeds, refitting only the 256-byte query reduced the raw four-depth advantage over its own 24-byte-per-item compilation from 0.001163 to 0.000311 NDCG. The simultaneous interval for the remaining gap was [0.000072, 0.000550]. The fitting proxy contained 99.34% of the official shortlist. The benefit was less certain for items outside that proxy. [Decoder-aware calibration](query_readout.py) · [Held-out effects](results/query-refit-paired.csv)
- **Match validation to the intended inventory and training.** On the same 4,096 Yelp users, transferring one-hop, 48-byte choices to the full catalog favored layers by 0.001857. Selecting both methods for the catalog changed that to −0.000621. In the published BiGeaR++ comparison the native head beat an independently trained pooled rival on Yelp at 48 bytes, then lost by 0.001660 to pooling its own student weights. [Inventory experiment](results/catalog-reselected-paired.csv) · [Author-source experiment](results/published-paired.csv)

## Evidence and handoff

| Question | File |
| --- | --- |
| What was specified before each test, and which follow-ups used earlier outcomes? | [Protocol and chronology](protocol.md) |
| What did prior work establish about cross-layer matching and compact representations? | [Primary-source comparison](related-work.md) |
| Which user/item choices and tests produced the figures? | [Validation registrations](frozen/) · [Numerical tables and figures](results/) |
| Can I decode either primary packet independently? | [Example packets and expected rankings](results/example/) · [Decoder](deployment.py) |
| Where did the study start? | [Opening question, 2 December 2026](2026-12-02-lightgcn-questions.md) · [Original pilot](../../experiments/layer-matches/README.md) |

The serving result applies to ranking a common candidate inventory with a prepared local query. The primary intervals condition on the fitted graphs and training seeds. Persistent-device memory, phone latency, energy and online user response are separate endpoints.
