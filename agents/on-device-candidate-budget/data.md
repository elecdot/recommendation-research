# Public next-click logs

The first experiment uses the same next-item task on three public releases. A target is the next recorded click. At the first click of an observed session a server provides a recommendation packet. The browser can supply subsequent click IDs between refreshes. This simulates prediction from a common observed history. A change in real clicks under a changed display policy would require exposure or intervention evidence.

| Archive under `artifacts/on-device-candidate-budget/raw/` | SHA-256 | Sessions after cleaning | Clicks retained |
| --- | --- | ---: | ---: |
| yoochoose-clicks.zip | `0b7fe252a8fb9327d7063a43f0e993bcdaf130a81c52a188ccd19e99f9c9d839` | 3,512,853 | 11,923,210 |
| retailrocket.zip | `b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191` | 1,756,055 | 2,661,038 |
| globo.zip | `032d4727ab6c6d459f46e5a5ce6684c4fc392c9d47b348b1f04cd72d8affa245` | 1,048,586 | 2,988,090 |

- **YOOCHOOSE.** The organizers released anonymous e-commerce sessions with click time and item ID. Use August and September 2014 from the full click archive. The archive matches the Zenodo file checksum `39edd06da5910dd0d156eaab9b963a99` (MD5). User identity across sessions is unavailable. [Organizers, §2](https://dbs-home-page.s3.amazonaws.com/dbs/papers/recsyschallengeyc2p.pdf#page=1) · [Versioned archive mirror](https://zenodo.org/records/7412233)
- **Retailrocket.** Start from view events in the provider's events.csv. Within each visitor, start a session after a gap exceeding 30 minutes. The unit of resampling can be a visitor. Item properties, cart events and transactions play no role in this experiment. [Retailrocket release](https://www.kaggle.com/datasets/retailrocket/ecommerce-dataset)
- **Globo G1.** Use the hourly click files and the released user and session IDs. The authors removed repeated article views within sessions and sessions shorter than two clicks. That choice affects what a repeat or seen-item suppression rule can achieve. Some raw click times extend beyond the named October collection period. Use explicit UTC cutoffs on actual click times. [Moreira et al., §IV-A](https://arxiv.org/pdf/1904.10367#page=8) · [Author release](https://www.kaggle.com/datasets/gspmoreira/news-portal-user-interactions-by-globocom)

The converter orders events by time within session, coalesces identical simultaneous clicks and ends the usable prefix at the first time assigned to distinct items. This last rule affected 338 YOOCHOOSE sessions, 467 Retailrocket sessions and 18 G1 sessions. Earlier clicks in each session remain available. The converter checks archive hashes and writes counts, schema-ready arrays and timestamps alongside each dataset. [Preparation code](prepare.py)

From the repository root, fetch the pinned-content archives and prepare the data:

```sh
mkdir -p artifacts/on-device-candidate-budget/raw
curl --fail --location --retry 3 --continue-at - --output artifacts/on-device-candidate-budget/raw/yoochoose-clicks.zip https://zenodo.org/records/7412233/files/yoochoose-clicks.dat.zip
curl --fail --location --retry 3 --output artifacts/on-device-candidate-budget/raw/retailrocket.zip https://www.kaggle.com/api/v1/datasets/download/retailrocket/ecommerce-dataset/events.csv
curl --fail --location --retry 3 --output artifacts/on-device-candidate-budget/raw/globo.zip https://www.kaggle.com/api/v1/datasets/download/gspmoreira/news-portal-user-interactions-by-globocom
uv sync --locked
uv run --locked python agents/on-device-candidate-budget/prepare.py yoochoose retailrocket globo
```
