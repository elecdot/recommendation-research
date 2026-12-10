# Reproducing the layer-matching study

Run the stages from the repository root. They use the pinned historical LightGCN checkout as a data and implementation reference. Model training and packed evaluation use its locked Python project. The final paired inference uses the root NumPy/SciPy project. [Environment setup](../../environments/lightgcn/README.md) · [Root environment](../../README.md#research-environment) · [Stage entry point](reproduce.sh)

```sh
uv sync --locked
uv sync --project environments/lightgcn --locked
bash agents/layer-matches/reproduce.sh checks
bash agents/layer-matches/reproduce.sh all
```

The historical source revision is `947ca2b3b1d2d3545b114145710cb06c4e57b3d2`. Keep its Git objects in `third_party/LightGCN-PyTorch` as described in the environment setup. Preparation reads the train and test files directly from that revision. The four file pairs, SHA-256 digests and graph sizes are recorded. The separate temporal study uses the public Retailrocket `events.csv` archive at `artifacts/on-device-candidate-budget/raw/retailrocket.zip`. The program verifies SHA-256 `b605e916a9379585d4a0a3f3c76abe7e5be4ed178b73d969e89061a2340ae191` before extracting views. [Benchmark data fingerprints](results/data.json) · [Retailrocket publisher](https://www.kaggle.com/datasets/retailrocket/ecommerce-dataset) · [Archive retrieval command](../on-device-candidate-budget/data.md)

| Stage | Inputs and products |
| --- | --- |
| `data` | Read the pinned splits, make the fitting graph and user roles, and fit the independent cloud retriever. Build calibration and nomination inventories. Mine training-only hard negatives. Prepare the forward-time graph. |
| `backbones` | Train using BPR and exact normalized sparse propagation. Validate every 100 updates. Record each chosen checkpoint and its SHA-256. |
| `development` | Search scoring rules, materialize their actual rows, compile score factors, fit product/scalar codes, compare item-dependent routing, examine precision interventions, replay the earlier model and run label-free spectrum controls. |
| `adaptation` | Fine-tune both families with matched signals and starting opportunities, fit the four-depth challenger, and compile the final layer nominee's transmitted score. |
| `published` | Train the matched-width two-hop backbones and run the pinned BiGeaR++ source sensitivity. Development also includes 64-coordinate one- and three-hop reference runs. |
| `nominations` | Rebuild compact candidate models, compare on nomination users and verify the sealed records. Repeat for a small local profile and August temporal selection. |
| `confirmation` | Rebuild held-out inventories, independently read the frozen bytes, evaluate both candidate sizes, the full catalog, the small profile and the September interval. |
| `analysis` | Recalculate paired user-level estimates, simultaneous bounds, subgroup comparisons and the numerical evidence tables. |
| `figures`, `paper` | Render standalone figures with Matplotlib 3.10.8 and the English report with Pandoc and XeLaTeX. |

The historical lock selects PyTorch 2.11.0+cu128, NumPy 2.5.5 and SciPy 1.18.1. Training ran on an RTX 4060 Laptop GPU, with TF32 matrix multiplication disabled. The host is an Intel Core i9-13900H running WSL2. The CPU nomination sweep compiles a small C++17 ranking kernel with `g++ -O3 -ffp-contract=off`. It defaults to three independent workers and one BLAS thread per worker. Cloud retrieval uses four BLAS threads for the benchmark corpora and two for the temporal source. `LAYER_MATCHES_JOBS` sets the worker count. `LAYER_MATCHES_DEVICE=cpu` selects a CPU training backend.

The original run wrote graphs, models, issued packet fingerprints and per-user outcomes under `artifacts/layer-matches/study/`. The `all` command makes an independent fit under `artifacts/layer-matches/independent/`. An absolute `LAYER_MATCHES_ARTIFACTS` selects another location. It registers its own validation choices before test, regenerates the evidence, and compares its paired effects against the reported ones. An independently trained LastFM checkpoint differed at floating-point roundoff even though its stopping curve was identical. Training hashes identify particular fits. Every named finalist's SHA-256 identifies the actual layout, query buffer, item buffer and decoder tables. The checkpoint and selection files keep resumable units of work.

For exact-input replay use the fitted-payload archive on the P drive. The command checks its SHA-256 and extracts into a fresh directory. It re-evaluates the held-out interactions using the original committed nominations and saved candidate inventories, then reconstructs the statistical tables and figures. The replay defaults to CPU. It writes both a comparison of the paired estimates and a field-by-field comparison of every published CSV to the new directory. The archive contains fitted model and data inputs. Per-user outcome files are reconstructed by the replay. A fresh checkout can also regenerate fitted inputs from the pinned sources with the separate `all` command. [Archive and SHA-256](results/replay-bundle.json) · [Archive location and restore commands](../../artifacts/README.md)

```sh
bash agents/layer-matches/reproduce.sh replay /mnt/p/labs/rec/artifacts/lightgcn-2026-12-10/layer-matches-replay.tar.zst
```

The follow-ups use the same study environment. `depth_residual.py` substitutes raw or predicted depths. `depth_compile.py` compiles the specific four-depth score and decomposes its residual. `query_readout.py` holds the compiled item bytes fixed and refits the prepared user query. Each has explicit fitting or nomination, evaluation and analysis stages. The corpus, seeds, registered choices, model hashes and input roles appear in the corresponding manifests. For a 256-candidate block, the queries fitted by ridge regression use the same 256 bytes as the uncorrected factor. The 256-item proxy per profile and any factors used to prepare that query reside on the server. [Follow-up chronology](protocol.md) · [Registrations](frozen/)

The delivered archive is 11,572,693,633 bytes. Its 2,133 input files expand to 18,051,797,203 bytes, plus space for the regenerated outputs. The release audit started the core evaluation in a clean directory, added the later registered inputs from the final archive, replayed those stages there, and verified every input against the original by SHA-256. All 76 published CSVs were rebuilt, including their 747 paired-effect comparisons. The maximum difference across all published fields was $4.45\times10^{-16}$. Sample packet bytes and all five PNG figures agreed exactly. [Per-table differences](results/replay-verification.json) · [Input tree and byte count](results/replay-input-verification.json)

The primary reference scorer decodes the transmitted user and item representations and accumulates dot products in float64. Candidate IDs break ties. A separate decoder reads complete example blocks from their headers with no access to the graph or the full-precision item table. The audit hashes all issued blocks for primary contestants and reconstructs exact rankings on a systematic subset. Ranking agreement and byte counts are checked independently on the development inputs. The experiment measures encoded payload and ranking quality at the device-scoring boundary. Handset time and energy require separate measurements.

The published-model stage downloads `src/model.py` from the authors' immutable revision into the ignored artifact directory and verifies SHA-256 `a510ec0fb92478aa9e041930d05eee029b53884b74e90aba4cbb91276e89d553`. Alternatively, set `LAYER_MATCHES_BIGEAR_MODEL` to a previously downloaded copy of that file. The adapter supplies its graph and uniform unseen-item sampler and selects using validation users. [Pinned model source](https://github.com/QueYork/BiGeaR-SS/blob/5730af066d183486066029b25c1df1c6958f83b0/src/model.py)

The separate Last.fm 360K challenge uses the author-maintained, artist-by-listener HDF5 conversion. Set `LAYER_MATCHES_MUSIC_SOURCE` to an existing copy, or let the preparation step download it and verify its SHA-256. The original archive and its published member MD5s were also checked. For nine sampled listeners, all 428 artist play counts agreed after combining raw entries with the same artist name. Please credit Last.fm and Òscar Celma when reusing this source. [Provider record and terms](https://zenodo.org/records/6090214) · [Processed release](https://github.com/benfred/recommender_data/releases/tag/v1.0) · [Source checks](results/music-source.json)
