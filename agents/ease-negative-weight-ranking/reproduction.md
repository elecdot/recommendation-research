# Reproducing the negative-weight ranking study

Run from the repository root. The study uses the root uv project with CPython 3.12.16, NumPy 2.5.5 and SciPy 1.18.1. The C++17 top-k evaluator and nonnegative coordinate solver build locally with GCC 13.3 and OpenMP. This run used an Intel Core i9-13900H under WSL2 with up to eight threads per compute stage. Ridge inversion uses double precision and saves single-precision scoring coefficients. The study makes offline ranking claims.

## Inputs

The `fetch` stage restores the public inputs below in `artifacts/ease-negative-weights/` and checks SHA-256 before placing each file in its final location. It can also verify existing copies. GroupLens archives matched the independently published TensorFlow Datasets hashes. The local TLS chain for GroupLens failed verification in the study environment, so the two ZIP downloads were accepted only after checking their bytes against those pinned hashes. The author CSVs matched their OSF release metadata. [MovieLens checksums](https://raw.githubusercontent.com/tensorflow/datasets/master/tensorflow_datasets/url_checksums/movielens.txt) · [AbsEASE release metadata](https://api.osf.io/v2/nodes/bjmuv/files/osfstorage/664784a82eacc4a6240970f8/)

| File | Source | SHA-256 |
| --- | --- | --- |
| ml-1m.zip | [GroupLens](https://files.grouplens.org/datasets/movielens/ml-1m.zip) | a6898adb50b9ca05aa231689da44c217cb524e7ebd39d264c56e2832f2c54e20 |
| ml-20m.zip | [GroupLens](https://files.grouplens.org/datasets/movielens/ml-20m.zip) | 96f243c338a8665f6bcc89c53edf6ee39162a846940de6b7c8c48aeada765ff3 |
| beer-author.csv | [Spišák et al., BeerAdvocate](https://osf.io/download/93r2q/) | 37c9b7fb9e9690856ae5d3d2d134518e1bf0197b98ebc0f1a8f9205cf5de8894 |
| yelp-author.csv | [Spišák et al., Yelp2018](https://osf.io/download/jg4s6/) | 071dd2dcc49a0502484e84108c072d76b2c16969f9bc7101c1d9cda0e515ef86 |

The Yelp preprocessing cross-check also reads the two public split text files at LightGCN-PyTorch revision `947ca2b3b1d2d3545b114145710cb06c4e57b3d2`. It compares every training interaction and the held-out user memberships with the authors' CSV. The fetcher reuses the existing checkout under `third_party/LightGCN-PyTorch/` when present. Otherwise it restores the required text files under the artifact directory's `lightgcn-source/`. Gowalla uses the two text files at that same revision. [Yelp source files](https://github.com/gusye1234/LightGCN-PyTorch/tree/947ca2b3b1d2d3545b114145710cb06c4e57b3d2/data/yelp2018) · [Gowalla inputs and design](external-protocol.md)

For the geographic follow-up, put `entity_list.txt`, `relation_list.txt` and `kg_final.txt.zip` from KGAT revision `c03737be46ac26a0b5431efe149828e982ffbbfb` in the artifact directory's `kgat-yelp/` subdirectory. The geographic loader verifies all three digests and the LightGCN original-business-ID mapping. The KGAT relations for city and state are 0 and 16. Only a business with both labels is assigned to a market. [Pinned KGAT files](https://github.com/xiangwang1223/knowledge_graph_attention_network/tree/c03737be46ac26a0b5431efe149828e982ffbbfb/Data/yelp2018) · [Geographic loader and cohort](city.py)

## Commands

```sh
uv sync --locked
study=agents/ease-negative-weight-ranking
bash "$study/reproduce.sh" fetch
bash "$study/reproduce.sh" prepare
bash "$study/reproduce.sh" check
bash "$study/reproduce.sh" validate
bash "$study/reproduce.sh" controls
bash "$study/reproduce.sh" test
bash "$study/reproduce.sh" followup
bash "$study/reproduce.sh" review
bash "$study/reproduce.sh" external
bash "$study/reproduce.sh" snapshot
bash "$study/reproduce.sh" paper
```

For a fresh comparison with the versioned tables, set `EASE_RESULTS_DIR` to an empty directory before these commands. `EASE_ARTIFACT_DIR` selects the source and fitted-matrix directory. Validation caches each completed ridge and its candidate grid for resumption. The default results directory holds the tables accompanying the report. Large, regenerable matrices and test-user metric arrays live in the ignored artifact directory. Reusing an artifact directory assumes the same code, input checksums and split. The data extent and exact user counts are in [splits.json](results/splits.json). The fitting and evaluation design are in the [protocol](protocol.md).

The pilot and its primary-source comparison were recorded at `034dbbd`. The primary scoring protocol and numerical reference checks were recorded at `97b4284`. Commit `d0558f6` freezes 249 named choices across nine fitting and evaluation settings. Regenerating those choices from 53 adjudicated validation tables reproduced SHA-256 `3a25d8bcac0d5cff66c69c793da8c61101c491a101131f521a0d7ef18b2000d0` before running the main test. The later 1M residual transplant and additive log-popularity challenge are labeled as sensitivities in the protocol. The initial coarse and refined tables are in [validation](results/validation). The [finalists](results/final-validation) include the additional validation users.

The prospective Gowalla protocol and analysis programs were versioned at `38a2924`. The primary model, direct graph, and nonzero challengers were locked at `ea7ddf2` before opening the external test. The single external sample produced 7,465 user-level records for each frozen rule. [External results](results/gowalla/external-test.csv) · [Numerical verification of the five external ridge fits](results/gowalla/stationarity.csv)

The release keeps the four original source packages, geographic metadata, binary split matrices, user and venue orderings, individual test results, and the key model banks. Compressed sparse banks are indexed by the full study catalog with **history items in rows and candidates in columns**. MovieLens dense banks store the transpose for blockwise scoring. The bank inventory records the orientation of every retained file. Other dense ridge and Gram matrices are working caches and can be regenerated by the validation stages. Exact event hashes describe this run's artifacts. On other BLAS builds, compare ranking metrics and use the numerical checks for floating-point tolerance. [Selected model banks](results/selected-banks.csv) · [Individual-result checksums](results/event-sha256.txt)

On 2026-12-10, removing 48 regenerable Gram, ridge and two-hop working files reclaimed 94.42 GiB in the original checkout. The study artifact directory occupied 3.84 GiB afterward. All 12 source inputs, eight selected model banks and 53 event or user-order files passed their SHA-256 checks after cleanup.

For a quick integrity check of the archived scores, run from the repository root:

```sh
study_dir="$PWD/agents/ease-negative-weight-ranking"
(cd artifacts/ease-negative-weights && sha256sum --quiet -c "$study_dir/results/event-sha256.txt")
```

## Comparability with the original results

- MovieLens-20M follows the original positive threshold, five-rating filter, sorted user-ID permutation, catalog restriction and within-user holdout seed. The order for breaking score ties is a fixed random permutation of movie IDs. Recall is available both with all held-out positives in the denominator and with the denominator capped at the ranking cutoff. [Liang et al. preprocessing and metrics](https://github.com/dawenl/vae_cf/blob/master/VAE_ML20M_WWW2018.ipynb)
- The Yelp CSV has 4,490 validation and 13,468 test users. The preprocessing notebook prints these counts. The authors' repository overview lists smaller user counts, although its interaction totals agree with the release. The scored population here comes from the released rows. [Upstream preprocessing notebook](https://github.com/matospiso/recsys24-abs-ease/blob/041eb644707b42d48b0207e1093d12eaac804641/preprocessingYelp.ipynb)
- In BeerAdvocate, 4,660 rows repeat a user–item pair. Resolve repeated ratings by latest timestamp, with source order deciding tied timestamps, before splitting targets. All primary metrics use binary held-out positives. Both known likes and known dislikes are ineligible. The authors' signed NDCG credits likes, penalizes dislikes and uses all held-out positives for ideal DCG even beyond the cutoff. These differences affect absolute metric levels. [Original evaluation code](https://github.com/matospiso/recsys24-abs-ease/blob/041eb644707b42d48b0207e1093d12eaac804641/evaluation.py)
