# Experiment artifacts

## EASE model packages on the P drive

The 2026-12-19 archive at `/mnt/p/labs/rec/artifacts/lightgcn-2026-12-19/` holds the 538 serialized CPU model packages from the [EASE granularity study](../agents/ease-market-granularity/README.md). The four archives contain only the original `artifacts/ease-market-granularity/<dataset>/packed/*.npz` files. Some packages retain training adjacency. Keep them private. The original inputs, user splits, reserved users, individual scoring records and other fitted arrays remain in the Linux workspace.

| Dataset | Archive | Files | Restored GiB | Archive GiB |
| --- | --- | ---: | ---: | ---: |
| Brightkite | `ease-market-granularity-bright-packed.tar.zst` | 168 | 0.859 | 0.279 |
| Foursquare | `ease-market-granularity-fsq-packed.tar.zst` | 181 | 6.319 | 2.756 |
| Gowalla | `ease-market-granularity-transfer-packed.tar.zst` | 18 | 0.558 | 0.297 |
| Yelp | `ease-market-granularity-yelp-packed.tar.zst` | 171 | 6.955 | 2.864 |

To restore all four archives, run the following from the repository root on a Linux filesystem with about 15 GiB free. Use a checkout with empty or absent `packed/` directories. Some member names contain colons. The [Git manifest](2026-12-19.sha256) records checksums for the archives and the per-file checksum list on the drive. Extraction refuses to overwrite existing files.

```sh
(
  set -eu
  archive=/mnt/p/labs/rec/artifacts/lightgcn-2026-12-19
  manifest="$PWD/artifacts/2026-12-19.sha256"
  (cd "$archive" && sha256sum --check "$manifest")
  for dataset in bright fsq transfer yelp
  do
    tar --zstd --keep-old-files -xf "$archive/ease-market-granularity-$dataset-packed.tar.zst"
  done
  sha256sum --check --quiet "$archive/packed-files.sha256"
)
```

The report, offline comparison page and [aggregate evidence](../experiments/ease-market-granularity/README.md) can be read without restoring any packages. Directly scoring an archived model requires its package and the corresponding local inputs.

## Other local inputs

As of 2026-12-10, `short-video-co-watch/` holds the KuaiRand-Pure and KuaiRec source archives, extracted inputs, and regenerable event scores and panel arrays. The [reproduction guide](../agents/short-video-co-watch/reproduction.md) gives the source checksums and commands.

## Completed studies on the P drive

The archive is at `/mnt/p/labs/rec/artifacts/lightgcn-2026-12-10/`. The three studies' reports, frozen choices, numerical tables and reproduction scripts are in Git. The archive retains original inputs and fitted or event-level outputs that would otherwise require a new download, training run or replay.

In the original checkout, `layer-matches/layer-matches-replay.tar.zst` is a symlink to the P drive. This also supports the replay runner's default archive path while the drive is mounted.

| File | Size | What to restore it for |
| --- | ---: | --- |
| `layer-matches-replay.tar.zst` | 10.78 GiB | Exact fitted inputs for the 76 published LightGCN result tables. The study runner can read this archive directly. |
| `layer-development.tar.zst` | 4.89 GiB | Additional backbone and quantization-aware training checkpoints, fitted development candidates and selection records. Extract over the replay inputs. Identical files share storage through tar hard links. |
| `source-inputs.tar` | 4.96 GiB | Ten original source files at their repository-relative paths. They cover OTTO, Adressa, YOOCHOOSE, Retailrocket, Globo and both Last.fm 360K releases. |
| `event-records.tar.zst` | 0.18 GiB | Per-query results for the phone-cache and successor-row runs listed in their provenance records, with query and policy mappings for reanalysis. Includes the successor-row selection summaries, one example packet, and the LightGCN pilot logs and independent LastFM refit checkpoint. |

From the checkout root, verify the archives against the [Git checksum manifest](2026-12-10.sha256) and replay the published layer-matching results directly from the drive.

```sh
archive=/mnt/p/labs/rec/artifacts/lightgcn-2026-12-10
manifest="$PWD/artifacts/2026-12-10.sha256"
(cd "$archive" && sha256sum -c "$manifest")
bash agents/layer-matches/reproduce.sh replay "$archive/layer-matches-replay.tar.zst"
```

For a new training run, restore the source files with `tar -xf "$archive/source-inputs.tar"` from the checkout root. For checkpoint analysis, extract both model archives into one fresh Linux directory, in this order.

```sh
models=$(mktemp -d)
tar --zstd -xf "$archive/layer-matches-replay.tar.zst" -C "$models"
tar --zstd -xf "$archive/layer-development.tar.zst" -C "$models"
```

For event-level analysis, extract `event-records.tar.zst` into a separate checkout or empty directory. Its paths begin with `artifacts/`. The archive holds selected outputs. To regenerate full model snapshots, feature banks, serialized packet streams and working directories, follow the [phone-cache](../agents/on-device-candidate-budget/reproduction.md), [successor-row](../agents/successor-row-value/reproduction.md) or [layer-matching](../agents/layer-matches/reproduction.md) reproduction instructions.
