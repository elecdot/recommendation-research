# Experiment artifacts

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
