# Reproduce the cache study

Use a Linux x86-64 checkout, uv, a C++20 compiler with binary16 support and the public archives listed in the data record. The reported run used a Core i9-13900H in WSL2, the root project's Python 3.12 environment, NumPy 2.5.5, SciPy 1.18.1, GCC 13.3.0 and a single OpenBLAS thread. All reported quality and byte measurements run on CPU. Plotting uses Matplotlib 3.10.8 in a temporary uv environment. [Data and checksums](data.md) · [Build versions and run fingerprints](results/provenance.json)

## Run from the repository root

```sh
bash agents/on-device-candidate-budget/reproduce.sh all
```

The runner verifies downloads, prepares all three event streams, reconstructs chronological training snapshots, compiles the native encoder/decoder and replays the shipped frozen policies. It then runs the category, repricing, global news freshness and packed-factor studies, rebuilds representative real snapshots independently, and regenerates tables and figures. Raw arrays, packets, build products and event-level outputs stay under `artifacts/on-device-candidate-budget/`. Compact report inputs are written under the study's `results/` directory. Use a separate checkout if comparing a reproduction against the published manifests.

| Stage | Command argument | Outputs |
| --- | --- | --- |
| Download and verify | `data` | Five original archives, cleaned session arrays and time-stamped categories |
| Main experiment | `main` | Raw event ranks for every selected policy, paired effects, coverage, repeat, catalog and elapsed-time strata |
| Additional comparisons | `supplement` | Category and factor competitions, charged metadata, hourly news snapshots, additional calendar blocks |
| Independent repeat and checks | `verify` | Censoring and decoder tests, full reconstruction and byte-for-byte checks on real blocks |
| Draw the figure | `figure` | PNG and PDF of the budget curves |
| Typeset the report | `paper` | Optional standalone Chinese PDF, using Pandoc, XeLaTeX and Noto CJK fonts |

To repeat selection itself, run `data`, then `develop` before `main`. This deliberately rewrites the choice files using development outcomes. The primary 156 rows can be compared with the original `b2ecd75:agents/on-device-candidate-budget/choices.csv` (SHA-256 `47e1a54bbb66c02fa18e43499b64041eb546f2c78c35e93dfa7ee295eb39d8ef`). The extra category, resource-repricing and precision selections have their own files and study chronology. A normal confirmation run loads them directly. The earliest exploratory screens used superseded handling of timestamps and are excluded from reported effects. [Primary protocol](protocol.md) · [Additional comparisons](category-protocol.md)

## Inspect a real serialized recommendation packet

After the main run, the following example picks a query and the winning packet using only saved study outputs. It emits a byte string and starts the standalone decoder with that file and the two observed IDs. The decoder's execution path needs no dataset or model. The example writes temporary files under the ignored artifacts directory.

```sh
.venv/bin/python - <<'PY'
from pathlib import Path
import subprocess, sys
sys.path.insert(0, "agents/on-device-candidate-budget")
import numpy as np
from frozen import read_choices
from run import ART, compile_replay
from snapshots import folder
snapshot = folder("yoochoose", "2014-09-23")
server, layout = read_choices("yoochoose")[1024, "browsed", "routed"]
with np.load(snapshot / "queries.npz") as q:
    row = np.flatnonzero(q["length"] >= 3)[0]
    first, second = map(str, q["item"][row, :2])
config, packet = ART / "example-layout.tsv", ART / "example-packet.bin"
config.write_text(layout.native() + "\n")
exe = compile_replay()
subprocess.run([exe, "--packet", snapshot, config, first, packet, server], check=True)
print("serialized bytes", packet.stat().st_size)
subprocess.run([exe, "--decode", packet, first, second], check=True)
PY
```

## Evidence files

- [Metrics](results/metrics.csv) gives absolute rankings, reachable targets, activated rows, mean wire bytes and request counts for each comparison role. [Effects](results/effects.csv) gives paired differences, cluster intervals and the contribution from targets reachable by one or both policies. Multiply proportions by 100 to obtain percentage points.
- [Strata](results/strata.csv) covers target novelty, training availability and elapsed time at the decision. [Origins](results/origins.csv) reports results by evaluation period. The user/session intervals condition on the observed periods. Calendar-block ranges show temporal heterogeneity.
- [Categories](results/categories.csv), [repriced metadata](results/repriced.csv), [news freshness](results/news_refresh.csv) and [factor precision](results/precision.csv) record the additional tests. The [matched-sample table](results/matched.csv) compares category and hybrid policies directly and aligns the zero-cost sample with the repriced runs. [Two-bit codebooks](results/two-bit-levels.csv) compares three and four levels on identical inventories. [Replication](results/replication.csv) records hashes of independently reconstructed cases. The [run manifest](results/provenance.json) includes event-output hashes for paired inference. [Supplement runs](results/supplement-runs.csv) and [data fingerprints](results/data-provenance.json) identify the other inputs and outputs.

The committed study preserves the original protocol freeze, the first confirmatory run, and a subsequent correction to the two-click local-factor comparator. A new checkout may record a different Git revision for the same byte-identical predictions. The independent reconstruction compares event records as well as aggregate values.

## Clean-checkout verification

At revision `e615c6f` a fresh Python environment and a checkout containing only the five verified raw archives as inputs ran the full `all` command. All 11 numerical CSVs and both figures matched byte for byte. Input, configuration and event-level hashes matched for 116 main/stress runs and the supplemental suites. A second checkout rebuilt development models from the independently prepared arrays and reproduced all four choice files. The [release verification record](results/release-audit.json) contains the fingerprints.

To check a new reproduction using the comparison tool, pass the original and new `results` directories as its two positional arguments. Optionally pass `--development` followed by the study directory of a separate checkout that ran the development stage. [Audit script](audit_release.py)
