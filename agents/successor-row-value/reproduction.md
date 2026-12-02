# Reproduce the successor-row study

From the research repository root run the following command. It uses the pinned root Python/NumPy/SciPy environment and builds the C++20 executables locally. The shell entry point serializes writes to shared artifacts in each checkout.

```sh
bash agents/successor-row-value/reproduce.sh all
```

The six public downloads comprise the three phase-I discovery archives, the two publisher OTTO files and the seven-day Adressa archive. Data are stored in the ignored artifacts directories. The script verifies each SHA-256 before preparation. It writes models, training-only row forecasts, real serialized packets, ranks and per-refresh byte counts to `artifacts/successor-row-value/`. The full research work, including large optional comparison grids, needs tens of GiB of working disk and runs on CPU. The reported machine was a Core i9-13900H under WSL2. Use one BLAS thread as in the runner. Plots use a temporary Matplotlib 3.10.8 environment. Typesetting additionally needs Pandoc, XeLaTeX and Noto CJK fonts. [Source archives](data.md)

| Runner argument | Function |
|---|---|
| `data` | Verify or fetch public archives and sync the locked Python project. |
| `discovery` | Rebuild the phase-I cloud graphs from raw events, fit the old-domain predictors and reconstruct the old evidence used by this study. |
| `history` | Prepare the external training data and historical fit/calibration banks, using the shipped reference configurations. |
| `select` | Optionally repeat the full development search. It deliberately rewrites the frozen choice files. Run it for both datasets in the order supplied by the script. |
| `confirmation` | Generate the independent test episodes and their data-time cutoffs, build and decode the frozen packets, recompute paired inference, reach and fixed-inventory mechanism tables, and audit the wire. |
| `supplement` | Regenerate the guards, news history comparisons, rolling calibration, hindsight and DEFLATE checks, matched caps, historical-context alternatives, matched row-length ablations and disjoint calendar verification. |
| `checks`, `figure`, `paper` | Run invariant tests, draw PNG/vector figures, or typeset the Chinese report. |

The default run uses the shipped choices. For the full selection audit, start a separate checkout and run these stages in order. This also regenerates the reference contests and supplemental selections. Primary choices were committed as `13b6f4a` before either external test was opened. Adressa's full week is read for the test only after the choices are available. The historical-context follow-up was designed after the official-week analysis. Its disjoint calendar challenge was frozen separately at `f009f8e`. [Protocol](design.md) · [OTTO choices](frozen-otto.json) · [News choices](frozen-adressa.json) · [Disjoint choices](disjoint-choices.json)

```sh
bash agents/successor-row-value/reproduce.sh data
bash agents/successor-row-value/reproduce.sh discovery
bash agents/successor-row-value/reproduce.sh history --reselect
bash agents/successor-row-value/reproduce.sh select
bash agents/successor-row-value/reproduce.sh confirmation
bash agents/successor-row-value/reproduce.sh supplement --reselect
```

## Inspect a real packet independently

Packet captures are length-prefixed on disk for archival access. The four-byte file delimiter is excluded from every method's reported payload. An individual packet carries its policy in the wire header. After a confirmation run, this example extracts a real packet and asks the standalone decoder for a top ten with no global model or dataset access at scoring time.

```sh
.venv/bin/python - <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, "agents/successor-row-value")
from data import ART
from study import binary
from trial import Trial
from selection import locked
import struct, subprocess, numpy as np

t = Trial("otto", "2022-08-28T22", "test")
slot = int(np.flatnonzero(t.q[:,2] >= 3)[0])
group = int(t.groups[slot])
option = t.index[locked("otto")["value"]]
with (t.dir/"packets.bin").open("rb") as f:
    for _ in range(group*len(t.names)+option):
        length = struct.unpack("<I",f.read(4))[0]
        f.seek(length,1)
    length = struct.unpack("<I",f.read(4))[0]
    data = f.read(length)
path = ART/"example-packet.bin"
path.write_bytes(data)
print("downlink bytes",len(data))
subprocess.run([binary("pack"),"--decode",path,*map(str,t.q[slot,3:5])],check=True)
PY
```

## Reading the evidence

- `*-policies.csv` and `*-paired.csv` give absolute quality, actual wire bytes and signed losses. A positive byte saving means the policy named first uses fewer bytes than the comparison policy. `*-origins.csv` and `*-strata.csv` show the calendar and population limits. `*-frontier.csv` is a retrospective envelope over frozen nominees, with selection-adjusted quality bounds. Empirical zero differences are distinct from the encoder's equality proof.
- `*-mechanism.csv` reports high/low activation effects. The `within_*` fields compare outcomes within strata with both sides observed and give user-clustered nominal intervals. `*-reach.csv` and `*-calibration-mechanism.csv` separate reach prediction from signed utility calibration. These are offline diagnostic estimates.
- `*-granularity.csv` crosses the same three scores with whole-only or variable-length increments under the same allocator. The `matched_*` rows hold the risk threshold fixed. `*_prefix_vs_whole` gives the paired result against the matching whole-row policy. The other records use the original incumbent as reference.
- `*-row-depth-audit.csv` compares the decoded sources and row lengths for those fixed probability policies with the stored effective reference rows. `otto-context-vs-whole.csv` compares the contextual signed policy with the calibrated whole-row probability policy over the same refreshes in each OTTO period. Its `two_period_*` columns cover both metrics for each policy and their byte difference in both periods, ten one-sided statements in total.
- `*-guards.csv`, `*-portfolio.csv`, `*-recalibration*.csv`, `*-history*.csv`, `*-hindsight.csv`, `*-compression.csv`, `*-context*.csv`, the disjoint calendar file and `*-paired-cap.csv` contain the other specified follow-ups. The exact chronology and distinctions between primary and exploratory analyses are in the report.
- In the earlier-period table, `pass_both` compares each row with the named reference using the original five-statement critical value. The eight nominees are additionally covered together by the 16-endpoint `all_nominee_*` columns. The two kinds of inference answer different deployment questions. [Earlier-period results](results/disjoint-otto.csv)
- [Run provenance and fingerprints](results/provenance.json) identifies source and data revisions. [Clean-checkout verification](results/clean-audit.json) records the independent reconstruction. To compare another checkout that has regenerated the primary data, packets and analysis tables, pass its repository root to `evidence.py --clean`. The optional `--check-selection` compares development search results. The optional `--check-disjoint` compares all six earlier-period packet streams and their ranks. Add `--release PATH` to compare a complete run of the shipped study with its raw inputs, code, primary and supplemental physical packet streams, tables and figures.

## Independent reconstruction

The first checkout regenerated primary packets at the pre-confirmation revision `13b6f4a`, then regenerated their analysis, reference contests, development grids and the earlier-period transfers. A second checkout began with six original archives and an empty results directory. It resumed at the confirmation stage after an interruption and ran the two datasets independently. The final control implementation used revision `6bf5f40`. The two primary calibration CSVs were verified by reselecting in the first checkout. The second produced the 55 default numerical tables and both figures in PNG and PDF. All matched byte for byte. Sixty-eight additional physical trial records also matched, including their packet streams. Twelve extra development runs independently reconstructed the granularity and context choices for both datasets. [Verification manifest](results/clean-audit.json) · [Trial fingerprints](results/provenance.json)
