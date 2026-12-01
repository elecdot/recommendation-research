# Which hits change when the phone uses a successor row?

This retrospective diagnostic uses the released event records at revision `827d008`. It compares two decoders on the **same 1 KiB packet**, with browsed items eligible for redisplay and at least one fresh click since synchronization. Both see the same history and can reach the same targets. One consults the successor row of the latest click. The other uses the packet's history and fallback order with routing disabled. The denominator is every fresh prediction in the 18 original confirmation blocks. [Protocol](protocol.md) · [Frozen choices](choices.csv) · [Event fingerprints](results/provenance.json)

| Log | Fresh predictions | Predictions activating a nonempty row | Hits recovered by routing | Hits lost by routing | Net Hit@10 gain (pp) | Extra hits available to a hindsight switch, per event / per session (pp) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| YOOCHOOSE | 246,586 | 122,853 | 19,575 | 5,351 | 5.77 | 2.17 / 1.62 |
| Retailrocket | 20,668 | 7,476 | 231 | 73 | 0.76 | 0.35 / 0.32 |
| Globo G1 | 56,446 | 25,720 | 2,446 | 916 | 2.71 | 1.62 / 1.48 |

The ceiling is the improvement **over always using the transmitted rows** on these recorded histories. Let $W_s$ and $L_s$ count hits recovered and lost in session $s$, and let $N$ count fresh predictions. A switch with access to every target can recover all losses, adding $100\sum_s L_s/N$ percentage points. If it must choose one setting for the entire session, it can add $100\sum_s\max(0,L_s-W_s)/N$. The best hindsight session choices recover 4,002, 66 and 835 additional hits, respectively. These bounds apply only to switching between the two existing rankings with the inventory fixed. Replacing a row or spending its bytes on another candidate changes the available rankings and needs a separate experiment.

Every observed hit change occurred on an activation. Per 100 activations, routing gained a net 11.58 hits on YOOCHOOSE, 2.11 on Retailrocket and 5.95 on G1. The labels reveal the benefit realized by the selected rows. The ability to predict it **before** the next click remains open. For Retailrocket, the 0.76-point same-packet contrast and the 0.34-point contrast with the strongest independently selected routing-free packet answer different questions. [Published paired contrasts](results/effects.csv) · [Decoder](packet.hpp)

## Reproduce the counts

Run from the repository root after regenerating the main event files with the [reproduction instructions](reproduction.md). The printed columns are predictions, activations, recovered hits, lost hits and additional hits from choosing one switch per session.

```sh
.venv/bin/python - <<'PY'
import sys
import numpy as np

sys.path.insert(0, "agents/on-device-candidate-budget")
from analyze import Run
from frozen import PRIMARY, read_choices
from snapshots import WINDOWS

for dataset, windows in WINDOWS.items():
    choices = read_choices(dataset)
    server, routed = choices[PRIMARY, "browsed", "routed"]
    other_server, fallback = choices[PRIMARY, "browsed", "no_routing"]
    assert server == other_server
    totals = np.zeros(5, dtype=np.int64)
    for origin in windows[4]:
        run = Run(dataset, origin, "main", server)
        a, b = run.view(routed.name), run.view(fallback.name)
        active = run.fresh & (a[..., 2] > 0)
        recovered = run.fresh & (a[..., 0] > 0) & (b[..., 0] == 0)
        lost = run.fresh & (b[..., 0] > 0) & (a[..., 0] == 0)
        assert np.array_equal(a[..., 1], b[..., 1])
        assert not np.any((recovered | lost) & ~active)
        extra = np.maximum(0, lost.sum(axis=1) - recovered.sum(axis=1))
        totals += [run.fresh.sum(), active.sum(), recovered.sum(), lost.sum(), extra.sum()]
    print(dataset, *totals)
PY
```
