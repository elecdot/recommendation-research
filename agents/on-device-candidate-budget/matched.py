"""Evaluate cross-family and cost contrasts on exactly the same recorded events."""

import json
import subprocess
from dataclasses import replace
import numpy as np

from analyze import Run, write_csv
from category_study import read_block
from frozen import PRIMARY, read_choices
from precision import Packing, block
from run import ART, HERE, compile_replay
from snapshots import WINDOWS, folder


def interval(samples):
    owners = np.concatenate([x[0] for x in samples])
    _, ix = np.unique(owners, return_inverse=True)

    def sums(k):
        return np.bincount(ix, weights=np.concatenate([x[k] for x in samples]))

    a, b, n = sums(1), sums(2), sums(3)
    d = (a - b).sum() / n.sum()
    g = (n > 0).sum()
    se = np.sqrt(g / (g - 1) * np.square(a - b - d * n).sum()) / n.sum()
    return dict(
        events=int(n.sum()),
        clusters=int(g),
        hit_a=a.sum() / n.sum(),
        hit_b=b.sum() / n.sum(),
        delta=d,
        lo95=d - 1.96 * se,
        hi95=d + 1.96 * se,
    )


def match_scores(q, mask, other, c):
    ix = np.searchsorted(other.q[:, 0], q[:, 0])
    assert np.array_equal(q, other.q[ix])
    return ((other.view(c.name)[ix, ..., 0] > 0) & mask).sum(axis=1)


def supplementary():
    cats = json.loads((HERE / "category-choices.json").read_text())
    records = []
    for ds in WINDOWS:
        choices = read_choices(ds)
        for reg in ["packet", "browsed"]:
            series = {
                k: []
                for k in [
                    "hybrid_vs_category",
                    "category_vs_static",
                    "hybrid_vs_static",
                    "metadata_zero_matched",
                ]
            }
            layouts = {(h, x): (k, v) for r, h, x, k, v in cats[ds] if r == reg}
            for date in WINDOWS[ds][4]:
                s, c = choices[PRIMARY, reg, "static"]
                ref = Run(ds, date, "main", s)
                q, y, mask, _ = read_block(ds, date, layouts[0, 1][0])
                cat = ((y[layouts[0, 1][1], ..., 0] > 0) & mask).sum(axis=1)
                q2, y2, _, _ = read_block(ds, date, layouts[1, 1][0])
                assert np.array_equal(q, q2)
                hybrid = ((y2[layouts[1, 1][1], ..., 0] > 0) & mask).sum(axis=1)
                flat = match_scores(q, mask, ref, c)
                for label, a, b in [
                    ("hybrid_vs_category", hybrid, cat),
                    ("category_vs_static", cat, flat),
                    ("hybrid_vs_static", hybrid, flat),
                ]:
                    series[label].append((q[:, 1], a, b, mask.sum(axis=1)))
                s1, c1 = choices[PRIMARY, reg, "routed"]
                sample = Run(ds, date, "side16", s1)
                qa = sample.q
                m = sample.fresh
                a = match_scores(qa, m, Run(ds, date, "main", s1), c1)
                b = match_scores(qa, m, ref, c)
                series["metadata_zero_matched"].append((qa[:, 1], a, b, m.sum(axis=1)))
            for label, values in series.items():
                records.append(
                    dict(
                        dataset=ds,
                        eligibility=reg,
                        comparison=label,
                        **interval(values),
                    )
                )
    write_csv("matched.csv", records)


def alternate_two_bits():
    locked = json.loads((HERE / "precision-choices.json").read_text())
    exe = compile_replay()
    records = []
    for ds in WINDOWS:
        choices = read_choices(ds)
        fixed = {
            (reg, fit): name
            for d, reg, fit, bits, name in locked
            if d == ds and bits == 2
        }
        unique = {}
        for name in fixed.values():
            b, d, f, q, local, repeat, opened, exclude = map(int, name.split("-"))
            orig = Packing(
                b, d, f, q, bool(local), bool(repeat), bool(opened), bool(exclude)
            )
            unique[name] = replace(orig, bits=22)
        collection = {k: [] for k in fixed}
        sparse = {k: [] for k in fixed}
        for date in WINDOWS[ds][4]:
            src = folder(ds, date)
            dest = ART / "precision" / f"{ds}-{date}"
            (dest / "four-level.tsv").write_text(
                "\n".join(c.line() for c in unique.values()) + "\n"
            )
            server = choices[PRIMARY, "browsed", "routed"][0]
            subprocess.run(
                [
                    exe,
                    "--precision",
                    src,
                    dest / "queries.bin",
                    dest / "four-level.tsv",
                    dest / "four-level.bin",
                    server,
                ],
                check=True,
            )
            query, y, mask, _ = block(ds, date)
            nx = np.memmap(
                dest / "four-level.bin",
                dtype=np.uint8,
                mode="r",
                shape=(len(unique), len(query), 5, 5),
            )
            for (reg, fit), name in fixed.items():
                alt = nx[list(unique).index(name)]
                a = ((alt[..., 0] > 0) & mask).sum(axis=1)
                b = ((y[name][..., 0] > 0) & mask).sum(axis=1)
                assert np.array_equal(alt[..., 1], y[name][..., 1]) and np.array_equal(
                    alt[..., 4], y[name][..., 4]
                )
                collection[reg, fit].append((query[:, 1], a, b, mask.sum(axis=1)))
                s, c = choices[PRIMARY, reg, "routed"]
                b = match_scores(query, mask, Run(ds, date, "main", s), c)
                sparse[reg, fit].append((query[:, 1], a, b, mask.sum(axis=1)))
        for (reg, fit), values in collection.items():
            for comparator, samples in [
                ("ternary", values),
                ("sparse", sparse[reg, fit]),
            ]:
                records.append(
                    dict(
                        dataset=ds,
                        eligibility=reg,
                        cache_fitted=fit,
                        comparison=comparator,
                        **interval(samples),
                    )
                )
    write_csv("two-bit-levels.csv", records)


if __name__ == "__main__":
    supplementary()
    alternate_two_bits()
