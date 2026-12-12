"""Disentangle static-prefix ranking instability from an estimator or model mismatch."""

import numpy as np
from assess import deployed, locked
from geo import bundle, take
from population import RESULT, WORK
from split import profiles

# isort: split
from common import load, save_json
from metrics import rank, stable_top
from pivots import Propagation
from study import write_rows


def run():
    locked()
    label = "walk_static_centered"
    widget = deployed(label)
    f = profiles("test")
    b = bundle()
    r = load(RESULT / "walk-paths.json")[label]
    cap = r["count"]
    alpha, nu = map(np.float32, (r["lambda"], r["nu"]))
    matrix = Propagation(b.w, b.d, "static", cap)
    a = widget.arrays
    # Check the stored prefix at every item. This should be exact, including ties.
    for i, (x, y) in enumerate(zip(a["base_offset"][:-1], a["base_offset"][1:])):
        ids = a["base_item"][x : min(x + cap, y)]
        values = a["base_value"][x : min(x + cap, y)]
        row = matrix.fixed.getrow(i)
        idx = np.argsort(ids)
        order = np.argsort(row.indices)
        np.testing.assert_array_equal(ids[idx], row.indices[order])
        np.testing.assert_array_equal(values[idx], row.data[order])
    with np.load(WORK / "test-ndcg.npz") as all_scores:
        expected = all_scores[label][:, 1]
    start = 0
    maximum = 0.0
    changes = []
    rank_changes = 0
    changes_in_set = 0
    exact_ties = 0
    rows = []
    for h, y in take(f):
        pieces = matrix.run(h)
        analytical = pieces.first + alpha * pieces.second - nu * pieces.prior
        values = rank(analytical, y, (100,))[:, 0]
        np.testing.assert_array_equal(expected[start : start + len(y)], values)
        ids, _, _, compiled = widget.predict(h, 100, True)
        replay = rank(np.where(y == -2, np.float32(0.0), compiled), y, (100,))[:, 0]
        valid = y != -2
        maximum = max(maximum, float(np.max(abs(analytical[valid] - compiled[valid]))))
        changes.extend(replay - values)
        pivots = (h @ matrix.fixed).tocsr()
        pivots.sort_indices()
        for u in range(len(y)):
            original = stable_top(analytical[u], y[u])
            if np.array_equal(ids[u], original):
                continue
            rank_changes += 1
            changes_in_set += int(set(ids[u]) != set(original))
            # Reproduce the packed accumulation literally. Each pivot contributes separately.
            v = pieces.first[u].copy()
            mass = 0.0
            for p in range(pivots.indptr[u], pivots.indptr[u + 1]):
                j = pivots.indices[p]
                weight = pivots.data[p]
                mass += float(weight)
                left, right = b.w.indptr[j : j + 2]
                v[b.w.indices[left:right]] += (alpha * weight) * b.w.data[left:right]
            if "pivot_prior" in a:
                v += a["pivot_prior"] * np.float32(mass)
            np.testing.assert_array_equal(v[valid[u]], compiled[u, valid[u]])
            unequal = np.flatnonzero(original != ids[u])
            top = unequal[0]
            i, j = original[top], ids[u, top]
            gap = analytical[u, i] - analytical[u, j]
            gap2 = compiled[u, j] - compiled[u, i]
            exact_ties += int(gap == 0 or gap2 == 0)
            if values[u] != replay[u]:
                rows.append(
                    {
                        "first_different_rank": top + 1,
                        "ranking_positions": len(unequal),
                        "old_gap": gap,
                        "new_gap": gap2,
                        "delta": replay[u] - values[u],
                        "in_first_sample": int(start + u < 128),
                    }
                )
        start += len(h.indptr) - 1
    rec = {
        "n": start,
        "prefix_rows": len(b.d),
        "cap": cap,
        "max_abs_score_gap": maximum,
        "mean_ndcg100_gap": np.mean(changes),
        "max_abs_ndcg100_gap": np.max(np.abs(changes)),
        "different_order": rank_changes,
        "different_set": changes_in_set,
        "any_tie_at_first_change": exact_ties,
        "ndcg_changed": len(rows),
        "exact_replays": rank_changes,
    }
    save_json(RESULT / "static-audit.json", rec)
    if rows:
        write_rows(RESULT / "static-affected.csv", rows)
    print(rec)


if __name__ == "__main__":
    run()
