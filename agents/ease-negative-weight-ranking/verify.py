"""Cross-check real fitted columns, paired user counts, numerical tables and interval sensitivity."""

import numpy as np
from data import ART
from fit import weights_path
from scipy import sparse
from scoring import load_fold
from study import KS, METRICS, RESULTS, SETTINGS, read_rows, write_rows


def check_weights(folder, tag, ridge):
    x = sparse.load_npz(folder / f"fit-{tag}.npz").tocsr()
    x = x[:, x.getnnz(axis=0) > 0].astype(np.float64)
    freq = x.getnnz(axis=0)
    order = np.argsort(freq, kind="stable")
    rng = np.random.default_rng(89331)
    chosen = np.unique(
        np.r_[order[np.linspace(0, len(freq) - 1, 24).astype(int)], rng.choice(len(freq), 24, False)]
    )
    bank = np.load(weights_path(folder, tag, ridge), mmap_mode="r")
    w = np.ascontiguousarray(bank[chosen].T, dtype=np.float64)
    assert np.all(w[chosen, np.arange(len(chosen))] == 0)
    cross = (x.T @ x[:, chosen]).toarray()
    gradient = x.T @ (x @ w) - cross + ridge * w
    gradient[chosen, np.arange(len(chosen))] = 0
    cross[chosen, np.arange(len(chosen))] = 0
    err = np.max(abs(gradient), axis=0) / np.maximum(1, np.max(cross, axis=0))
    assert err.max() < 2e-5, (folder, tag, ridge, err.max())
    return {
        "dataset": folder.name,
        "fit": tag,
        "ridge": ridge,
        "columns": len(chosen),
        "max_relative_offdiagonal_gradient": f"{err.max():.10g}",
    }


def main():
    choices = read_rows(RESULTS / "choices.csv")
    checked = set()
    fit_records, boot = [], []
    for name, tag, density in SETTINGS:
        folder = ART / name
        key = f"{name}-{tag}-{density}"
        current = [r for r in choices if (r["dataset"], r["fit"], r["density"]) == (name, tag, density)]
        f = load_fold(folder, "test")
        assert f.h.multiply(f.y).nnz == 0 and f.known_dislikes.multiply(f.y).nnz == 0
        assert f.dislikes.multiply(f.y).nnz == 0
        assert len(set(np.load(folder / "val-ids.npy")) & set(np.load(folder / "test-ids.npy"))) == 0
        for ridge in {float(r["ridge"]) for r in current}:
            if (name, tag, ridge) not in checked:
                fit_records.append(check_weights(folder, tag, ridge))
                checked.add((name, tag, ridge))
        events = np.load(folder / f"events-{key}.npz")
        assert set(events.files) == {r["family"] for r in current}
        for record in read_rows(RESULTS / "test" / f"{key}.csv"):
            event = events[record["family"]]
            assert event.shape == (len(f.sample), len(KS), len(METRICS))
            assert np.isfinite(event).all() and event.min() >= 0 and event.max() <= 1.000001
            mean = event[:, KS.index(int(record["k"]))].mean(0, dtype=np.float64)
            np.testing.assert_allclose(mean, [float(record[m]) for m in METRICS], atol=2e-8)
        if (name, tag, density) in SETTINGS[:3]:
            for other in ("tied", "background"):
                delta = events["split"][:, 3, 0].astype(float) - events[other][:, 3, 0]
                rng = np.random.default_rng(17639)
                means = []
                for _ in range(100):
                    idx = rng.integers(len(delta), size=(40, len(delta)))
                    means.extend(delta[idx].mean(axis=1))
                lo, hi = np.quantile(means, [0.05 / 12, 1 - 0.05 / 12])
                boot.append(
                    {
                        "dataset": name,
                        "density": density,
                        "comparison": f"split_minus_{other}",
                        "draws": 4000,
                        "lo": f"{lo:.9f}",
                        "hi": f"{hi:.9f}",
                    }
                )
    write_rows(RESULTS / "stationarity.csv", fit_records)
    write_rows(RESULTS / "bootstrap.csv", boot)
    print(f"Verified {len(checked)} fits, {len(SETTINGS)} held-out settings, and six paired contrasts.")


if __name__ == "__main__":
    main()
