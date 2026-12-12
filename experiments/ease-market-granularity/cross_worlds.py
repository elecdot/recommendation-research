"""Cross empirical and market-only fit/evaluation, holding the old scoring scale fixed."""

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from multiprocessing import get_context

import numpy as np
from arms import group_branch
from common import digest, fold_hash, load, save_arrays, yelp_train
from metrics import paired, rank
from range_rank import components
from ranking import Scorer
from study import write_rows
from tables import degree_reference, market_reference
from worlds import RESULT, SIZE, WORK, checked_length, cohort, training


def switch(sc, fold, ref, donor, gate, plain, swapped):
    old = load(RESULT / "screen/00-pilot.json")
    a, c, _ = old["selection"]["primary"]["degree"]
    degree = degree_reference(sc)
    gamma = np.float32(c * old["scale"])
    all_scores = []
    offset = 0
    for p, e, _, _, y, m, d in components(sc, fold, degree, 1.0):
        h = fold.h[offset : offset + len(y)]
        base = p + np.float32(a) * e + gamma * d
        choices = [
            m,
            ref.score(h),
            (h @ donor).toarray(),
            gate.score(h),
            plain.score(h),
            (h @ swapped).toarray(),
        ]
        off = rank(base, y, (100,))[:, 0]
        part = [rank(base + 1.75 * (x - d), y, (100,))[:, 0] - off for x in choices]
        all_scores.append(np.column_stack(part))
        offset += len(y)
    return np.concatenate(all_scores)


def run(w):
    x, m = yelp_train()
    ref = market_reference(x.getnnz(axis=0), m, checked_length("training"))
    nxt = w % SIZE + 1
    other = -training(nxt)[1].minimum(0)
    other.eliminate_zeros()
    result = {}
    for origin in ("real", "simulated"):
        bank = 0 if origin == "real" else w
        sc = Scorer(*training(bank))
        gate = group_branch(sc, ref.codes, weighted=False, reuse=True)
        plain = group_branch(sc, ref.codes, weighted=False)
        swapped = -training(w if origin == "real" else 0)[1].minimum(0)
        swapped.eliminate_zeros()
        for target in ("real", "simulated"):
            fold = cohort(0 if target == "real" else w, "assessment")
            meta = load(WORK / str(0 if target == "real" else w) / "assessment.json")
            assert all(meta[k] == v for k, v in fold_hash(fold).items())
            values = switch(sc, fold, ref, other, gate, plain, swapped)
            if origin == target:
                with np.load(WORK / str(bank) / "events-pilot.npz") as f:
                    np.testing.assert_allclose(
                        values[:, 0], f["fixed_M"][:, 1] - f["fixed_off"][:, 1], atol=2e-6, rtol=0
                    )
                    np.testing.assert_allclose(
                        values[:, 1], f["fixed_N"][:, 1] - f["fixed_off"][:, 1], atol=2e-6, rtol=0
                    )
                    np.testing.assert_allclose(
                        values[:, 4], f["fixed_Q"][:, 1] - f["fixed_off"][:, 1], atol=2e-6, rtol=0
                    )
            result[f"{origin}_{target}"] = values
        del gate, plain, swapped, sc
    path = WORK / str(w) / "cross.npz"
    save_arrays(path, **result)
    return w, digest(path)


def summarize():
    data = []
    contrasts = []
    for w in range(1, SIZE + 1):
        with np.load(WORK / str(w) / "cross.npz") as saved:
            cells = {k: saved[k].mean(0) for k in saved.files}
        for key, v in cells.items():
            data.append(
                {
                    "world": w,
                    "fit_evaluation": key,
                    "observed": v[0],
                    "market_mean": v[1],
                    "independent_donor": v[2],
                    "exact_group_gated": v[3],
                    "exact_group": v[4],
                    "swapped_M": v[5],
                    "self_minus_donor": v[0] - v[2],
                    "self_minus_swapped": v[0] - v[5],
                }
            )
        rr, rs, sr, ss = [
            cells[k][0]
            for k in ("real_real", "real_simulated", "simulated_real", "simulated_simulated")
        ]
        # Compare the two M tables at each of the same P, E and evaluation profiles.
        rr_s, rs_s, sr_r, ss_r = [
            cells[k][5]
            for k in ("real_real", "real_simulated", "simulated_real", "simulated_simulated")
        ]
        contrasts.append(
            {
                "world": w,
                "rr": rr,
                "rs": rs,
                "sr": sr,
                "ss": ss,
                "interaction": rr - rs - sr + ss,
                "real_fit_eval_gap": rr - rs,
                "real_eval_fit_gap": rr - sr,
                "real_P_real_eval_M_gap": rr - rr_s,
                "real_P_sim_eval_M_gap": rs - rs_s,
                "sim_P_real_eval_M_gap": sr_r - sr,
                "sim_P_sim_eval_M_gap": ss_r - ss,
                "real_eval_same_fit_synergy": (rr - rr_s) - (sr_r - sr),
                "sim_eval_same_fit_synergy": (rs - rs_s) - (ss_r - ss),
                "three_way": (rr - rr_s) - (sr_r - sr) - (rs - rs_s) + (ss_r - ss),
            }
        )
    rows = []
    for key in list(contrasts[0])[1:]:
        rows.append({"contrast": key, **paired(np.array([r[key] for r in contrasts]))})
    write_rows(RESULT / "cross.csv", data)
    write_rows(RESULT / "cross-contrasts.csv", contrasts)
    write_rows(RESULT / "cross-mean.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--range", type=int, nargs=2, default=[1, SIZE])
    parser.add_argument("--summarize", action="store_true")
    args = parser.parse_args()
    if args.summarize:
        summarize()
    else:
        with ProcessPoolExecutor(max_workers=args.workers, mp_context=get_context("spawn")) as pool:
            jobs = [pool.submit(run, i) for i in range(args.range[0], args.range[1] + 1)]
            for future in as_completed(jobs):
                print(future.result(), flush=True)
