"""Repeat affected cross cells with a different BLAS thread count, without changing the lock."""

import argparse
import os

import numpy as np
from arms import group_branch
from common import yelp_train
from cross_worlds import switch
from ranking import Scorer
from study import write_rows
from tables import market_reference
from worlds import RESULT, SIZE, WORK, checked_length, cohort, training


def audit(dense_threads):
    assert os.getenv("OPENBLAS_NUM_THREADS") == str(dense_threads)
    x, market = yelp_train()
    ref = market_reference(x.getnnz(axis=0), market, checked_length("training"))
    rows = []
    for w, bank, profiles in ((6, 6, 6), (14, 14, 14), (19, 19, 0), (22, 22, 22), (24, 0, 24)):
        origin = "simulated" if bank else "real"
        target = "simulated" if profiles else "real"
        sc = Scorer(*training(bank))
        other = -training(w % SIZE + 1)[1].minimum(0)
        other.eliminate_zeros()
        gate = group_branch(sc, ref.codes, weighted=False, reuse=True)
        plain = group_branch(sc, ref.codes, weighted=False)
        swapped = -training(w if not bank else 0)[1].minimum(0)
        swapped.eliminate_zeros()
        actual = switch(sc, cohort(profiles, "assessment"), ref, other, gate, plain, swapped)
        with np.load(WORK / str(w) / "cross.npz") as f:
            locked = f[origin + "_" + target]
        gap = actual - locked
        for j, arm in enumerate(["observed", "N", "donor", "Qplus", "Q", "swapped"]):
            rows.append(
                {
                    "world": w,
                    "origin": origin,
                    "assessment": target,
                    "arm": arm,
                    "blas": dense_threads,
                    "omp": os.getenv("OMP_NUM_THREADS"),
                    "mismatches": int(np.count_nonzero(gap[:, j])),
                    "max_abs": float(np.max(np.abs(gap[:, j]))),
                    "mean_shift": float(np.mean(gap[:, j])),
                }
            )
        del sc, gate, plain, other, swapped
    print(
        "changed",
        sum(r["mismatches"] for r in rows),
        "max per arm mean shift",
        max(abs(r["mean_shift"]) for r in rows),
    )
    write_rows(RESULT / f"numerics-{dense_threads}.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("threads", type=int)
    audit(parser.parse_args().threads)
