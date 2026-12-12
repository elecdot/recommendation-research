"""Rebuild just the inherited ridge-256 bank from its training CSR, without scoring the old test."""

import argparse
from tempfile import TemporaryDirectory

import numpy as np
from common import CACHE, digest, yelp_bank, yelp_cohorts, yelp_train
from nulls import DATA, fit_bank
from scipy import sparse


def reproduce(compare):
    path = DATA / "selected-ridge-256-p01.npz"
    x, _ = yelp_train()
    yelp_cohorts()
    if path.exists() and not compare:
        yelp_bank()
        print("The archived bank already passes the original digest.")
        return
    CACHE.mkdir(exist_ok=True, parents=True)
    m, rec = fit_bank(x, 256)
    with TemporaryDirectory(dir=CACHE) as folder:
        from pathlib import Path

        f = Path(folder) / "bank.npz"
        sparse.save_npz(f, m)
        if compare or path.exists():
            previous = yelp_bank()
            assert (previous != m).nnz == 0
            np.testing.assert_array_equal(m.indices, previous.indices)
            assert digest(path) == digest(f)
        else:
            # Never replace existing source artifacts.
            assert digest(f) == "39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b"
            with path.open("xb") as dest:
                dest.write(f.read_bytes())
            yelp_bank()
        print(rec, digest(f))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--compare", action="store_true")
    reproduce(p.parse_args().compare)
