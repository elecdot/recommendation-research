"""Match the AbsEASE Yelp denominator and allocate its published comparison by candidate."""

import numpy as np
from data import ART
from scoring import load_fold
from study import RESULTS, read_rows, write_rows
from summarize import contrast


def main():
    folder = ART / "yelp"
    y = load_fold(folder, "test").y
    size = y.getnnz(axis=1)
    ideal = np.r_[0, np.cumsum(1 / np.log2(np.arange(int(size.max())) + 2))]
    factor = ideal[np.minimum(size, 100)] / ideal[size]
    choices = {
        r["family"]: float(r["ridge"])
        for r in read_rows(RESULTS / "choices.csv")
        if r["dataset"] == "yelp" and r["density"] == "p01"
    }
    assert (choices["signed"], choices["absolute"]) == (1024, 128)
    paper = {"signed": 0.15077196960016742, "absolute": 0.15281251552289443}
    local = np.load(folder / "events-reach-p01.npz")
    values = {key: local[key][:, :4] * factor[:, None] for key in paper}
    rows = []
    for j, scope in enumerate(("all", "direct_target", "indirect_target", "cold_target")):
        signed, absolute = values["signed"][:, j], values["absolute"][:, j]
        rows.append(
            dict(
                component=scope,
                published_signed=paper["signed"] if j == 0 else "",
                published_absolute=paper["absolute"] if j == 0 else "",
                **contrast(absolute, signed),
            )
        )
        if j == 0:
            np.testing.assert_allclose(
                [signed.mean(), absolute.mean()], list(paper.values()), atol=8e-8, rtol=0
            )
    write_rows(RESULTS / "published-yelp.csv", rows)


if __name__ == "__main__":
    main()
