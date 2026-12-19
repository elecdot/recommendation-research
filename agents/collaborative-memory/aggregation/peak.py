"""A post-formula grid near the predicted peak for five responding items."""
from pathlib import Path

import numpy as np
from scipy.special import ndtri

from selective import PRICE, THETA, limit, price, write_csv


def curve():
    for tau in np.geomspace(.01, 35., 161):
        err, buy, margin = limit(5, tau)
        yield dict(tau=tau, error=err, risk=THETA*err, paid=buy, margin=margin,
                   always=PRICE, selective=min(THETA*err, PRICE)-margin)


def probe():
    target = (ndtri(PRICE/THETA)/THETA)**2
    for b in (8, 16):
        # n=b*g must be a multiple of the sampler's 64-bit word width.
        g = round(target * b**4/64) * (64//b)
        assert abs(g/b**3 - target) < .01
        yield price(5, b*g, g)


if __name__ == "__main__":
    write_csv(Path("price-curve.csv"), curve())
    write_csv(Path("peak.csv"), probe())
