"""Effective identity exposure in a tied negative table, including gated cells."""

import argparse

import numpy as np
from common import OUT
from context import TASKS, context, development
from scoring import membership
from study import write_rows


def exposure(sc, groups, h, gate=False, retained=None):
    pos = sc.positive if gate else None
    support = pos
    if retained is not None:
        support = retained if not gate else pos + retained
    open_edges = sc.negative if retained is None else sc.negative - retained
    warm = sc.warm
    visits = h.getnnz(axis=0)
    known = (h.T @ h).tocsr()
    pools = []
    for weights in (
        np.ones(len(warm)),
        sc.freq[warm].astype(float),
        sc.freq[warm].astype(float) ** 2,
    ):
        matrix = membership(groups[warm], weights)
        sums = np.asarray(matrix.sum(1)).ravel()
        exclusions = (matrix @ support[warm].astype(bool)).tocsr() if support is not None else None
        pools.append((sums, exclusions))
    total_mass = 0.0
    counts = np.zeros((3, 2))
    total_edges = 0
    sites = open_edges.tocoo(copy=False)
    for start in range(0, sites.nnz, 250000):
        sl = slice(start, start + 250000)
        src, cols = sites.row[sl], sites.col[sl]
        g = groups[src]
        opportunities = visits[src] - np.asarray(known[src, cols]).ravel()
        assert np.all(opportunities >= 0)
        mass = opportunities * sites.data[sl].astype(float)
        actual = []
        for exponent, (sums, exclusions) in enumerate(pools):
            values = sums[g] - np.where(
                g == groups[cols], sc.freq[cols].astype(float) ** exponent, 0.0
            )
            if exclusions is not None:
                values -= np.asarray(exclusions[g, cols]).ravel()
            actual.append(values)
        size, weight, squares = actual
        assert min(size) >= 1 and min(weight) > 0 and min(squares) > 0
        for i, mask in enumerate((size == 1, size <= 5, weight**2 < 8 * squares)):
            counts[i] += (mask.sum(), mass[mask].sum())
        total_mass += mass.sum()
        total_edges += len(mass)
    return {
        "remaining_negative_edges": total_edges,
        "mass": total_mass,
        "share_one": counts[0, 0] / total_edges,
        "mass_one": counts[0, 1] / total_mass,
        "share_le5": counts[1, 0] / total_edges,
        "mass_le5": counts[1, 1] / total_mass,
        "share_eff_lt8": counts[2, 0] / total_edges,
        "mass_eff_lt8": counts[2, 1] / total_mass,
    }


def main(name):
    ctx = context(name)
    h = development(name, "screen").h
    rows = []
    for key in ("exact", "both", "backoff", "visits-64", "visits-256", "negative-256"):
        groups = ctx.encoder.codes(key)
        for gate in (False, True):
            row = exposure(ctx.sc, groups, h, gate)
            rows.append(
                {"groups": key, "reuse_positive": gate, "classes": int(groups.max() + 1), **row}
            )
            print(key, gate, row["mass_one"], row["mass_eff_lt8"], flush=True)
        write_rows(OUT / name / "identity.csv", rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("platform", choices=TASKS)
    main(parser.parse_args().platform)
