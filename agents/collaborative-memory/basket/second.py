"""Additional exact decoding via mutually exclusive neighbors of a 2-count item."""
from collections import deque

import numpy as np

from recover import peel


def two_rows(g, pivot):
    assert g[pivot, pivot] == 2
    fixed = np.flatnonzero(g[pivot] == 2)
    split = np.flatnonzero(g[pivot] == 1)
    if len(split) == 0:
        return [tuple(fixed), tuple(fixed)]
    # An absent edge forces a different side. Connectivity fixes everything
    # up to swapping the two unlabeled rows.
    conflict = g[np.ix_(split, split)] == 0
    side = np.full(len(split), -1)
    side[0] = 0
    queue = deque([0])
    while queue:
        i = queue.popleft()
        neighbors = np.flatnonzero((side < 0) & conflict[i])
        side[neighbors] = 1-side[i]
        queue.extend(neighbors)
    if (side < 0).any():
        return []
    assert not np.any(conflict & (side[:, None] == side))
    return [tuple(np.sort(np.concatenate((fixed, split[side == b])))) for b in (0, 1)]


def peel_two(gram):
    first, rows, g = peel(gram)
    while True:
        found = False
        for item in np.flatnonzero(g.diagonal() == 2):
            if g[item, item] != 2:
                continue
            for row in two_rows(g, item):
                g[np.ix_(row, row)] -= 1
                rows.append(row)
                found = True
        if not found:
            return first, rows, g
        _, more, g = peel(g)
        rows.extend(more)


def exclusive(g, pivot, tries=3):
    """Try to certify complete rows using d mutually exclusive neighbors."""
    d = g[pivot, pivot]
    fixed = np.flatnonzero(g[pivot] == d)
    split = np.flatnonzero((g[pivot] > 0) & (g[pivot] < d))
    if len(split) == 0:
        return [tuple(fixed)] * d
    mult = g[pivot, split]
    seeds = np.flatnonzero(mult == 1)
    if len(seeds) < d:
        return []
    conflict = g[np.ix_(split, split)] == 0
    degree = conflict[:, seeds].sum(axis=1)
    candidates = seeds[np.argsort(-degree[seeds], kind="stable")]
    for start in candidates[:tries]:
        anchors = [start]
        valid = candidates
        while len(anchors) < d:
            valid = valid[conflict[anchors[-1], valid]]
            if not len(valid):
                break
            anchors.append(valid[0])
        if len(anchors) < d:
            continue
        possible = ~conflict[anchors]
        while True:
            n = possible.sum(axis=0)
            assert np.all(n >= mult)
            forced = n == mult
            changed = False
            for slot in possible:
                forbidden = conflict[slot & forced].any(axis=0)
                if np.any(forbidden & slot):
                    slot[forbidden] = False
                    changed = True
            if not changed:
                break
        exact = [tuple(np.sort(np.concatenate((fixed, split[slot]))))
                 for slot in possible if not np.any(slot & ~forced)]
        if exact:
            return exact
    return []


def peel_more(gram, maximum=5):
    first, rows, g = peel_two(gram)
    while True:
        found = False
        for d in range(3, maximum+1):
            for item in np.flatnonzero(g.diagonal() == d):
                if g[item, item] != d:
                    continue
                for row in exclusive(g, item):
                    g[np.ix_(row,row)] -= 1
                    rows.append(row)
                    found = True
            if found:
                break
        if not found:
            return first, rows, g
        _, more, g = peel_two(g)
        rows.extend(more)
