"""Release parsing, fixed viewer partition and pre-period audience tables."""

import csv
import hashlib
import os
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from scipy import sparse


ROOT = Path(__file__).resolve().parents[2]
ART = Path(os.environ.get("COWATCH_ARTIFACTS", ROOT / "artifacts/short-video-co-watch")).resolve()
DATA = ART / "KuaiRand-Pure/data"
RESULTS = Path(__file__).parent / "results"
HIST = "log_standard_4_08_to_4_21_pure.csv"
RANDOM = "log_random_4_22_to_5_08_pure.csv"
STANDARD = "log_standard_4_22_to_5_08_pure.csv"
N_USERS = 27285
N_ITEMS = 7583
FOLD = np.random.default_rng(20261210).permutation(N_USERS) % 10
EVENT_TYPE = [(k, "i8") for k in ("u", "v", "time", "date", "y", "click", "like")]


def read_events(filename, groups, first_date, last_date):
    """Only tab 1 and requested date/cohort rows contribute feedback."""
    selected = np.isin(FOLD, groups)
    records = []
    with (DATA / filename).open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["tab"] != "1":
                continue
            user = int(row["user_id"])
            day = int(row["date"])
            if selected[user] and first_date <= day <= last_date:
                records.append((user, int(row["video_id"]), int(row["time_ms"]), day,
                                int(row["long_view"]), int(row["is_click"]), int(row["is_like"])))
    events = np.array(records, dtype=EVENT_TYPE).view(np.recarray)
    return events[np.lexsort((events.v, events.time, events.u))]


def first_exposure(user, item):
    # Input is chronological within viewer. Restore input order after deduplication.
    key = user * (int(item.max()) + 1) + item
    return np.sort(np.unique(key, return_index=True)[1])


def totals(ids, y, count):
    return np.bincount(ids, minlength=count), np.bincount(ids, weights=y, minlength=count)


def rate(n, positives, prior, strength):
    return (positives + strength * prior) / (n + strength)


def logit(p):
    p = np.clip(p, .0001, .9999)
    return np.log(p / (1 - p))


@dataclass
class Catalog:
    tag: np.ndarray
    tags: np.ndarray
    author: np.ndarray
    music: np.ndarray
    seconds: np.ndarray
    length: np.ndarray

    @classmethod
    def load(cls):
        with (DATA / "video_features_basic_pure.csv").open(encoding="utf-8") as stream:
            rows = sorted(csv.DictReader(stream), key=lambda r: int(r["video_id"]))
        if [int(r["video_id"]) for r in rows] != list(range(N_ITEMS)):
            raise ValueError("Unexpected KuaiRand-Pure item space")
        tokens = [[int(t) for t in r["tag"].split(",") if t.strip() and int(t) >= 0] for r in rows]
        # 0 is unknown; other integer tag IDs are shifted to reserve that code.
        tag = np.array([ts[0] + 1 if ts else 0 for ts in tokens])
        tags = np.zeros((N_ITEMS, 1 + max(t + 1 for ts in tokens for t in ts)), dtype=bool)
        for video, ts in enumerate(tokens):
            tags[video, [t + 1 for t in ts]] = True
        author = np.array([int(r["author_id"] or -1) for r in rows])
        music = np.array([int(r["music_id"] or -1) for r in rows])
        seconds = np.array([float(r["video_duration"] or 0) / 1000 for r in rows])
        length = np.where(seconds > 0, 1 + np.searchsorted([7, 18, 30, 60], seconds), 0)
        return cls(tag, tags, author, music, seconds, length)


class Profile:
    """Viewer activity and content preferences measured before the evaluation window."""

    def __init__(self, history, catalog, reference=None):
        self.user_n, self.user_y = totals(history.u, history.y, N_USERS)
        reference = history if reference is None else reference
        self.overall = reference.y.mean()
        self.by_group = {}
        for field in ("tag", "length", "author"):
            raw = getattr(catalog, field)
            levels, item_group = np.unique(raw, return_inverse=True)
            col = item_group[history.v]
            shape = (N_USERS, len(levels))
            shown = sparse.csr_matrix((np.ones(len(col)), (history.u, col)), shape=shape)
            long = sparse.csr_matrix((history.y.astype(float), (history.u, col)), shape=shape)
            frequency = np.bincount(item_group[reference.v], minlength=len(levels)) / len(reference)
            self.by_group[field] = (item_group, shown, long, frequency)

    def lookup(self, user, video, field):
        group, shown, long, freq = self.by_group[field]
        ix = group[video]
        n = np.asarray(shown[user, ix]).ravel()
        y = np.asarray(long[user, ix]).ravel()
        exposure = np.log((1 + n) / (1 + self.user_n[user] * freq[ix]))
        prior = rate(self.user_n[user], self.user_y[user], self.overall, 10)
        response = logit(rate(n, y, prior, 8)) - logit(prior)
        return exposure, response


class Graph:
    """Two independent donor panels. Count first observed responses in each panel."""

    def __init__(self, history, ids, size):
        self.panels = []
        for folds in ((0, 1), (2, 3)):
            rows = history[np.isin(FOLD[history.u], folds)]
            items = ids[rows.v]
            keep = first_exposure(rows.u, items)
            u, v, y = rows.u[keep], items[keep], rows.y[keep]
            if len(np.unique(u)) >= np.iinfo(np.int16).max:
                raise ValueError("Increase the graph count dtype")
            shape = (N_USERS, size)
            e = sparse.csr_matrix((np.ones(len(u), np.int16), (u, v)), shape=shape)
            l = sparse.csr_matrix((y.astype(np.int16), (u, v)), shape=shape)
            l.eliminate_zeros()
            self.panels.append(((e.T @ e).toarray(), (l.T @ e).toarray(), (l.T @ l).toarray()))
        self.ids = ids

    def features(self, anchor, candidate, q_anchor, q_candidate, strength=5):
        a_id, b_id = self.ids[anchor], self.ids[candidate]
        panels = []
        for shown, mixed, both in self.panels:
            n = shown[a_id, b_id].astype(float)
            a = mixed[a_id, b_id].astype(float)
            b = mixed[b_id, a_id].astype(float)
            j = both[a_id, b_id].astype(float)
            panels.append((n, a, b, j))
        n, a, b, j = [left + right for left, right in zip(*panels)]
        nn = np.maximum(n, 1)
        # Ridge slope of the binary B response on A in this pair's actual joint audience.
        slope = (j - a*b/nn) / (a*(1-a/nn) + strength)
        votes = [(pn*pj - pa*pb) for pn, pa, pb, pj in panels]
        variable = np.ones(len(n), bool)
        for pn, pa0, pb0, _ in panels:
            variable &= (pa0 > 0) & (pa0 < pn) & (pb0 > 0) & (pb0 < pn)
        stable = (votes[0]*votes[1] > 0) & (votes[0]*slope > 0) & (a_id != b_id)
        slope = np.where(a_id == b_id, 0, slope)
        return {
            "support": np.log1p(n), "a_rate": logit(rate(n, a, q_anchor, 8)) - logit(q_anchor),
            "b_rate": logit(rate(n, b, q_candidate, 8)) - logit(q_candidate),
            "slope": slope, "stable": stable, "n": n, "variable": variable,
            "min_n": np.minimum(panels[0][0],panels[1][0]),
        }


class Environment:
    def __init__(self, *, donor_only_profile_reference=False):
        self.catalog = Catalog.load()
        hist = read_events(HIST, range(10), 20220408, 20220421)
        hist = hist[first_exposure(hist.u, hist.v)]
        donor = hist[FOLD[hist.u] < 4]
        reference = donor if donor_only_profile_reference else hist
        self.profile = Profile(hist, self.catalog,reference=reference)
        self.item_n, item_y = totals(donor.v, donor.y, N_ITEMS)
        self.standard_rate = rate(self.item_n, item_y, donor.y.mean(), 12)
        random = read_events(RANDOM, range(4), 20220422, 20220426)
        n, y = totals(random.v, random.y, N_ITEMS)
        tag = self.catalog.tag
        tn, ty = totals(tag[random.v], random.y, int(tag.max()) + 1)
        tag_prior = rate(tn, ty, random.y.mean(), 35)[tag]
        self.random_rate = rate(n, y, tag_prior, 15)
        self.item_graph = Graph(donor, np.arange(N_ITEMS), N_ITEMS)
        self.tag_graph = Graph(donor, tag, int(tag.max()) + 1)
        self.seen = sparse.csr_matrix((np.ones(len(hist), bool), (hist.u, hist.v)),
                                      shape=(N_USERS, N_ITEMS))


def file_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()
