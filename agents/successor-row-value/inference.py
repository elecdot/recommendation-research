"""Paired quality, byte and noninferiority estimates with unequal sampling and user clusters."""

import argparse
import csv
import numpy as np
from scipy.stats import norm

from data import ART
from models import old_origins
from trial import Policy, Trial, parse

DIS = np.r_[0.0, 1 / np.log2(np.arange(2, 12))]
MARGINS = (0.0025, 0.001)
Z = norm.ppf(
    1 - 0.05 / 5
)  # two quality endpoints in two primary policies and their byte difference
REF = Policy("legacy", "reference").name


def write(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow(
                {
                    k: round(float(v), 10) if isinstance(v, (float, np.floating)) else v
                    for k, v in row.items()
                }
            )


class Paired:
    def __init__(self, ds, dates, tag):
        self.trials = [Trial(ds, d, tag) for d in dates]
        self.names = self.trials[0].names
        assert all(t.names == self.names for t in self.trials)
        self.w = np.concatenate([np.full(len(t.q), t.weight) for t in self.trials])
        uid = np.concatenate([t.q[:, 1] for t in self.trials])
        self.users, self.group = np.unique(uid, return_inverse=True)
        self.event_n = np.concatenate([t.mask.sum(axis=1) for t in self.trials])
        self.en = self.cluster(self.event_n)
        self.cn = self.cluster(np.ones(len(uid)))
        self.N = self.en.sum()
        self.I = self.cn.sum()
        self.scale = (
            np.sqrt((self.en > 0).sum() / max(1, (self.en > 0).sum() - 1)) / self.N
        )
        self.cscale = np.sqrt(len(self.cn) / max(1, len(self.cn) - 1)) / self.I
        self.cache = {}

    def cluster(self, v):
        return np.bincount(self.group, weights=self.w * v, minlength=len(self.users))

    def session(self, name):
        hits = []
        ndcgs = []
        cost = []
        sum0 = sum1 = 0
        for t in self.trials:
            i = t.index[name]
            r = t.ranks[i]
            hits.append(((r > 0) & t.mask).sum(axis=1))
            ndcgs.append((DIS[r] * t.mask).sum(axis=1))
            cost.append(t.bytes[i, t.groups])
            immediate = t.q[:, 2] >= 2
            sum0 += t.weight * ((r[:, 0] > 0) & immediate).sum()
            sum1 += t.weight * immediate.sum()
        return (
            np.concatenate(hits),
            np.concatenate(ndcgs),
            np.concatenate(cost),
            sum0 / sum1,
        )

    def aggregate(self, name):
        h, d, b, i = self.session(name)
        return self.cluster(h), self.cluster(d), self.cluster(b), i

    def stats(self, name, ref=REF, reference_run=None):
        other = self if reference_run is None else reference_run
        if other is not self:
            for a, b in zip(self.trials, other.trials, strict=True):
                if a.weight != b.weight or not np.array_equal(a.q, b.q):
                    raise ValueError(
                        "paired runs require the same ordered refreshes and sampling weights"
                    )
        if ref not in other.cache:
            other.cache[ref] = other.aggregate(ref)
        a0, a1, a2, _ = other.cache[ref]
        h, d, c, i = self.aggregate(name)

        def bound(v, den, scale):
            point = v.sum() / den.sum()
            se = scale * np.linalg.norm(v - point * den)
            return point, se

        lh, sh = bound(a0 - h, self.en, self.scale)
        ld, sd = bound(a1 - d, self.en, self.scale)
        sav, sb = bound(a2 - c, self.cn, self.cscale)
        return dict(
            name=name,
            reference=ref,
            hit=h.sum() / self.N,
            ndcg=d.sum() / self.N,
            bytes=c.sum() / self.I,
            immediate=i,
            loss_hit=lh,
            loss_ndcg=ld,
            hit_se=sh,
            ndcg_se=sd,
            hit_upper=lh + Z * sh,
            ndcg_upper=ld + Z * sd,
            saving=sav,
            bytes_se=sb,
            saving_lower=sav - Z * sb,
            pass_both=bool(
                lh + Z * sh <= MARGINS[0] + 1e-12 and ld + Z * sd <= MARGINS[1] + 1e-12
            ),
            min_wire=min(int(t.bytes[t.index[name]].min()) for t in self.trials),
            max_wire=max(int(t.bytes[t.index[name]].max()) for t in self.trials),
        )


SIMPLE = {"history", "canonical", "old-grid", "rank", "pop", "reach", "turnover"}
VALUE = {"impact", "plug", "source", "learn", "transfer", "residual", "safe"}
FAMILIES = {
    "plain": {"history"},
    "exact": {"canonical"},
    "legacy-grid": {"old-grid"},
    "reach": {"reach"},
    "geometry": {"turnover"},
    "simple": SIMPLE,
    "value": VALUE,
    "plugin": {"plug"},
    "empirical": {"source"},
    "learned": {"learn", "residual", "safe"},
    "transfer": {"transfer"},
}


def pick(rows, methods, margin=MARGINS):
    eligible = [
        r
        for r in rows
        if parse(r["name"]).method in methods
        and r["hit_upper"] <= margin[0] + 1e-12
        and r["ndcg_upper"] <= margin[1] + 1e-12
    ]
    exact = next(r for r in rows if parse(r["name"]).method == "canonical")
    return min(
        eligible + [exact], key=lambda r: (r["bytes"], -r["ndcg"], -r["hit"], r["name"])
    )


def allocation(rows, methods):
    eligible = [
        r
        for r in rows
        if parse(r["name"]).method in methods
        and parse(r["name"]).mode == "cap"
        and parse(r["name"]).scope == 1
        and parse(r["name"]).cap == 1004
    ]
    ref = next(r for r in rows if r["name"] == REF)
    # Protect rank quality while comparing use of the full cap. All candidates face the same hard budget.
    eligible = [r for r in eligible if r["ndcg"] >= ref["ndcg"] - 0.001]
    return max(eligible + [ref], key=lambda r: (r["hit"], r["ndcg"], -r["bytes"]))


def summary(ds, dates, tag):
    p = Paired(ds, dates, tag)
    rows = [p.stats(n) for n in p.names]
    write(ART / "summaries" / f"{ds}-{tag}.csv", rows)
    return rows


def decision(rows):
    choice = {f: pick(rows, m)["name"] for f, m in FAMILIES.items()}
    choice["reference"] = REF
    for f, methods in [("fixed_simple", SIMPLE), ("fixed_value", VALUE)]:
        choice[f] = allocation(rows, methods)["name"]
    for h, d, label in [
        (0.0, 0.0, "zero"),
        (0.001, 0.0005, "strict"),
        (0.005, 0.003, "loose"),
    ]:
        for f, m in [("simple", SIMPLE), ("value", VALUE)]:
            choice[label + "_" + f] = pick(rows, m, (h, d))["name"]
    return choice


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("ds")
    p.add_argument("dates", nargs="*")
    p.add_argument("--tag", default="sweep")
    a = p.parse_args()
    rows = summary(a.ds, a.dates or old_origins(a.ds)[-3:], a.tag)
    selected = decision(rows)
    for key in ["reference", "exact", "simple", "value", "fixed_simple", "fixed_value"]:
        r = next(r for r in rows if r["name"] == selected[key])
        print(
            key,
            r["name"],
            *(
                round(r[k], 5)
                for k in ["bytes", "hit", "ndcg", "hit_upper", "ndcg_upper"]
            ),
            flush=True,
        )
