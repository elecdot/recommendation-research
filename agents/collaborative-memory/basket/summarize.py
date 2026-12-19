"""Release aggregate tables only. The resampling unit is the customer."""
import csv
from collections import defaultdict

import numpy as np

from evaluate import write_rows
from retail import BASE, WORK

RUNS = range(12, 25)


def load_metrics(indices=RUNS, prefix="dev"):
    results = defaultdict(list)
    for i in indices:
        with np.load(WORK / f"{prefix}-{i}.npz") as record:
            for key in record.files:
                results[key].append(record[key])
            results["month"].append(np.full(len(record["info"]), i))
    return {k: np.concatenate(v, axis=0) for k, v in results.items()}


class Comparison:
    def __init__(self, info):
        self.w = info[:, 0]
        self.unit, self.clusters = np.unique(info[:, 2], return_inverse=True)
        self.n = self.w.sum()

    def mean(self, value):
        return float(np.average(value, weights=self.w))

    def interval(self, key, value):
        # Conditional on the fitted model and historical corpus. The sandwich
        # estimator accounts for repeated queries and visits by a customer.
        mean = self.mean(value)
        z = np.bincount(self.clusters, self.w * (value-mean))
        se = np.linalg.norm(z) / self.n * np.sqrt(len(z)/(len(z)-1))
        return {key: mean, key+"_lo": mean-1.96*se, key+"_hi": mean+1.96*se}


def descriptive(metrics, comp):
    rows = []
    for name, values in metrics.items():
        if values.ndim != 2 or values.shape[1] != 4:
            continue
        one, five, switch1, switch5 = values.T
        ref = {"weighted_size": "pair_size", "weighted_time": "pair_time",
               "fixed":"p"}.get(name, "pair")
        a, b = metrics[ref][:, :2].T
        switch_ref = "p" if name=="fixed" else "pair"
        rows.append(dict(name=name, reference=ref, hit1=comp.mean(one),
                         p5=comp.mean(five/5), switch_ref=switch_ref,
                         switch1=comp.mean(switch1), switch5=comp.mean(switch5),
                         win1=comp.mean(one>a), lose1=comp.mean(one<a),
                         win5=comp.mean(five>b), lose5=comp.mean(five<b),
                         **comp.interval("delta1", one-a),
                         **comp.interval("delta5", (five-b)/5)))
    return rows


def certificates(metrics, comp):
    rows = []
    for name, values in metrics.items():
        if values.ndim != 2 or values.shape[1] != 11:
            continue
        one, five, u1, u5, diff1, diff5, a1, a5, s1, s5, uncert5 = values.T
        ref = {"t":"three", "w":"weighted", "r":"weighted_time", "f":"fixed"}[name[0]]
        f1, f5 = metrics[ref][:, :2].T
        rows.append(dict(name=name, reference=ref, hit1=comp.mean(one),
                         p5=comp.mean(five/5), certified1=comp.mean(u1==0),
                         certified5=comp.mean(uncert5==0), bound5=comp.mean(u5/5),
                         changed1=comp.mean(diff1), replacements5=comp.mean(diff5/5),
                         abs1=comp.mean(a1), abs5=comp.mean(a5/5),
                         fallback_hit1=comp.mean(s1), fallback_p5=comp.mean(s5/5),
                         **comp.interval("delta1", one-f1),
                         **comp.interval("delta5", (five-f5)/5)))
    return rows


def as_rows(indices=RUNS, prefix="audit"):
    for i in indices:
        with (WORK / f"{prefix}-{i}.csv").open() as stream:
            for row in csv.DictReader(stream):
                yield {k:(v if k in ("month", "scheme") else int(v))
                       for k, v in row.items()}


def recovery(rows):
    for scheme in sorted(set(r["scheme"] for r in rows)):
        series = [r for r in rows if r["scheme"] == scheme]
        def total(key):
            return sum(r[key] for r in series)
        ret = dict(scheme=scheme, nnz=total("nnz"), raw_items=total("raw_items"),
                   first_frac=total("first")/total("rows"))
        for key in ["rows", "items", "pairs", "triples"]:
            ret[key] = total("got_"+key)/total(key)
        if "patch_rows" in series[0]:
            for key in ["patch_rows", "patch_items", "head3_rows", "head3_items"]:
                ret[key] = total(key)
        yield ret


def table(name, rows):
    def rounded(r):
        return {k:(f"{v:.8f}" if isinstance(v, (float, np.floating)) else v)
                for k,v in r.items()}
    write_rows(BASE / (name+".csv"), list(map(rounded, rows)))


def main():
    metrics = load_metrics()
    comp = Comparison(metrics["info"])
    audit = list(as_rows())
    print("customers", len(comp.unit), "orders", comp.n, "requests", len(comp.w))
    table("audit", audit)
    table("recovery", list(recovery(audit)))
    table("rankers", descriptive(metrics, comp))
    table("certificates", certificates(metrics, comp))
    month_rows = []
    for i in RUNS:
        select = (metrics["month"] == i)
        local = {k: arr[select] for k,arr in metrics.items()}
        c = Comparison(local["info"])
        row = dict(month=next(r["month"] for r in as_rows([i])),
                   customers=len(c.unit), orders=int(round(c.n)))
        for name in ["pair", "three", "weighted", "pair_time", "weighted_time",
                     "t_month", "t_shuffled", "t_head", "w_month", "w_shuffled"]:
            vals = local[name]
            row[name+"_hit1"] = c.mean(vals[:,0])
            row[name+"_p5"] = c.mean(vals[:,1]/5)
            if vals.shape[1] == 11:
                row[name+"_cert5"] = c.mean(vals[:,10]==0)
        month_rows.append(row)
    table("monthly", month_rows)
    controls = load_metrics(prefix="control")
    assert np.array_equal(metrics["info"], controls["info"])
    rows = list(as_rows(prefix="controls-audit"))
    table("control-recovery", list(recovery(rows)))
    table("control-certificates", certificates(controls, comp))
    table("fixed", [r for r in descriptive(controls, comp) if r["name"] == "fixed"])
    select = (metrics["month"] >= 18)
    clean = {k:v[select] for k,v in metrics.items()}
    clean["fixed"] = controls["fixed"][select]
    clean["f_month"] = controls["f_month"][select]
    clean["t_head_five"] = controls["t_head_five"][select]
    late = Comparison(clean["info"])
    print("late customers", len(late.unit), "orders", late.n, "requests", len(late.w))
    table("late-rankers", descriptive(clean, late))
    table("late-certificates", certificates(clean, late))


if __name__ == "__main__":
    main()
