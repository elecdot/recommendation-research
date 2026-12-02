"""Choose policies using calibration and nomination users. No test outcomes are read."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
import os
import time

import numpy as np

from data import CORPORA, HERE
from methods import Builder, Spec, specifications, tune
from ranking import Backbone, View
from train import model_dir


def version():
    names = ("search.py", "methods.py", "ranking.py", "codec.py", "calibration.cpp")
    return sha256(b"".join((HERE / x).read_bytes() for x in names)).hexdigest()


def describe(quality, base, coeff, grouped, tag):
    return dict(spec=base.json(), coeff=coeff.tolist(), grouped=grouped, tag=tag, cal=quality, family=base.family)


def nomination(model, rate):
    out = model_dir(model.name, model.depth, model.seed) / f"search-{rate}.json"
    signature = version()
    if out.is_file():
        previous = json.loads(out.read_text())
        if previous["version"] == signature and previous["checkpoint"] == model.fingerprint:
            return
    cal = View(model.name, "cal", 256, model.groups)
    select = View(model.name, "select", 256, model.groups)
    builder = Builder(model)
    buckets = defaultdict(list)
    canonical = []
    clock = time.monotonic()
    for spec in specifications(rate):
        features = builder.features(cal, spec)
        fitted = tune(cal, features, spec.basis)
        subtype = "refined-fusion" if spec.basis == "residual" and spec.gamma == 0 else spec.basis
        for grouped, (quality, coeff) in enumerate(fitted):
            entry = describe(quality, spec, coeff, grouped, subtype)
            buckets[(subtype, grouped)].append(entry)
        if spec.basis == "single" and spec.mix == 0:
            coeff = np.tile([1, 0, 0, 0], (3, 1))
            score = float(cal.metrics(features[0])["ndcg"].mean())
            canonical.append(describe(score, spec, coeff, 0, "original-fusion"))
    pool = [entry for group in buckets.values() for entry in sorted(group, key=lambda x: -x["cal"])[:3]]
    pool += canonical
    for candidate in pool:
        spec = Spec(**candidate["spec"])
        score, size = builder.score(select, spec, candidate["coeff"])
        metrics = select.metrics(score)
        candidate.update(select=float(metrics["ndcg"].mean()), recall=float(metrics["recall"].mean()), bytes=size)
        assert size == 16 + 256 + 256 * (4 + rate)
    choices = {f: max((c for c in pool if c["family"] == f), key=lambda c: c["select"])
               for f in ("layer", "fused")}
    result = dict(version=signature, checkpoint=model.fingerprint, rate=rate,
                  n_cal=sum(len(rows) for rows in buckets.values())+len(canonical),
                  n_select=len(pool), finalists=pool, choices=choices)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(result, indent=2) + "\n")
    os.replace(tmp, out)
    winners = [(name, val["spec"], round(val["select"], 5)) for name, val in choices.items()]
    print(model.name, model.depth, model.seed, rate, round(time.monotonic()-clock, 1), winners, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=CORPORA)
    parser.add_argument("depth", type=int)
    parser.add_argument("seed", type=int)
    parser.add_argument("--rates", type=int, nargs="+", default=[24, 48])
    args = parser.parse_args()
    backbone = Backbone(args.dataset, args.depth, args.seed)
    for budget in args.rates:
        nomination(backbone, budget)
