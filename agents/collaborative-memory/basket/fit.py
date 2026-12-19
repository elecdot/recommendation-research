"""Fit rankers on earlier queries from an auxiliary cohort."""
import json

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

import retail
from orders import Pair, sampled_rows, task


def logistic(sample, selected, reg=1e-5):
    y, w = sample[:, 0].astype(float), sample[:, 1].astype(float)
    w /= w.sum()
    x = np.ascontiguousarray(sample[:, selected], dtype=float)
    mean = w @ x
    x -= mean
    std = np.sqrt(w @ (x*x))
    assert min(std) > 0
    x /= std

    def loss(p):
        logits = p[0] + x @ p[1:]
        value = w @ (np.logaddexp(0, logits) - y*logits)
        err = w * (expit(logits) - y)
        grad = np.r_[err.sum(), err @ x + reg*p[1:]]
        return value + (reg/2)*(p[1:] @ p[1:]), grad

    init = np.zeros(x.shape[1]+1)
    init[0] = np.log((w@y) / (1-w@y))
    fit = minimize(loss, init, jac=True, method="L-BFGS-B",
                   options={"ftol": 1e-10, "gtol": 1e-7, "maxiter": 500})
    assert fit.success, fit.message
    coef = fit.x[1:] / std
    print("fit", len(coef), fit.fun, fit.nit, flush=True)
    return coef


def fit():
    records = retail.load()
    sample = []
    for i in range(6, 12):
        h, q, spec = task(records, i, "fit")
        keys, sample_i = sampled_rows(h, q, Pair(h), seed=1685+i)
        print("sample", spec, sample_i.shape, flush=True)
        sample.append(sample_i)
    sample = np.vstack(sample)
    np.savez(retail.WORK / "calibration.npz", keys=keys, sample=sample)


MODELS = {
    "pair": (),
    "pair_tail": ("tail",),
    "pair_time": ("recent",),
    "pair_size": ("size",),
    "three": ("t",),
    "weighted": ("t", "tw"),
    "weighted_time": ("recent", "t", "tw"),
    "weighted_size": ("size", "t", "tw"),
}


def estimate():
    data = np.load(retail.WORK / "calibration.npz")
    keys = list(data["keys"])
    sample = data["sample"]
    assert keys[:2] == ["y", "weight"]
    models = {}
    for name, include in MODELS.items():
        def allowed(key):
            for label in ["tail", "recent", "size", "t", "tw"]:
                if key.removeprefix("weak_").removeprefix("log_").startswith(label + "_"):
                    return label in include
            return True

        selected = [i for i, k in enumerate(keys) if i>=2 and allowed(k)]
        beta = logistic(sample, selected)
        models[name] = {keys[i]: b for i, b in zip(selected, beta)}
        print(name, {k: b for k, b in models[name].items()
                     if k.startswith(("t_", "tw_"))}, flush=True)
        (retail.WORK / "models.json").write_text(json.dumps(models, indent=2))


if __name__ == "__main__":
    fit()
    estimate()
