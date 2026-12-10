"""Fit and evaluate candidate rankings on pairs of separately observed impressions."""

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit

from kuairand_data import (
    ART, RANDOM, RESULTS, STANDARD, Environment, file_digest, logit, rate, read_events,
)


COHORTS = {
    "fit": ((4, 5), 20220427, 20220430),
    "validation": ((4, 5), 20220501, 20220501),
    "confirmation": ((6, 7), 20220502, 20220508),
    "replication": ((8, 9), 20220502, 20220508),
}
MAX_GAP = 48 * 3600 * 1000
MODELS = ("appeal", "content", "audience", "profile", "state", "compact", "joint_audience", "one_sided",
          "pair_prior", "always", "agreement", "support_rule")
FROZEN = Path(__file__).parent / "frozen-model.json"


def episodes(env, candidate_log, anchor_log=None):
    """Predict both subsequent outcomes before observing either one."""
    b, c = candidate_log[:-1], candidate_log[1:]
    if anchor_log is None:
        a, b, c = candidate_log[:-2], b[1:], c[1:]
    else:
        # The release's epoch time is smaller than 10^13. Strictly earlier anchor.
        old = anchor_log.u * 10**13 + anchor_log.time
        index = np.searchsorted(old, b.u * 10**13 + b.time, side="left") - 1
        keep = index >= 0
        a, b, c = anchor_log[index[keep]], b[keep], c[keep]
    ok = ((a.u == c.u) & (a.u == b.u) & (a.time < b.time) & (b.time < c.time)
          & (c.time-a.time <= MAX_GAP) & (a.v != b.v) & (a.v != c.v) & (b.v != c.v))
    for target in (b, c):
        ok &= ~np.asarray(env.seen[target.u, target.v]).ravel()
    return a[ok], b[ok], c[ok]


def feature_table(env, episode):
    a, b, c = episode
    m = len(a)
    if not m:
        raise ValueError("No eligible triples")
    u = np.tile(a.u, 2)
    av = np.tile(a.v, 2)
    cv = np.r_[b.v, c.v]
    ay = np.tile(a.y, 2)
    ac = np.tile(a.click, 2)
    cat = env.catalog
    pa, pb = env.standard_rate[av], env.standard_rate[cv]
    graph = env.item_graph.features(av, cv, pa, pb)
    # Topic panel rates shrink toward the corresponding item's ordinary rate. The
    # signed topic slope itself uses only topic-level counts.
    topic = env.tag_graph.features(av, cv, pa, pb)
    profile = env.profile
    user_p = rate(profile.user_n[u], profile.user_y[u], profile.overall, 10)
    # Compute overlap without allocating a row-by-tag matrix for every impression.
    overlap = np.empty(len(cv), bool)
    for start in range(0, len(cv), 10000):
        sl = slice(start, start+10000)
        overlap[sl] = np.any(cat.tags[av[sl]] & cat.tags[cv[sl]], axis=1)
    same_author = (cat.author[av] == cat.author[cv]) & (cat.author[cv] > 0)
    same_music = (cat.music[av] == cat.music[cv]) & (cat.music[cv] > 0)
    a_sec = np.log1p(np.maximum(cat.seconds[av], 0))
    sec = np.log1p(np.maximum(cat.seconds[cv], 0))
    te, tr = profile.lookup(u, cv, "tag")
    le, lr = profile.lookup(u, cv, "length")
    ae, ar = profile.lookup(u, cv, "author")
    length_match = (cat.length[av] == cat.length[cv]) & (cat.length[cv] != 0)
    centered = ay - env.random_rate[av]
    lifted = np.log1p((np.expm1(graph["support"])*1000)
                      / np.sqrt((1+env.item_n[av])*(1+env.item_n[cv])))
    base = [logit(env.random_rate[cv]), logit(pb), np.log1p(env.item_n[cv]), sec,
            logit(user_p), np.log1p(profile.user_n[u])]
    base += [(cat.length[cv] == k) for k in (0, 1, 2, 3, 4)]
    exposure = [te, le, ae, overlap, same_author, same_music, length_match,
                np.abs(a_sec-sec), topic["support"]]
    content = [overlap, same_author, same_music, length_match, np.abs(a_sec-sec)]
    history = [tr, lr, ar, topic["a_rate"], topic["b_rate"], logit(env.random_rate[av])]
    # State only terms are identical for the two candidates of each episode.
    state = [ay, ac, ay*logit(user_p), ac*logit(user_p)]
    compact = [centered*overlap, centered*same_author, centered*same_music,
               centered*length_match, centered*np.abs(a_sec-sec), centered*logit(pb),
               centered*logit(env.random_rate[cv]), centered*topic["slope"], centered*te,
               centered*tr, ac*overlap, ac*length_match]
    compact += [centered*(cat.length[cv] == k) for k in (0, 1, 2, 3, 4)]
    prior = [graph["slope"], graph["slope"]*graph["stable"]]
    interaction = centered*graph["slope"]
    matrices = {
        "appeal": np.column_stack(base),
        "content": np.column_stack(base+content),
        "audience": np.column_stack(base+exposure),
        "profile": np.column_stack(base+exposure+history),
        "state": np.column_stack(state),
        "compact": np.column_stack(compact),
        "joint_audience": np.column_stack([graph["support"], lifted]),
        "one_sided": np.column_stack([graph["a_rate"], graph["b_rate"],
                                      graph["a_rate"]*graph["b_rate"], centered*graph["b_rate"],
                                      centered*graph["a_rate"]]),
        "pair_prior": np.column_stack(prior),
        "always": interaction[:, None],
        "agreement": (interaction*graph["stable"])[:, None],
    }
    # Look up a support-matched activation probability without consulting the sign.
    stratum = np.searchsorted([3, 6, 12, 24, 48], graph["min_n"]).astype(int)
    pair_key = av.astype(np.uint64)*7583 + cv.astype(np.uint64)
    # SplitMix64 finalizer as a deterministic, seeded random fraction per ordered pair.
    key = pair_key + np.uint64(20261210)
    key = (key ^ (key >> 30)) * np.uint64(0xbf58476d1ce4e5b9)
    key = (key ^ (key >> 27)) * np.uint64(0x94d049bb133111eb)
    coin = ((key ^ (key >> 31)) >> 11).astype(float) / 2**53
    return matrices, {
        "u": a.u, "anchor": a.v, "anchor_y": a.y, "anchor_click": a.click,
        "b": b.v, "c": c.v, "b_y": b.y, "c_y": c.y, "day": b.date,
        "a_time": a.time, "b_time": b.time, "c_time": c.time,
        "b_like": b.like, "c_like": c.like,
        "b_n": graph["n"][:m], "c_n": graph["n"][m:],
        "b_stable": graph["stable"][:m], "c_stable": graph["stable"][m:],
        "b_variable": graph["variable"][:m], "c_variable": graph["variable"][m:],
        "b_stratum": stratum[:m], "c_stratum": stratum[m:],
        "b_coin": coin[:m], "c_coin": coin[m:],
        "b_r": graph["slope"][:m], "c_r": graph["slope"][m:],
        "a_q": env.random_rate[a.v], "b_q": env.random_rate[b.v], "c_q": env.random_rate[c.v],
    }


def equal_viewer_weights(user):
    return 1 / np.bincount(user)[user]


def fit_logistic(x, y, weight, offset=None, positive=False):
    weight = weight / weight.sum()
    center = np.average(x, axis=0, weights=weight) if offset is None else np.zeros(x.shape[1])
    scale = np.maximum(np.sqrt(np.average((x-center)**2, axis=0, weights=weight)), .02)
    z = np.clip((x-center)/scale, -15, 15)
    if offset is None:
        z = np.column_stack([np.ones(len(y)), z])
        offset = np.zeros(len(y))
    ridge = 0.00025
    def objective(beta):
        eta = offset + z @ beta
        loss = np.dot(weight, np.logaddexp(0, eta)-y*eta) + .5*ridge*(beta @ beta)
        grad = z.T @ (weight*(expit(eta)-y)) + ridge*beta
        return loss, grad
    opt = minimize(objective, np.zeros(z.shape[1]), jac=True, method="L-BFGS-B",
                   bounds=[(0, None)]*z.shape[1] if positive else None,
                   options={"maxiter": 500, "ftol": 1e-12, "gtol": 1e-8})
    if not opt.success:
        raise RuntimeError(opt.message)
    return {"center": center.tolist(), "scale": scale.tolist(), "beta": opt.x.tolist()}


def predict(fit, x, offset=None):
    z = np.clip((x-fit["center"])/fit["scale"], -15, 15)
    beta = np.array(fit["beta"])
    if offset is None:
        return beta[0] + z @ beta[1:]
    return offset + z @ beta


PARENT = {"state": "profile", "compact": "state", "joint_audience": "compact",
          "one_sided": "joint_audience", "pair_prior": "one_sided",
          "always": "pair_prior", "agreement": "pair_prior", "support_rule": "pair_prior"}


def run_models(table, info, fits=None):
    train = fits is None
    if train:
        fits = {}
    if train:
        y = np.r_[info["b_y"], info["c_y"]]
        w = np.tile(equal_viewer_weights(info["u"]), 2)
    pool = lambda suffix: np.r_[info["b_"+suffix], info["c_"+suffix]]
    variable, stable, stratum = pool("variable"), pool("stable"), pool("stratum")
    if train:
        probabilities = []
        for k in range(6):
            subset = variable & (stratum == k)
            probabilities.append((sum(w[subset]*stable[subset]) + .5) / (sum(w[subset]) + 1))
        fits["support_probabilities"] = probabilities
    support = variable & (pool("coin") < np.array(fits["support_probabilities"])[stratum])
    table["support_rule"] = table["always"]*support[:, None]
    info["b_support"], info["c_support"] = np.split(support, 2)
    scores = {}
    for model in MODELS:
        offset = scores[PARENT[model]] if model in PARENT else None
        parameter = "always" if model in ("agreement", "support_rule") else model
        if train and parameter == model:
            fits[model] = fit_logistic(table[model], y, w, offset, model == "always")
        scores[model] = predict(fits[parameter], table[model], offset)
    # Fixed nonzero probability-scale challenge. This also exercises negative fitted results.
    for model in ("always", "agreement", "support_rule"):
        scores["forced_"+model] = scores["pair_prior"] + 8*table[model][:, 0]
    return fits, scores


def choose(x, y):
    difference = x-y
    return np.where(difference > 1e-12, 1., np.where(difference < -1e-12, 0., .5))


def work(env, cohort, source, fits=None):
    groups, start, end = COHORTS[cohort]
    target = read_events(STANDARD if source == "SS" else RANDOM, groups, start, end)
    old = read_events(STANDARD, groups, start, end) if source == "SR" else None
    ep = episodes(env, target, old)
    table, info = feature_table(env, ep)
    fits, scores = run_models(table, info, fits)
    outputs = dict(info)
    summary = {}
    w = equal_viewer_weights(info["u"])
    for model, score in scores.items():
        sb, sc = np.split(score, 2)
        h = choose(sb, sc)
        value = h*info["b_y"]+(1-h)*info["c_y"]
        loss = (np.logaddexp(0, sb)-info["b_y"]*sb + np.logaddexp(0, sc)-info["c_y"]*sc)/2
        summary[model] = [float(np.average(x, weights=w)) for x in (value, loss)]
        outputs[model+"_b"] = sb
        outputs[model+"_c"] = sc
    directory = ART / "events"
    directory.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(directory / f"{cohort}-{source}.npz", **outputs)
    return fits, {"users": len(np.unique(info["u"])), "triples": len(w), "value_loss": summary}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("develop", "test"))
    args = parser.parse_args()
    env = Environment()
    RESULTS.mkdir(parents=True, exist_ok=True)
    summary = {}
    if args.phase == "develop":
        fits, summary["fit-RR"] = work(env, "fit", "RR")
        for source in ("RR", "SR", "SS"):
            _, summary["validation-"+source] = work(env, "validation", source, fits)
        FROZEN.write_text(json.dumps(fits, indent=2, allow_nan=False)+"\n")
    else:
        fits = json.loads(FROZEN.read_text())
        for cohort in ("confirmation", "replication"):
            for source in ("RR", "SR", "SS"):
                _, summary[f"{cohort}-{source}"] = work(env, cohort, source, fits)
    summary["model_sha256"] = file_digest(FROZEN)
    output = RESULTS / f"{args.phase}-metrics.json"
    output.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n")
    print(output)
    for key, val in summary.items():
        if isinstance(val, dict):
            print(key, val["users"], val["triples"], val["value_loss"]["compact"])


if __name__ == "__main__":
    main()
