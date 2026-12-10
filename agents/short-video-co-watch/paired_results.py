"""Viewer-paired uncertainty, scope bounds and a planted response check."""

import argparse
import csv
import json

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logsumexp
from scipy.stats import t

from kuairand_data import ART, RESULTS
from ranking_study import choose, equal_viewer_weights, fit_logistic


COMPARISONS = (
    ("appeal", "coin"), ("content", "appeal"), ("audience", "content"), ("audience", "appeal"),
    ("profile", "audience"),
    ("state", "profile"), ("compact", "state"), ("joint_audience", "compact"),
    ("one_sided", "joint_audience"), ("pair_prior", "one_sided"),
    ("always", "pair_prior"), ("agreement", "pair_prior"), ("agreement", "always"),
    ("agreement", "support_rule"), ("forced_always", "pair_prior"),
    ("forced_agreement", "pair_prior"), ("forced_agreement", "forced_support_rule"),
    ("always", "compact"), ("decision_always", "pair_prior"), ("decision_agreement", "pair_prior"),
    ("strong_always", "pair_prior"),
)
# All listed contrasts in both independently held user cohorts. Only RR ranking
# intervals are in this primary family. Other outcomes are explicitly descriptive.
FAMILY = 3 * len(COMPARISONS)  # two disjoint cohorts plus their pooled target


def average(x, u):
    _, inv = np.unique(u, return_inverse=True)
    return np.bincount(inv, weights=x)/np.bincount(inv)


def band(x, u, family=1):
    by_user = average(x, u)
    center = float(by_user.mean())
    if len(by_user) <= 1:
        return center, np.nan, np.nan
    width = t.ppf(1-.025/family, len(by_user)-1) * by_user.std(ddof=1) / np.sqrt(len(by_user))
    return center, center-width, center+width


def upper_bounded(means, alpha):
    """One-sided mixture of mean tests for independent viewer values in [-1,1]."""
    stakes = np.array([.02,.08,.2,.45,.7,.9,.99])
    lognum = np.log1p(-means[:, None]*stakes).sum(axis=0)
    def equation(m):
        return (logsumexp(lognum-len(means)*np.log1p(-stakes*m))
                - np.log(len(stakes)) + np.log(alpha))
    if equation(1) < 0:
        return 1.
    return brentq(equation,-1,1)


def metrics(z, model):
    if model == "coin":
        choice = np.full(len(z["u"]), .5)
        # Coin is a ranking reference; proper scoring uses the fixed donor rate model.
        lb = np.log(z["b_q"]/(1-z["b_q"]))
        lc = np.log(z["c_q"]/(1-z["c_q"]))
    else:
        lb, lc = z[model+"_b"], z[model+"_c"]
        choice = choose(lb, lc)
    value = choice*z["b_y"] + (1-choice)*z["c_y"]
    loss = (np.logaddexp(0, lb)-lb*z["b_y"] + np.logaddexp(0, lc)-lc*z["c_y"])/2
    return choice, value, loss


def paired(z, model, base, family, selection=None, exact=False):
    if selection is None:
        selection = np.ones(len(z["u"]), bool)
    user = z["u"][selection]
    if not len(user):
        return {}
    ch, val, loss = metrics(z, model)
    ref_ch, ref_val, ref_loss = metrics(z, base)
    move = ch[selection] != ref_ch[selection]
    delta = (val-ref_val)[selection]
    score_delta = (ref_loss-loss)[selection]
    value, low, high = np.array(band(delta, user, family))*1000
    sd, sd_lo, sd_hi = band(score_delta, user)
    safe_lo = safe_hi = None
    if exact:
        user_mean = average(delta,user)
        safe_lo = -1000*upper_bounded(-user_mean,.025/family)
        safe_hi = 1000*upper_bounded(user_mean,.025/family)
    return dict(users=len(np.unique(user)), episodes=len(user), switches=int(move.sum()),
                switch_users=len(np.unique(user[move])), switch_per_1000=1000*average(move,user).mean(),
                favorable_per_1000=1000*average(np.maximum(delta,0),user).mean(),
                unfavorable_per_1000=1000*average(np.maximum(-delta,0),user).mean(),
                gain_per_1000=value, lo=low, hi=high, bounded_lo=safe_lo, bounded_hi=safe_hi,
                exposure_gain_per_1000=1000*delta.mean(),
                chosen_long_per_1000=1000*average(val[selection],user).mean(),
                log_loss_gain=sd if base!="coin" else None, loss_lo=sd_lo if base!="coin" else None,
                loss_hi=sd_hi if base!="coin" else None)


def scopes(z):
    return {
        "all": np.ones(len(z["u"]),bool),
        "any_pair_exposed": np.maximum(z["b_n"],z["c_n"]) > 0,
        "any_nonzero_slope": np.maximum(abs(z["b_r"]),abs(z["c_r"])) > 0,
        "both_halves_variable": z["b_variable"] | z["c_variable"],
        "any_agreement": z["b_stable"] | z["c_stable"],
        "support_matched": z["b_support"] | z["c_support"],
        "anchor_long": z["anchor_y"] == 1,
        "anchor_not_long": z["anchor_y"] == 0,
        "within_one_hour": z["c_time"]-z["a_time"] <= 3600000,
        "over_one_hour": z["c_time"]-z["a_time"] > 3600000,
    }


def audit(z):
    u = z["u"]
    w = equal_viewer_weights(u)
    group = scopes(z)
    out = {"episodes":len(u),"viewers":len(np.unique(u)),
           "anchor_long":np.average(z["anchor_y"],weights=w),
           "b_long":np.average(z["b_y"],weights=w),"c_long":np.average(z["c_y"],weights=w),
           "b_like":np.average(z["b_like"],weights=w),"c_like":np.average(z["c_like"],weights=w),
           "lag_ac_hours_median":np.median((z["c_time"]-z["a_time"])/3600000),
           "unequal_outcomes":np.average(z["b_y"]!=z["c_y"],weights=w)}
    if "eligible_viewers" in z:
        eu = z["eligible_viewers"]
        out.update(eligible_anchors=len(eu),eligible_viewers=len(np.unique(eu)),
                   disagreement_anchors_per_1000=1000*float(
                       (np.bincount(u,minlength=27285)[np.unique(eu)] /
                        np.bincount(eu,minlength=27285)[np.unique(eu)]).mean()))
    _, val, _ = metrics(z,"pair_prior")
    for name, mask in group.items():
        out[name+"_fraction"] = np.average(mask,weights=w)
        if name in ("any_pair_exposed","any_nonzero_slope","any_agreement"):
            # Even a clairvoyant update restricted to these episodes cannot do better.
            attainable = mask*(np.maximum(z["b_y"],z["c_y"])-val)
            v, lo, hi = np.array(band(attainable,u))*1000
            out[name+"_oracle_gain"] = v
            out[name+"_oracle_lo"] = lo
            out[name+"_oracle_hi"] = hi
            out[name+"_oracle_bounded_hi"] = 1000*upper_bounded(average(attainable,u),.05/9)
    return out


def read(cohort, source):
    with np.load(ART/"events"/f"{cohort}-{source}.npz") as archive:
        return dict(archive)


def write_rows(name, rows):
    with (RESULTS/name).open("w",encoding="utf-8",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def add_strength(z, name, gate, strength):
    for endpoint in ("b","c"):
        base = z["pair_prior_"+endpoint]
        z[name+"_"+endpoint] = base + strength/8*(z["forced_"+gate+"_"+endpoint]-base)


def set_strengths(phase):
    path = RESULTS.parent / "decision-settings.json"
    if phase == "test":
        return json.loads(path.read_text())["chosen"]
    dev = read("validation","RR")
    chosen, table = {}, {}
    for gate in ("always","agreement"):
        table[gate] = {}
        for strength in (0,.5,2,8,32):
            add_strength(dev,"probe",gate,strength)
            _,v,_ = metrics(dev,"probe")
            table[gate][strength] = float(average(v,dev["u"]).mean())
        # With an exact tie keep the smaller strength.
        chosen[gate] = max(table[gate],key=table[gate].get)
    path.write_text(json.dumps({"chosen":chosen,"validation":table},indent=2)+"\n")
    return chosen


def add_decisions(z, strengths):
    for gate,strength in strengths.items():
        add_strength(z,"decision_"+gate,gate,strength)
    add_strength(z,"strong_always","always",32)
    return z


def matched_pairs(random, regular):
    fields = ("u","b_time","c_time","b","c")
    def keys(z):
        return list(zip(*(z[k].tolist() for k in fields)))
    indices = {key:i for i,key in enumerate(keys(regular))}
    left, right = [], []
    for i,key in enumerate(keys(random)):
        if key in indices:
            left.append(i)
            right.append(indices[key])
    return ({k:v[left] for k,v in random.items()}, {k:v[right] for k,v in regular.items()})


def plant(training, test, seed):
    """Condition on actual queries and opportunities. Generate only candidate outcomes."""
    def components(z):
        base = np.r_[z["pair_prior_b"],z["pair_prior_c"]]
        fixed = np.r_[z["forced_always_b"],z["forced_always_c"]]
        return base, (fixed-base)/8
    rng = np.random.default_rng(seed)
    base, x = components(training)
    wt = np.tile(equal_viewer_weights(training["u"]),2)
    test_base, tx = components(test)
    n = len(test["u"])
    rows = []
    for true_slope in (0, 8, 32):
        y = rng.binomial(1, expit(base+true_slope*x))
        fit = fit_logistic(x[:,None],y,wt,base,positive=True)
        fitted = fit["beta"][0]/fit["scale"][0]
        # Use the same feature clipping as the actual fitting pipeline.
        predicted = test_base+fit["beta"][0]*np.clip(tx/fit["scale"][0],-15,15)
        p = expit(test_base+true_slope*tx)
        ch = choose(predicted[:n],predicted[n:])
        ref = choose(test_base[:n],test_base[n:])
        optimal = choose(p[:n],p[n:])
        u = test["u"]
        known = 1000*average((ch-ref)*(p[:n]-p[n:]),u).mean()
        ceiling = 1000*average((optimal-ref)*(p[:n]-p[n:]),u).mean()
        # Simulated episode outcomes are independent conditional on the preserved
        # context. Reused opportunities need not agree across synthetic episodes.
        yb,yc = np.split(rng.binomial(1,p),2)
        value,lo,hi = np.array(band((ch-ref)*(yb-yc),u))*1000
        rows.append(dict(planted=true_slope,fitted=fitted,known_rank_gain=known,
                         best_rank_gain=ceiling,drawn_rank_gain=value,lo=lo,hi=hi))
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("develop","test"))
    args = parser.parse_args()
    rows, subgroup, matched, positive = [], [], [], []
    counts = {}
    strengths = set_strengths(args.phase)
    train = read("fit","RR")
    pooled = []
    for ci,cohort in enumerate(("validation",) if args.phase=="develop" else ("confirmation","replication")):
        rr = add_decisions(read(cohort,"RR"),strengths)
        pooled.append(rr)
        for source in ("RR","SR","SS","challenge"):
            z = rr if source=="RR" else add_decisions(read(cohort,source),strengths)
            counts[cohort+"-"+source] = audit(z)
            family = FAMILY if source=="RR" and args.phase=="test" else 1
            for model,base in COMPARISONS:
                record = paired(z,model,base,family,exact=source in ("RR","challenge"))
                rows.append(dict(cohort=cohort,source=source,model=model,base=base,**record))
            if source in ("RR","challenge"):
                for name,sel in scopes(z).items():
                    for model,base in (("compact","state"),("always","pair_prior"),
                                       ("forced_always","pair_prior"),("forced_agreement","forced_support_rule")):
                        record = paired(z,model,base,1,sel)
                        if record:
                            subgroup.append(dict(cohort=cohort,source=source,scope=name,
                                                 model=model,base=base,**record))
        for kind,z in zip(("random_A","ordinary_A"),matched_pairs(rr,read(cohort,"SR"))):
            for model,base in (("audience","appeal"),("compact","state"),("always","pair_prior"),
                               ("forced_always","pair_prior")):
                matched.append(dict(cohort=cohort,anchor=kind,model=model,base=base,
                                    **paired(z,model,base,1)))
        for source,z in (("RR",rr),("challenge",read(cohort,"challenge"))):
            for row in plant(train,z,20261211+ci):
                positive.append(dict(cohort=cohort,source=source,**row))
    if len(pooled)==2:
        together = {k:np.r_[pooled[0][k],pooled[1][k]] for k in pooled[0]}
        if len(np.intersect1d(pooled[0]["u"],pooled[1]["u"])):
            raise ValueError("Confirmatory viewers overlap")
        counts["pooled-RR"] = audit(together)
        for model,base in COMPARISONS:
            rows.append(dict(cohort="pooled",source="RR",model=model,base=base,
                             **paired(together,model,base,FAMILY,exact=True)))
    prefix = args.phase
    write_rows(prefix+"-effects.csv",rows)
    write_rows(prefix+"-subgroups.csv",subgroup)
    write_rows(prefix+"-shared-targets.csv",matched)
    write_rows(prefix+"-planted.csv",positive)
    (RESULTS/(prefix+"-scope.json")).write_text(json.dumps(counts,indent=2,allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
