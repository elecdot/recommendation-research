"""Find, without candidate outcomes, actual choices on which a pair update can matter."""

import argparse
import json

import numpy as np

from kuairand_data import ART, RANDOM, Environment, read_events
from ranking_study import COHORTS, FROZEN, MAX_GAP, feature_table, run_models


def best_reversal(base, updated):
    # Require both models to express a strict preference. Maximize the weaker logit margin.
    i, j = np.triu_indices(len(base), 1)
    gap = base[i]-base[j]
    new_gap = updated[i]-updated[j]
    discord = gap*new_gap < 0
    if not discord.any():
        return None
    strength = np.where(discord, np.minimum(abs(gap), abs(new_gap)), -1)
    pick = np.argmax(strength)
    return int(i[pick]), int(j[pick])


def challenge(env, log, fits):
    anchors, first, second = [], [], []
    eligible_viewers = []
    # At prediction only A's response is permitted. Replace every candidate label with
    # zero while selecting; actual outcomes are fetched after the identities are fixed.
    blinded = log.copy()
    for field in ("y", "click", "like"):
        blinded[field] = 0
    user, video, timestamp = log.u, log.v, log.time
    new = ~np.asarray(env.seen[user, video]).ravel()
    for begin in range(0, len(log), 1500):
        aindex, cindex, offsets = [], [], []
        for idx in range(begin, min(begin+1500, len(log))):
            used = {video[idx]}
            pool = []
            for j in range(idx+1, min(idx+13, len(log))):
                if user[j] != user[idx] or timestamp[j]-timestamp[idx] > MAX_GAP:
                    break
                if timestamp[j] <= timestamp[idx] or not new[j] or video[j] in used:
                    continue
                # Later candidates must also have distinct presentation times.
                if pool and timestamp[j] == timestamp[pool[-1]]:
                    continue
                used.add(video[j])
                pool.append(j)
            if len(pool) >= 2:
                offsets.append((idx, len(cindex), len(cindex)+len(pool)))
                eligible_viewers.append(user[idx])
                aindex.extend([idx]*len(pool))
                cindex.extend(pool)
        if not offsets:
            continue
        cand = blinded[cindex]
        x, info = feature_table(env, (log[aindex], cand, cand))
        _, scores = run_models(x, info, fits)
        for idx, lo, hi in offsets:
            pair = best_reversal(scores["pair_prior"][lo:hi], scores["forced_always"][lo:hi])
            if pair is not None:
                i, j = pair
                anchors.append(idx)
                first.append(cindex[lo+i])
                second.append(cindex[lo+j])
    if not anchors:
        raise RuntimeError("No disagreement in entire cohort")
    x, info = feature_table(env, (log[anchors],log[first],log[second]))
    _, scores = run_models(x, info, fits)
    for name, score in scores.items():
        info[name+"_b"], info[name+"_c"] = np.split(score, 2)
    info["eligible_viewers"] = np.asarray(eligible_viewers)
    return info


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("phase", choices=("develop", "test"))
    args = parser.parse_args()
    env = Environment()
    fits = json.loads(FROZEN.read_text())
    for cohort in (("validation",) if args.phase == "develop" else ("confirmation", "replication")):
        groups, lo, hi = COHORTS[cohort]
        events = read_events(RANDOM, groups, lo, hi)
        sample = challenge(env, events, fits)
        loc = ART / "events" / (cohort+"-challenge.npz")
        np.savez_compressed(loc, **sample)
        print(cohort, len(sample["eligible_viewers"]), len(sample["u"]), len(np.unique(sample["u"])))


if __name__ == "__main__":
    main()
