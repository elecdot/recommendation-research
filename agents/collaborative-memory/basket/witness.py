"""One alternative corpus per partition, fixed without any evaluation requests."""
from collections import Counter, defaultdict
from itertools import combinations
import json

import numpy as np

import journey
import retail
from controls import counts_only
from evaluate import shortlist
from grocery import GroceryHistory
from orders import H, Pair, Queries, Triples, count, make_queries, triple_features
from summarize import Comparison, table
from trades import cells, switches


def predict(g, pm, beta, q, t):
    score_f = counts_only(g,q,t)
    feat = pm.features(q.pair)
    feat.update(triple_features(g,q.pair,t,np.zeros_like(t)))
    assert not any(k.startswith("tw_") for k in beta)
    score_t = sum(feat[k]*b for k,b in beta.items())
    score_t[np.arange(len(q))[:,None], q.pair] = -np.inf
    return np.stack([shortlist(score_f),shortlist(score_t)],axis=1)


def effects(g, pm, beta, oracle, moves):
    # Each move changes one triple by one, hence three potential input pairs.
    tasks = []
    for abc, delta, _ in moves:
        for a,b in combinations(abc,2):
            c, = set(abc)-{a,b}
            tasks.append((a,b,c,delta))
    result = []
    for start in range(0,len(tasks),128):
        batch = np.asarray(tasks[start:start+128])
        q = Queries(batch[:,:2],None,None,None,None)
        t, _ = oracle.scores(q.pair)
        before = predict(g,pm,beta,q,t)
        t[np.arange(len(t)),batch[:,2]] += batch[:,3]
        assert (t>=0).all()
        after = predict(g,pm,beta,q,t)
        result.append(np.stack([before,after],axis=1))
    return np.vstack(result).reshape((-1,3,2,2,5))


def sides(move):
    abc, sign, s = move
    left, right = cells(s,abc)
    return (left,right) if sign>0 else (right,left)


def build_alternative(h, groups, pm, beta, seed, rule):
    rng = np.random.default_rng(seed)
    tags = []
    for s, ids in enumerate(groups):
        tags.extend((s, x) for x in switches([h.head[j] for j in ids]))
    moves = [move for _,move in tags]
    oracle = Triples(h.head)
    decisions = effects(h.g,pm,beta,oracle,moves)
    possible = [set(),set()]
    priority = []
    pairs = []
    for move, decision in zip(moves, decisions):
        p = list(combinations(move[0], 2))
        pairs.append(set(p))
        different = (np.sort(decision[:,0]) != np.sort(decision[:,1])).any(axis=-1)
        for i in range(2):
            possible[i].update(pair for pair,flag in zip(p,different[:,i]) if flag)
        weight = np.array([h.g[a,b] for a,b in p])
        gain = weight @ different
        priority.append((int(gain[1]),int(gain[0])))
    # Opposite signs with a common background size preserve the complete
    # histogram of head basket sizes. Prevent interaction at any input pair.
    available = [Counter(h.head[j] for j in ids) for ids in groups]
    order = list(rng.permutation(len(tags)))
    if rule=="frequency":
        order.sort(key=lambda i:priority[i],reverse=True)
    negative = defaultdict(list)
    for i in order:
        group, (_,sign,s) = tags[i]
        if sign<0:
            negative[group,len(s)].append(i)
    used = set()
    selected = []
    for i in order:
        group, (_,sign,s) = tags[i]
        if sign<0 or not pairs[i].isdisjoint(used):
            continue
        for j in negative[group,len(s)]:
            if not pairs[j].isdisjoint(used | pairs[i]):
                continue
            need = Counter(sides(moves[i])[0]+sides(moves[j])[0])
            if need <= available[group]:
                available[group].subtract(need)
                used.update(pairs[i] | pairs[j])
                selected.extend([i,j])
                break
    alternative = []
    for group, ids in enumerate(groups):
        # Match each substituted head basket to a slot of the same length.
        # All times, IDs and original tail items can stay in their slots.
        rows = available[group].copy()
        for i in selected:
            if tags[i][0] == group:
                rows.update(sides(moves[i])[1])
        original = [h.head[j] for j in ids]
        bins = defaultdict(list)
        for r in rows.elements():
            bins[len(r)].append(r)
        new = [bins[len(r)].pop() for r in original]
        assert all(not b for b in bins.values())
        assert np.array_equal(count(new,H),count(original,H))
        alternative.extend(new)
    assert len(alternative)==len(h.head)
    changed = [{},{}]
    direct = Triples(alternative)
    if selected:
        q = Queries(np.array(sorted(used)),None,None,None,None)
        true_after = predict(h.g,pm,beta,q,direct.scores(q.pair)[0])
        lookup = dict(zip(map(tuple,q.pair),true_after))
        for i in selected:
            for pair, expected in zip(combinations(moves[i][0],2),decisions[i]):
                before,after = expected
                assert np.array_equal(lookup[pair],after)
                for model in range(2):
                    if set(before[model])!=set(after[model]):
                        changed[model][pair] = (before[model],after[model])
    return dict(rule=rule, moves=len(selected)), possible, changed


def score(q, changes, possible, model):
    comp = Comparison(np.column_stack([q.weight,q.order,q.customer]))
    switches = np.zeros(len(q))
    flips = np.zeros(len(q))
    difference = np.zeros(len(q))
    for j, pair in enumerate(map(tuple,q.pair)):
        if pair in possible:
            switches[j] = 1
        if pair in changes:
            flips[j] = 1
            before,after = changes[pair]
            difference[j] = q.targets[j,after].mean()-q.targets[j,before].mean()
    return dict(model=model, local_contexts=len(possible), local_mass=comp.mean(switches),
                global_contexts=len(changes), global_mass=comp.mean(flips),
                win=comp.mean(difference>0), loss=comp.mean(difference<0),
                delta_p5=comp.mean(difference))


def main():
    data = journey.load()
    h = GroceryHistory([r for r in data if r[1]<9 and "2017-07"<=r[0]<"2017-10"])
    beta = json.loads((retail.WORK/"grocery.json").read_text())["models"]["three"]
    pm = Pair.head_only(h.g)
    results = []
    for scheme,groups in [("pooled_head",[np.arange(len(h.rows))]),
                          ("head",h.groups),("head_week",h.weeks)]:
        for rule in ("frequency","random"):
            candidate = build_alternative(h,groups,pm,beta,9943,rule)
            results.append((scheme,candidate))
    q = make_queries([r for r in data if 11<=r[1]<16 and r[0]>="2017-10"],h.lookup)
    rows = []
    for scheme, (spec, possible, changed) in results:
        for i,name in enumerate(["fixed","three"]):
            rows.append(dict(scheme=scheme, **spec, **score(q,changed[i],possible[i],name)))
    table("groceries-witness",rows)


if __name__ == "__main__":
    main()
