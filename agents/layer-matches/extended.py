"""Challenge the selected policies with teacher compilation, PQ and four raw depths."""

import argparse
import json
import os

import numpy as np
from scipy import optimize
from scipy.linalg import hadamard

from codec import BY_RATE, KINDS, Table, byte_view, pack_indices
from data import CORPORA
from deployment import Portable, f8_bytes, from_builder, low_rank_code, product_code, vectors
from methods import Builder, Spec, tune
from ranking import Backbone, ROT, View, dot_at
from train import model_dir, numpy_layers


def compile_score(left, right, item_weight=None, dim=64):
    """Thin QR/SVD computes the truncated SVD of XY' without the dense score matrix."""
    weight = np.ones(len(right)) if item_weight is None else np.sqrt(item_weight)
    qu, ru = np.linalg.qr(np.asarray(left, dtype=float), mode="reduced")
    qi, ri = np.linalg.qr(np.asarray(right, dtype=float)*weight[:,None], mode="reduced")
    u, s, vt = np.linalg.svd(ru @ ri.T, full_matrices=False)
    root = np.sqrt(s[:dim])
    us = (qu @ u[:, :dim])*root
    it = (qi @ vt[:dim].T)*root / weight[:,None]
    pivots = np.argmax(abs(it), axis=0)
    sign = np.where(it[pivots, np.arange(len(root))] < 0, -1, 1)
    return (us*sign).astype(np.float32), (it*sign).astype(np.float32), float((s[dim:]**2).sum()/(s**2).sum())


def binary_single(u, i, kind):
    t = Table.build(i, kind)
    return Portable((0,KINDS.index(kind),255,1), byte_view(u,"<f4"), t.rows)


class Contest:
    def __init__(self, cal, select, directory, rate):
        self.cal, self.select, self.folder, self.rate = cal, select, directory, rate
        self.rows, self.best = [], {}

    def add(self, group, name, obj, **extra):
        score, size = obj.score(self.select)
        metrics = self.select.metrics(score)
        assert size <= 16+256+256*(self.rate+4)
        row = dict(group=group, name=name, select=float(metrics["ndcg"].mean()),
                   recall=float(metrics["recall"].mean()), bytes=size, **extra)
        self.rows.append(row)
        names = [group]
        if group in ("compiled", "pq"):
            origin = "pooled" if name.startswith("original-") else "distilled"
            names.append(f"{group}-{origin}")
            if size == 16+256+256*(self.rate+4):
                names.append(f"{group}-{origin}-exact")
        for label in names:
            if label not in self.best or row["select"] > self.best[label]["select"]:
                self.best[label] = row
                path = self.folder / f"ext-{self.rate}-{label}.npz"
                tmp = path.with_suffix(".pending.npz")
                obj.save(tmp)
                os.replace(tmp, path)


def factor_teachers(model, rate, cal, builder, choice):
    # First fit the floating-point two-channel teacher. It can use different
    # item-side depth mixtures for different user-degree groups.
    f = np.stack([dot_at(u[cal.users], i, cal.ids) for i in (model.ip, model.idiff)
                  for u in (model.up, model.ud)])
    (q_global, w_global), (q_group, w_group) = tune(cal, f, "contrast")
    yield "original", model.up, model.ip
    for label, w in (("global",w_global),("degree",w_group)):
        coef = w[model.groups]
        left = np.hstack([coef[:, 2*j,None]*model.up + coef[:, 2*j+1,None]*model.ud for j in range(2)])
        yield label, left, np.hstack((model.ip, model.idiff))
    encoded = from_builder(builder, Spec(**choice["spec"]), choice["coeff"])
    q, items = vectors(encoded.layout, encoded.queries, encoded.rows, encoded.book)
    yield "layer-nominee", np.hstack(q), np.hstack(items)


def fitted_weights(features, view, prior):
    rng = np.random.default_rng(4801)
    pairs = []
    reference = np.einsum("p,pum->um", prior.ravel(), features, optimize=False)
    for r in range(len(view.users)):
        pos = np.flatnonzero(view.truth[r])
        neg = np.flatnonzero(~view.truth[r])
        if not len(pos) or not len(neg):
            continue
        hard = neg[np.argsort(-reference[r,neg], kind="stable")[:16]]
        for p in pos:
            other = np.r_[hard, rng.choice(neg, min(16,len(neg)), replace=False)]
            pairs.append((features[:,r,p,None] - features[:,r,other]).T)
    if not pairs:
        return []
    x = np.concatenate(pairs).astype(float)
    scale = np.sqrt(np.mean(x*x,axis=0)).clip(1e-6)
    x /= scale
    initial = prior.ravel()*scale
    fits = []
    for penalty in (0.01, 0.1, 1.0):
        def objective(w):
            margin = x @ w
            delta = w-initial
            loss = np.logaddexp(0,-margin).mean() + penalty*(delta@delta)/2
            grad = -(x.T @ (1/(1+np.exp(np.clip(margin,-60,60)))))/len(x) + penalty*delta
            return loss, grad
        opt = optimize.minimize(objective, initial, jac=True, method="L-BFGS-B",
                                options={"maxiter":100, "ftol":1e-10})
        fits.append((opt.x/scale).astype(np.float32).reshape(prior.shape))
    return fits


def four_depths(model, contest, rate):
    base = np.load(contest.folder/"base.npy")
    users, items = numpy_layers(model.fit, base, 3)
    width = 32 if rate == 24 else 64
    for rotate in (False, True):
        rows, decoded, projected = [], [], []
        for it in items:
            if width == 32:
                _, v = np.linalg.eigh(it.T.astype(float) @ it.astype(float))
                projection = v[:,-32:][:,::-1].astype(np.float32)
            else:
                projection = np.eye(64,dtype=np.float32)
            if rotate:
                projection = projection @ (hadamard(width)/np.sqrt(width)).astype(np.float32)
            entry = it @ projection
            scale = np.mean(abs(entry),axis=1,keepdims=True).astype("<f2" if width==32 else "<f4")
            rows.append(np.hstack((byte_view(scale,scale.dtype),pack_indices(entry>=0,1))))
            decoded.append(np.where(entry>=0, scale, -scale).astype(np.float32))
            projected.append([u @ projection for u in users])
        item_rows = np.hstack(rows)
        features = np.stack([dot_at(u[contest.cal.users], it, contest.cal.ids)
                             for us,it in zip(projected,decoded) for u in us])
        all_terms = np.full((4,4),1/16,dtype=np.float32)
        options = [("all",all_terms), ("diagonal",np.eye(4,dtype=np.float32)/4),
                   ("depth-weighted",np.diag(np.arange(1,5,dtype=np.float32)**2)/30)]
        for n,w in enumerate(fitted_weights(features, contest.cal, all_terms)):
            options.append((f"pairwise-{n}",w))
        for name, w in options:
            query = np.stack([sum(w[j,l]*projected[j][l] for l in range(4)) for j in range(4)],axis=1)
            qbytes = byte_view(query,"<f2") if width==32 else f8_bytes(query).reshape(len(query),-1)
            obj = Portable((3,width,0,1), qbytes, item_rows)
            contest.add("four", f"{name}-rot{int(rotate)}", obj, coeff=w.tolist())


def run(name, depth, seed, rates):
    model = Backbone(name, depth, seed)
    folder = model_dir(name, depth, seed)
    builder = Builder(model)
    cal, select = [View(name, part, 256, model.groups) for part in ("cal","select")]
    freq = 1+np.bincount(cal.ids.ravel(), minlength=model.fit.shape[1])
    for rate in rates:
        out = folder / f"extended-{rate}.json"
        if out.exists() and json.loads(out.read_text()).get("stratified") and json.loads(out.read_text())["checkpoint"] == model.fingerprint:
            continue
        search = json.loads((folder / f"search-{rate}.json").read_text())
        contest = Contest(cal, select, folder, rate)
        for teacher, left, right in factor_teachers(model,rate,cal,builder,search["choices"]["layer"]):
            for weighted in (False,True):
                u,i,lost = compile_score(left,right,freq if weighted else None)
                prefix = teacher + ("-frequency" if weighted else "-uniform")
                contest.add("compiled",prefix+"-reduced",low_rank_code(u,i,rate),discarded_energy=lost)
                for rot in (False,True):
                    q, it = (u@ROT,i@ROT) if rot else (u,i)
                    for kind in BY_RATE[rate]:
                        contest.add("compiled",f"{prefix}-{kind}-r{int(rot)}",binary_single(q,it,kind),
                                    discarded_energy=lost)
                if not weighted and teacher in ("original","degree"):
                    for groups in (16,32):
                        contest.add("pq", f"{prefix}-PQ{groups}", product_code(u,i,rate,groups), discarded_energy=lost)
        if depth == 3:
            four_depths(model,contest,rate)
        record = dict(checkpoint=model.fingerprint, stratified=True, choices=contest.best, candidates=contest.rows)
        tmp = out.with_suffix(".tmp")
        tmp.write_text(json.dumps(record,indent=2)+"\n")
        os.replace(tmp,out)
        print(name,depth,seed,rate,[(k,x["name"],round(x["select"],5)) for k,x in contest.best.items()],flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=CORPORA)
    parser.add_argument("depth", type=int)
    parser.add_argument("seed", type=int)
    parser.add_argument("--rates", nargs="+", type=int, default=[24,48])
    args = parser.parse_args()
    run(args.dataset,args.depth,args.seed,args.rates)
