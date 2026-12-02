"""Matched quantization-aware BPR fine-tuning of fused and layer-aware scorers."""

import argparse
import copy
from hashlib import sha256
import json
import os
import re

import numpy as np
import torch
from torch.nn import functional as F

from data import ART, CORPORA
from methods import Builder, Spec
from ranking import Backbone, ROT, View, parity
from train import Triples, layers, model_dir, numpy_layers, torch_graph


@torch.no_grad()
def quantized(x, kind):
    if kind.startswith("rb"):
        value = torch.zeros_like(x)
        for _ in range(int(kind[2:])):
            error = x - value
            scale = error.abs().mean(dim=1, keepdim=True)
            value = value + torch.where(error >= 0, scale, -scale)
        return value
    if kind.startswith("ll"):
        bits = int(kind[2:])
        levels = 8 if bits == 4 else 2**bits
        y = x.abs() if bits == 4 else x
        centers = y.sort(dim=1).values.reshape(len(y), levels, -1).mean(dim=2)
        for _ in range(6):
            idx = torch.searchsorted(((centers[:, 1:]+centers[:, :-1])/2).contiguous(), y.contiguous())
            counts = torch.zeros_like(centers).scatter_add_(1, idx, torch.ones_like(y))
            sums = torch.zeros_like(centers).scatter_add_(1, idx, y)
            centers = torch.where(counts > 0, sums / counts.clamp_min(1), centers)
        centers = centers.half().float()
        idx = torch.searchsorted(((centers[:, 1:]+centers[:, :-1])/2).contiguous(), y.contiguous())
        values = centers.gather(1, idx)
        return torch.where(x < 0, -values, values) if bits == 4 else values
    bits, groups = (int(k) for k in re.findall(r"\d+", kind))
    v = x.reshape(len(x), groups, -1)
    last = 2**bits - 1
    if kind[0] == "a":
        lo, hi = v.amin(dim=2, keepdim=True), v.amax(dim=2, keepdim=True)
        step = (hi-lo)/last
        return (lo + step * ((v-lo)/step.clamp_min(1e-20)).round().clamp(0, last)).reshape_as(x)
    scale = v.square().mean(dim=2, keepdim=True).sqrt() * {1: 0.8, 2: 0.51, 4: 0.16}[bits]
    for _ in range(5):
        levels = 2 * ((v / scale.clamp_min(1e-20) + last)/2).round().clamp(0, last) - last
        scale = (v*levels).sum(dim=2, keepdim=True) / levels.square().sum(dim=2, keepdim=True)
    scale = scale.half().float()
    return (scale*(2*((v/scale.clamp_min(1e-20)+last)/2).round().clamp(0, last)-last)).reshape_as(x)


def straight(x, kind):
    return x + (quantized(x, kind)-x).detach()


def item_channels(p, d, spec):
    if spec.basis == "parity":
        return [straight(p+d, spec.k1), straight(p-d, spec.k2)]
    value = p + spec.mix * d
    first = straight(value, spec.k1)
    if spec.basis == "single":
        return [first]
    second = d if spec.basis == "contrast" else value - first + spec.gamma*d
    return [first, straight(second, spec.k2)]


def fields(base, graph, depth, rot):
    states = layers(base, graph, depth)
    even = sum(states[::2]) / len(states[::2])
    odd = sum(states[1::2]) / len(states[1::2])
    p, d = (even + odd)/2, (even - odd)/2
    return (p @ rot, d @ rot) if rot is not None else (p, d)


def query_channels(p, d, coeff, number):
    result = [coeff[:, 2*j, None]*p + coeff[:, 2*j+1, None]*d for j in range(number)]
    return [q.half().float() for q in result] if number == 2 else result


def score_view(base, graph, depth, spec, coeff, rot, groups, nu, view):
    with torch.no_grad():
        p, d = fields(base, graph, depth, rot)
        idx = view.users
        q = query_channels(p[idx], d[idx], coeff[groups[idx]], 2 if spec.k2 else 1)
        pieces = []
        for start in range(nu, len(p), 4096):
            pieces.append(item_channels(p[start:start+4096], d[start:start+4096], spec))
        tables = [torch.cat(x) for x in zip(*pieces)]
        scores = []
        for start in range(0, len(idx), 64):
            candidates = view.ids[start:start+64]
            scores.append(sum((query[start:start+64, None, :]*tab[candidates]).sum(dim=2)
                              for query, tab in zip(q, tables)).cpu().numpy())
    return float(view.metrics(np.vstack(scores))["ndcg"].mean())


def adapted(model, file):
    replica = copy.copy(model)
    u, i = numpy_layers(model.fit, np.load(file), model.depth)
    replica.up, replica.ud = parity(u)
    replica.ip, replica.idiff = parity(i)
    return replica


def fit_one(model, rate, family, mode, start, device, cal, select, restart=None):
    folder = model_dir(model.name, model.depth, model.seed)
    name = f"qat-{rate}-{family}-{mode}"
    dest, meta = folder / (name+".npy"), folder / (name+".json")
    spec = Spec(**start["spec"])
    signature = sha256(json.dumps([start, model.fingerprint, "bpr-v1"], sort_keys=True).encode()).hexdigest()
    if meta.exists() and dest.exists() and json.loads(meta.read_text())["signature"] == signature:
        return
    base = torch.nn.Parameter(torch.as_tensor(np.load(folder/(restart or "base.npy")), device=device))
    weights = torch.nn.Parameter(torch.tensor(start["coeff"], dtype=torch.float32, device=device))
    graph = torch_graph(model.fit, device)
    groups = torch.as_tensor(model.groups, device=device, dtype=torch.long)
    rot = torch.as_tensor(ROT, device=device) if spec.rotate else None
    tu = torch.as_tensor(model.up, device=device)
    ti = torch.as_tensor(model.ip, device=device)
    nu = model.fit.shape[0]
    treatment = mode.removeprefix("long-")
    triples = Triples(model.fit, model.seed + (431 if restart else 430))
    hard = np.load(ART/model.name/"train-hard.npy",mmap_mode="r") if treatment.startswith("hard") else None
    lr=0.00025 if restart else 0.0005
    optimizer = torch.optim.Adam([{"params":[base], "lr":lr}, {"params":[weights], "lr":2*lr}])
    batch = 2048 if model.name == "lastfm" else 8192
    best, best_step, log = -np.inf, 0, []
    schedule=(0,150,400,800,1200,1800) if restart else (0,50,150,300,600)
    for step in range(schedule[-1]+1):
        if step in schedule:
            quality = score_view(base, graph, model.depth, spec, weights, rot, groups, nu, cal)
            log.append([step, quality])
            if quality > best:
                best, best_step = quality, step
                saved = base.detach().cpu().numpy().copy()
                saved_w = weights.detach().cpu().numpy().copy()
        if step == schedule[-1] or (restart and step in schedule and step>=800 and step-best_step>=800):
            break
        u, pos, neg = triples.draw(batch)
        if hard is not None:
            half=batch//2
            neg[:half]=hard[u[:half],triples.rng.integers(hard.shape[1],size=half)]
        u, pos, neg = [torch.as_tensor(x, dtype=torch.long, device=device) for x in (u, pos, neg)]
        p, d = fields(base, graph, model.depth, rot)
        q = query_channels(p[u], d[u], weights[groups[u]], 2 if spec.k2 else 1)
        ids = torch.cat((pos, neg)) + nu
        item = item_channels(p[ids], d[ids], spec)
        scores = sum((query * (tab[:batch] - tab[batch:])).sum(dim=1) for query, tab in zip(q, item))
        loss = F.softplus(-scores).mean()
        if treatment == "distill" or treatment.startswith("hard"):
            with torch.no_grad():
                target = ((tu[u]*(ti[pos]-ti[neg])).sum(dim=1) / 2).sigmoid()
            loss = loss + F.binary_cross_entropy_with_logits(scores/2, target)
        reg = (base[u].square().sum() + base[ids].square().sum()) / (2*batch)
        optimizer.zero_grad(set_to_none=True)
        (loss + 1e-4*reg).backward()
        optimizer.step()
    tmp = dest.with_suffix(".pending.npy")
    np.save(tmp, saved)
    os.replace(tmp, dest)
    builder = Builder(adapted(model, dest))
    packed, size = builder.score(select, spec, saved_w)
    metrics = select.metrics(packed)
    result = dict(signature=signature, adapted_hash=sha256(saved.tobytes()).hexdigest(), spec=spec.json(), coeff=saved_w.tolist(), family=family, mode=mode,
                  base=dest.name, initial=start, best_step=best_step, cal=best, history=log, bytes=size,
                  select=float(metrics["ndcg"].mean()), recall=float(metrics["recall"].mean()))
    tmp_meta = meta.with_suffix(".pending.json")
    tmp_meta.write_text(json.dumps(result, indent=2)+"\n")
    os.replace(tmp_meta, meta)
    print(model.name, model.depth, model.seed, rate, family, mode, best_step, result["select"], flush=True)


def run(name, depth, seed, device, rates, modes=("bpr","distill")):
    model = Backbone(name, depth, seed)
    cal, select = [View(name, part, 256, model.groups) for part in ("cal","select")]
    for rate in rates:
        source = model_dir(name, depth, seed) / f"search-{rate}.json"
        choices = json.loads(source.read_text())["choices"]
        for family, start in choices.items():
            for mode in modes:
                init=start
                if mode=="hard-standard":
                    kind="s2g4" if rate==24 else "s4g8"
                    ks="rb1" if rate==24 else "rb2"
                    spec=Spec("single",kind) if family=="fused" else Spec("parity",ks,ks)
                    w=[1,0,0,0] if family=="fused" else [0.2,0.2,0.8,-0.8]
                    init=dict(spec=spec.json(),coeff=[w]*3,tag="fixed-standard")
                fit_one(model, rate, family, mode, init, device, cal, select)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", choices=CORPORA)
    parser.add_argument("depth", type=int)
    parser.add_argument("seed", type=int)
    parser.add_argument("--device", choices=("cpu","cuda"), default="cuda")
    parser.add_argument("--rates", nargs="+", type=int, default=[24,48])
    args = parser.parse_args()
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32 = False
    run(args.dataset, args.depth, args.seed, args.device, args.rates)
