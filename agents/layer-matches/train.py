"""Fit exact LightGCN propagation with sampled BPR and validation-only stopping."""

import argparse
from hashlib import sha256
import json
import os
import time

import numpy as np
from scipy import sparse
import torch
from torch.nn import functional as F

from data import ART, CORPORA, SEEDS, labels_at, normalized, role_users


class Propagation(torch.autograd.Function):
    """The symmetric normalized bipartite matrix is its own transpose."""

    @staticmethod
    def forward(ctx, graph, values):
        ctx.graph = graph
        return torch.sparse.mm(graph, values)

    @staticmethod
    def backward(ctx, derivative):
        return None, torch.sparse.mm(ctx.graph, derivative.contiguous())


def torch_graph(fit, device):
    interaction = normalized(fit)
    graph = sparse.bmat([[None, interaction], [interaction.T, None]], format="csr")
    graph.sort_indices()
    return torch.sparse_csr_tensor(torch.from_numpy(graph.indptr), torch.from_numpy(graph.indices),
                                   torch.from_numpy(graph.data), size=graph.shape, device=device)


def layers(base, graph, depth):
    states = [base]
    for _ in range(depth):
        states.append(Propagation.apply(graph, states[-1]))
    return states


def numpy_layers(fit, base, depth):
    interaction = normalized(fit)
    users, items = [base[:fit.shape[0]]], [base[fit.shape[0]:]]
    for _ in range(depth):
        users.append(interaction @ items[-1])
        items.append(interaction.T @ users[-2])
    return users, items


class Triples:
    def __init__(self, fit, seed):
        self.fit = fit
        self.degrees = np.diff(fit.indptr)
        self.active = np.flatnonzero(self.degrees)
        rows, cols = fit.nonzero()
        keys = rows.astype(np.int64) * fit.shape[1] + cols
        self.keys = np.append(keys, np.iinfo(np.int64).max)
        self.rng = np.random.default_rng(seed)

    def draw(self, batch):
        fit, rng = self.fit, self.rng
        u = rng.choice(self.active, batch)
        p = fit.indices[fit.indptr[u] + rng.integers(self.degrees[u])]
        n = rng.integers(fit.shape[1], size=batch)
        pending = np.arange(batch)
        while len(pending):
            keys = u[pending] * np.int64(fit.shape[1]) + n[pending]
            pending = pending[self.keys[np.searchsorted(self.keys, keys)] == keys]
            n[pending] = rng.integers(fit.shape[1], size=len(pending))
        return u, p, n


@torch.no_grad()
def validate(fused, fit, val, users):
    item = fused[fit.shape[0]:]
    discounts = 1 / np.log2(np.arange(2, 12))
    total = 0.0
    for start in range(0, len(users), 128):
        ids = users[start:start + 128]
        score = fused[ids] @ item.T
        row, col = fit[ids].nonzero()
        score[row, col] = -torch.inf
        top = score.topk(10, dim=1).indices.cpu().numpy()
        hits = labels_at(val, ids, top)
        counts = val[ids].getnnz(axis=1).clip(1, 10)
        total += ((hits @ discounts) / np.cumsum(discounts)[counts - 1]).sum()
    return float(total / len(users))


def model_dir(name, depth, seed, dim=64):
    return ART / name / f"L{depth}-d{dim}-s{seed}"


def train(name, depth, seed, device, maximum, dim):
    folder = ART / name
    dest = model_dir(name, depth, seed, dim)
    dest.mkdir(parents=True, exist_ok=True)
    batch = 2048 if name == "lastfm" else 16384
    lr = 0.002 if name == "lastfm" else 0.004
    config = dict(dataset=name, depth=depth, seed=seed, dim=dim, batch=batch, lr=lr,
                  decay=1e-4, maximum=maximum, min_steps=1000, patience=8, interval=100,
                  device=device, fit_sha256=sha256((folder / "data.json").read_bytes()).hexdigest())
    record = dest / "train.json"
    if record.exists() and (dest / "base.npy").is_file() and json.loads(record.read_text())["config"] == config:
        print(f"reuse {dest.name} {name}", flush=True)
        return
    fit, val = [sparse.load_npz(folder / f"{part}.npz") for part in ("fit", "val")]
    users = role_users(name, "stop", val, 768)
    graph = torch_graph(fit, device)
    torch.manual_seed(seed)
    base = torch.nn.Parameter(torch.empty((sum(fit.shape), dim), device=device).normal_(std=0.1))
    opt = torch.optim.Adam([base], lr=lr)
    triples = Triples(fit, seed + 1)
    best, best_step, history = -1, 0, []
    start = time.monotonic()
    for step in range(1, maximum + 1):
        u, p, n = triples.draw(batch)
        u, p, n = [torch.as_tensor(a, device=device, dtype=torch.long) for a in (u, p, n)]
        p, n = p + fit.shape[0], n + fit.shape[0]
        fused = sum(layers(base, graph, depth)) / (depth + 1)
        delta = (fused[u] * (fused[p] - fused[n])).sum(dim=1)
        regularizer = (base[u].square().sum() + base[p].square().sum() + base[n].square().sum()) / (2 * batch)
        loss = F.softplus(-delta).mean() + config["decay"] * regularizer
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
        if step % config["interval"] == 0 or step == maximum:
            with torch.no_grad():
                current = sum(layers(base, graph, depth)) / (depth + 1)
                quality = validate(current, fit, val, users)
            history.append([step, quality, float(loss.detach())])
            if quality > best:
                best, best_step = quality, step
                best_base = base.detach().cpu().numpy().copy()
            print(f"{name} L{depth} s{seed} step={step} stop_ndcg={quality:.5f} best={best_step} "
                  f"elapsed={time.monotonic()-start:.1f}s", flush=True)
            if step >= config["min_steps"] and step - best_step >= config["patience"] * config["interval"]:
                break
    tmp = dest / "base.pending.npy"
    np.save(tmp, best_base)
    os.replace(tmp, dest / "base.npy")
    result = dict(config=config, best_step=best_step, stop_users=len(users), history=history,
                  base_hash=sha256(best_base.tobytes()).hexdigest(), torch=torch.__version__)
    pending = dest / "train.pending.json"
    pending.write_text(json.dumps(result, indent=2) + "\n")
    os.replace(pending, record)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("datasets", nargs="+", choices=CORPORA)
    parser.add_argument("--depths", nargs="+", type=int, default=[1])
    parser.add_argument("--seeds", nargs="+", type=int, default=list(SEEDS))
    parser.add_argument("--device", choices=("cpu", "cuda"), default="cuda")
    parser.add_argument("--steps", type=int, default=7000)
    parser.add_argument("--dim", type=int, default=64)
    args = parser.parse_args()
    torch.set_num_threads(2)
    torch.backends.cuda.matmul.allow_tf32 = False
    for depth in args.depths:
        for seed in args.seeds:
            for dataset in args.datasets:
                train(dataset, depth, seed, args.device, args.steps, args.dim)
