# LightGCN reproduction environment

This directory preserves the uv manifest and lockfile from elecdot's initial LightGCN work. They select Python 3.12 on Linux x86_64 and the PyTorch 2.11 CUDA 12.8 build. The CPU check below uses the same build, so setting up this environment also downloads its CUDA dependencies.

## Prepare the source and environment

Run the commands from the research repository root. On a fresh machine, clone the upstream implementation and select the recorded revision.

```sh
mkdir -p third_party
git clone https://github.com/gusye1234/LightGCN-PyTorch.git third_party/LightGCN-PyTorch
git -C third_party/LightGCN-PyTorch switch --detach "$(cat environments/lightgcn/upstream.rev)"
```

With an existing checkout, the smoke check can use the pinned commit directly from its Git history. Keep local research runs and checkpoints in place. The parent repository ignores this checkout. [Recorded revision](upstream.rev)

```sh
uv sync --project environments/lightgcn --locked
bash environments/lightgcn/smoke.sh
```

## What the check exercises

The script exports the pinned source to a temporary directory. It generates interactions for 21 users and four items, then runs upstream evaluation, one epoch of BPR training, and a checkpoint write on CPU. The `gowalla` argument selects the upstream text-file reader. All input interactions are synthetic. Successful completion prints `LightGCN CPU smoke check passed.`

The locked environment uses the upstream Python sampler. PyTorch 2.11 emits a deprecation warning when the upstream loader constructs its sparse graph.

For a dataset comparison, record the actual data and split, evaluation protocol, configuration, seed, and execution device with the result. The upstream loader resolves data relative to the working directory and can reuse a normalized graph stored alongside the split. The training entry point writes checkpoints under its own `code/checkpoints/` directory. Use a separate working copy and graph cache for a new split or a run whose checkpoint must be retained.
