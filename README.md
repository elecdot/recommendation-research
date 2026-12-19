# Lightweight recommendation research

This undergraduate thesis explores lightweight recommendation and the collaborative information that makes a difference to users' recommendations. Resource-constrained environments motivate the work. The application, method, and deployment setting are research choices. LightGCN is one starting point.

## Where to start

| If you want to… | Open |
| --- | --- |
| Understand the thesis, its scope, and what counts as evidence | [Research charter](docs/01_research_charter.md) |
| Prepare for the next supervisor discussion or resume the main research question | [Current work](docs/current_work.md) |
| Discover a research question or continue an agent-led study | [Agent-led studies](agents/README.md) |
| Work in this repository as an agent | [AGENTS.md](AGENTS.md) |

## Research environment

Install uv on a fresh machine, then run the commands below from the repository root. The Python 3.12 environment includes NumPy and SciPy for CPU-based numerical work and sparse interaction matrices. [uv installation guide](https://docs.astral.sh/uv/getting-started/installation/)

```sh
uv sync --locked
uv run --locked python -c "from scipy.sparse import eye; print(eye(3).nnz)"
```

The check prints `3`. Add dependencies shared by project work with `uv add` and keep the resulting manifest and lockfile together.

The earlier LightGCN reproduction has its own uv project, pinned upstream revision, and one-epoch check on synthetic data. Use it when working with that implementation. [LightGCN setup](environments/lightgcn/README.md)

## Research records

Start a mainline reading or discussion note under `docs/` when there is evidence or a decision to keep. A mainline study with runnable code can use `experiments/<question>/` for its scripts, configuration, and results. Link the relevant record from [current work](docs/current_work.md).

Keep compact evidence alongside the question that produced it. Large local downloads, checkpoints, and raw logs can live under `artifacts/<question>/`, which Git ignores. Record how to retrieve or regenerate any such artifact used in a finding.

The [artifact inventory and restore commands](artifacts/README.md) locate the short-video inputs, the archived EASE model packages and the data, fitted models and event-level results from three earlier studies.
