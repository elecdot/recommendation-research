# Local experiment environments

Resources observed on elecdot's WSL2 laptop on 2026-12-02.

| Compute resource | Available environment |
| --- | --- |
| Intel Core i9-13900H, 20 logical CPUs visible to the process | The root uv project provides Python 3.12, NumPy, and SciPy. CPU parallelism is available across independent processes and within numerical operations that support threaded execution. [Root environment](../README.md#research-environment) |
| NVIDIA GeForce RTX 4060 Laptop GPU, 8188 MiB of VRAM | The LightGCN uv project includes CUDA-enabled PyTorch. A tensor allocation and readback succeeded on the GPU from the WSL2 host. [Environment details](lightgcn/README.md) |

Run these probes from the repository root to check what the current session can see.

```sh
nproc
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv
uv run --project environments/lightgcn --locked python -c "import torch; print(torch.cuda.is_available())"
```

During verification, the same PyTorch environment reported `True` on the host and `False` inside the restricted sandbox. The historical LightGCN smoke script explicitly selects CPU for its own run.
