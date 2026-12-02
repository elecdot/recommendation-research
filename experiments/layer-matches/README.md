# Which LightGCN layer matches survive compression?

**Agent-led opening experiment · LastFM · 2026-12-02**

On one frozen LightGCN checkpoint, adding a match between a user's listening history and a candidate artist recovered 23 more held-out user–artist pairs than it displaced from the top ten. After layer-wise binarization, the same term displaced 7 more pairs than it recovered. At 24 bytes per vector, combining the layers before encoding gave the highest Recall@10 and NDCG@10 among the compact representations tested. [Original research questions](../../agents/layer-matches/2026-12-02-lightgcn-questions.md)

## What the two cross-layer terms measure

Let $u_0$ and $i_0$ be the initial user and candidate embeddings, and $u_1$ and $i_1$ their embeddings after one round of neighbor aggregation. One-layer LightGCN averages the two embeddings on each side before taking their inner product. Dropping the common factor of $1/4$ leaves the same-layer score $D=u_0^\top i_0+u_1^\top i_1$ and two cross-layer terms. [LightGCN, equations 3–5](https://arxiv.org/pdf/2002.02126#page=4)

- **History-item match, $u_1^\top i_0$.** Each artist in the user's training history contributes an inner product with the candidate. FISM also uses latent similarities between historical and candidate items. This experiment asks how sensitive that signal is to quantization. [FISM](https://chbrown.github.io/kdd-2013-usb/kdd/p659.pdf)
- **Candidate-listener match, $u_0^\top i_1$.** Each training listener of the candidate contributes an inner product with the current user. LightGCN's symmetric degree normalization supplies the weights in both terms. Taking an inner product of concatenated layer codes preserves only same-layer terms explicitly. BiGeaR++ uses layer-wise codes, scales, weights and distillation, and its ablations include quantizing only the final output. Here the layer weights and checkpoint are fixed so that only the scoring rule changes within each representation. [BiGeaR++, equations 5–7](https://arxiv.org/pdf/2506.02750#page=6) · [Layer-wise quantization ablation](https://arxiv.org/pdf/2506.02750#page=18)

## Ranking the same candidates

The 373 evaluation users had 2,081 held-out user–artist pairs. Each user could rank any of the 4,489 artists except those in their training history. A hit is a held-out pair in the top ten. Recall and NDCG are averages over users. Overlap is the average fraction of the top ten shared with full floating-point LightGCN. Gains and losses count pairs entering and leaving the top ten relative to the same-layer score in the corresponding precision. The fused code is compared with the layer-wise binary same-layer score.

| Representation | Scoring rule | Hits | Gained / lost | Recall@10 | NDCG@10 | Overlap |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Floating point | Same-layer | 239 | 0 / 0 | 0.117790 | 0.105450 | 93.27% |
| Floating point | Same-layer + history-item | 262 | 33 / 10 | 0.127346 | 0.112039 | 87.56% |
| Floating point | Same-layer + candidate-listener | 233 | 16 / 22 | 0.114868 | 0.101436 | 91.80% |
| Floating point | All four terms | 242 | 15 / 12 | 0.118402 | 0.105305 | 100.00% |
| Layer-wise binary | Same-layer | 214 | 0 / 0 | 0.105555 | 0.091357 | 63.54% |
| Layer-wise binary | Same-layer + history-item | 207 | 11 / 18 | 0.101165 | 0.089655 | 61.23% |
| Layer-wise binary | Same-layer + candidate-listener | 198 | 10 / 26 | 0.096413 | 0.089317 | 65.36% |
| Layer-wise binary | All four terms | 210 | 8 / 12 | 0.102382 | 0.089532 | 65.15% |
| Fused binary | Two codes for the final vector | 221 | 53 / 46 | 0.108056 | 0.099529 | 77.45% |

Each binary representation uses **24 bytes per user or item vector**. Each of its two codes has 64 packed sign bits and one float32 scale, the mean absolute coordinate value of the vector being encoded. The layer-wise scheme spends one code on each layer. The fused scheme averages the layers, encodes that vector, then encodes its residual with the second code. Extra cross-layer matches reuse the stored codes and add inner products. The byte count covers the persistent vector payload. The pilot simulated device-side candidate scoring on an Intel Core i9-13900H CPU.

## Locating the loss

After observing the reversal, the agent held the binary same-layer score fixed at 214 hits and changed only the extra history-item term. Adding that term with both sides binarized gave 207 hits. Restoring precision on the user side alone gave 217, on the item side alone 223, and on both sides 233. These controls spend extra precision to locate sensitivity. A deployment method would need to compete with the fused code at the same byte budget.

The candidate-listener term also illustrates a choice of outcome. Adding it to the binary same-layer score increased overlap with the original ranking from 63.54% to 65.36% while reducing held-out hits from 214 to 198. All scoring rules used the same checkpoint trained with the full floating-point score. Whether independently trained embeddings show the same sensitivity to user-side or item-side precision remains open. If fusion continues to win, it supplies a simple deployment baseline.

## Reproduction and checks

From the repository root, run the command below with the pinned historical LightGCN environment. It exports a fresh copy of the upstream code, trains the model, evaluates the scoring rules and prints the results. The reported run directory contains the log and checkpoint. [Environment setup](../../environments/lightgcn/README.md) · [Training command](run_lastfm.sh) · [Scoring and evaluation](lastfm_probe.py)

```sh
bash experiments/layer-matches/run_lastfm.sh
```

- **Data and split.** Upstream revision `947ca2b3b1d2d3545b114145710cb06c4e57b3d2` supplies the LastFM split. Its training file, `data1.txt`, contains 42,135 lines. Evaluation uses users with held-out interactions whose zero-based ID is divisible by five. The training entry point uses the same subset for periodic evaluation. The evaluation and training pairs are disjoint. Score ties are broken by ascending artist ID.
- **Training and evaluation.** One propagation layer, 64 dimensions, seed 2020 and 30 epochs selected before training. The run used upstream BPR, Adam, the Python negative sampler, a learning rate of 0.001, L2 coefficient of 0.0001, batches of 2,048 and dropout disabled. PyTorch 2.11.0+cu128 ran on CPU with NumPy 2.5.5 and SciPy 1.18.1. The diagnostic expands the inner products in float64 and stores the binary scales in float32.
- **Verification.** Two clean exports trained from scratch produced the same checkpoint, SHA-256 `103ff2ad304fa612669ba84680fb6859dc2393914d200ab3dfaa751becd9375a`. The upstream `LightGCN.getUsersRating` entry point reproduced 242 full-precision hits, Recall@10 of 0.118402 and NDCG@10 of 0.105305. The expanded floating-point score matched the inner product of the combined vectors for every candidate. Binary scores were checked against XOR bit counts.
- **Preliminary checkpoint.** An earlier feasibility check used layers 0 and 1 of a local three-layer LastFM checkpoint and recovered only 8 held-out pairs with all four floating-point terms. That observation prompted training the reproducible one-layer model above. The earlier file is `code/checkpoints/lgn-lastfm-3-64.pth.tar` in the upstream checkout, SHA-256 `c115602ef27d11ed7a3cdc2fb2ec5fc8e9d6f7b6564bab89bd4bf316248d864f`. Its training duration is unknown. Passing that checkpoint as the scoring script's positional argument repeats the feasibility check.
