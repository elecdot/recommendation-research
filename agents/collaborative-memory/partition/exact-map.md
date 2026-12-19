# How many whole answer maps fit one release?

19 December 2026 · Follow-up to the [finite-file plan](plan.md) at `71c8e3b`, after opening its results. The exact calculation below was added for the smallest nominal group size.

**Finding.** Across the 64 separate releases no global 111 count among the 120 triples was uniquely determined. Yet a decoder using only the released counts could name the smallest-index optimum on average for 95.68% and 98.82% of requests in volumes 2 and 3. Recovering the entire tie-broken answer map for every compatible file required an average of 7.875 and 2.3125 additional fixed-length bits, respectively. These are averages over releases of integer lengths computed separately for each release.

| Fixed file, 32 partitions each | Jester 1 volume 2 | Jester 1 volume 3 |
|---|---:|---:|
| Groups per release | 2,936 | 3,113 |
| Group payload given global pairs (bits) | 645,700 | 684,640 |
| Universal optimum, request mass (SE) | 0.959587 (0.001282) | 0.988723 (0.000650) |
| Universal smallest-index answer, mass (SE) | 0.956846 (0.001228) | 0.988162 (0.000595) |
| Cells with varying smallest-index answers, mean (range) | 8.1875 (5–11) | 2.3125 (1–4) |
| Feasible whole maps, range | 32–768 | 2–16 |
| Minimum additional fixed-length bits, mean (SE) | 7.875 (0.214) | 2.3125 (0.130) |
| Minimum additional fixed-length bits, range | 5–10 | 1–4 |
| Releases with fewer maps than the product of cell counts | 24/32 | 5/32 |
| Releases saving at least one bit over that product | 8/32 | 0/32 |

[Per-release results](exact-map.csv) · [Means, ranges and randomization standard errors](exact-map-summary.csv). The SE is the sample standard deviation across the 32 partition draws divided by $\sqrt{32}$. It does not measure sampling uncertainty about future people. Each draw stands alone. No decoder sees another partition.

For example, on replicate 0 of volume 2 each of eight varying cells admitted two answers. Only 184 of the 256 combinations could occur together. Both counts require eight bits. On replicate 2 the count fell from 2,048 to 472, saving two bits. On replicate 0 of volume 3 all four combinations of two varying cells occurred.

**Cost boundary.** Suppose the group release already exists, and both sides know it. The encoder sees the full file at ingestion and can send a supplement. Given $M$ feasible maps, two different maps must get distinct messages, while a shared lexicographic enumeration permits transmission by rank. This proves the fixed-length optimum $\lceil\log_2 M\rceil$ for exact smallest-index answers conditional on this release. There is no confidence failure, fallback flag, probability model on compatible files or decoder runtime restriction. The result does not give a length for recovering scores or for one global code required to cover every possible release. The full 180-cell answer map can already be sent directly in 540 bits. Retaining these group tables for this task alone is expensive even compared with all ten-bit rows (234,940 and 249,040 bits).

## Information available

Following [the original extraction and column order](../aggregation/panel-protocol.md), the calculation uses only the previously opened second and third files of Jester Dataset 1. Their 23,494 and 24,904 complete rows were thresholded at rating $>0$. With $g=\lfloor N/8\rfloor$ groups, the second file has six groups of nine and the rest of eight, and the third has all groups of eight. Use the NumPy default generator seeded by `[401598, volume, 8, rep]` with `rep` from 0 through 31. The 45 unordered input pairs are equally likely and a row is uniform in the file. Hence each of the 180 input cells has weight equal to its count divided by $45N$. The eight remaining actions are ordered by increasing original item number.

Only sizes and within-group binary Gram matrices including the diagonals enter the decoder. The global matrix equals their sum, so knowing it and all but the first largest group gives the same constraints. Membership, original ordering, other releases and any global histogram are unavailable. The uncertainty set contains every binary file consistent with this one release. Each choice of one consistent histogram per group can be concatenated, including repeated rows. The randomization used to make the release adds no further restriction on which binary files are consistent. The actual file belongs to this set. Its earlier public analysis is not decoder side information.

## Exact calculation

1. **Local histograms.** For binary atom $x$ let $v=(1,2x-1)$ as a column. The augmented $11\times11$ Gram $G=\sum vv^\top$ follows from the size and the binary Gram. Any atom present even once satisfies $(v^\top w)^2\le w^\top G w$ for every integer $w$. The [support test](enhance.py) proposes an integer witness for each atom using a rounded, capped regularized inverse and excludes it only on strict integer violation. With $n\le9$ and coefficient bound $2^{18}$, both sides are at most $9(11^2 2^{18})^2 < 2^{54}$ and the intermediate products also fit signed 64-bit integers. Accuracy of the proposed direction can affect search effort only.
2. **Exhaustive branching.** The public pairs give all four counts 00, 01, 10, 11 per pair. The [solver](exact_map.py) assigns a nonnegative integer multiplicity to every surviving atom. If one atom alone covers a pair cell its multiplicity equals the residual count. Otherwise the solver branches over all integers from zero through the smallest residual it covers. Subtract used counts, reject negative or uncovered nonzero residuals, and accept only exact zero residual at completion. This covers every histogram once. Keep its 120 triple counts in memory and merge identical vectors for subsequent feasibility tests.
3. **Universal choices.** For a fixed input pair and output $i$, the hit counts in order 00, 01, 10, 11 are known affine offsets plus $(+1,-1,-1,+1)$ times that triple's 111 count. Let $L_{ij}$ be the minimum of the hit difference $S_i-S_j$ over compatible files for this input cell. Because choices of histograms are unrestricted across groups, sum the separate group minima **of the differences**. The minimizing files can vary by rival. A single action $i$ is optimal for every file exactly when $L_{ij}\ge0$ for each $j$. It is always the prescribed answer exactly when $L_{ij}\ge\mathbf1\{j<i\}$ for each $j$. The reported universal mass includes a cell if such an $i$ exists.
4. **Candidate reduction.** A prescribed answer $i$ must satisfy $-L_{ji}\ge\mathbf1\{j<i\}$ for all $j$. These are necessary conditions. Each unresolved cell in these 64 releases has two survivors, verified to occur individually in the final feasible maps. The solver stops if more than two survive. Since the prescribed winner is among them, the score difference $d$ of later minus earlier determines the winner exactly, with the later winning only if $d\ge1$.
5. **Joint maps.** Write the vector of remaining differences as $d=d_0+\sum_g z_g$, where $z_g$ is one whole vector from group $g$. For candidate signs $s_j\in\{-1,+1\}$ require $s_jd_j\ge\mathbf1\{s_j=+1\}$. Set $m_{gj}=\max_{z_g}s_jz_{gj}$. The resulting problem chooses one nonnegative loss vector $(m_{gj}-s_j z_{gj})_j$ per group with sum bounded componentwise by $s_jd_{0j}+\sum_g m_{gj}-\mathbf1\{s_j=+1\}$. The solver rejects options exceeding a cap, subtracts unavoidable coordinate minima, resolves blocks with an all-zero option, and removes coordinates whose worst remaining sum fits. A nonnegative integer weighting can reject a branch when the sum of minimum weighted losses exceeds the weighted budget. All surviving branches are searched until a witness or exhaustion. Count the feasible sign vectors. Distinct compatible histograms with the same decisions contribute just once.

## What does the tie convention cost?

This further sensitivity check permits any optimal action in each cell. It has a different coding objective. For each message the decoder returns one map. For every compatible file at least one of these maps must attain its optimum in every cell. The encoder knows which file is present. A map may serve several files that disagree on their smallest-index answers.

| Same 32 releases per file | Volume 2 | Volume 3 |
|---|---:|---:|
| Minimum number of messages, range | 32–652 | 2–14 |
| Minimum fixed-length bits for any optimum, mean (SE) | 7.375 (0.209) | 2.21875 (0.140) |
| Mean bits saved by dropping the tie convention | 0.5 | 0.09375 |
| Releases saving exactly one bit | 12/32 | 3/32 |
| Releases saving exactly two bits | 2/32 | 0/32 |

[Per release](exact-map-weak.csv) · [Summary](exact-map-weak-summary.csv) · [Solver](exact_weak.py). For example, on volume 2 replicate 1, selecting a prescribed answer everywhere needed 280 messages (nine bits). Allowing any optimum needed exactly 192 messages (eight bits).

First choose a common optimum where possible. For an input still unresolved, any potentially optimal action $i$ must satisfy $-L_{ji}\ge0$ for each $j$. The code verifies that here exactly two survive on every remaining input, the same two as for the canonical rule. A file then imposes the signs of its **nonzero** differences on these coordinates, leaving any zero difference free. A proposed partial sign pattern is feasible if some compatible file has all the specified strict signs. This uses the same integer solver with threshold one in either direction and no constraint on the unspecified coordinates.

The family of feasible partial patterns is closed under deleting requirements. To find its maximal elements, the solver tests full strict patterns, marks their restrictions feasible, and checks any remaining pattern whose immediate restrictions are feasible, in increasing order of the coordinate masks. Every feasible pattern extends to a maximal one. A codebook must have at least one answer vector extending each maximal pattern, and this suffices. In general, several maximal patterns can share an extension, so the solver includes a finite set cover search.

**Observed simplification.** On each of the 64 releases every maximal pattern already specifies every remaining coordinate. Thus all of these full strict patterns are individually necessary. Together they suffice even when the actual file has ties. This extension property was checked on the observed releases. It need not hold for an arbitrary set of feasible differences.

## Verification and reproduction

These checks passed for all 193,568 groups. Across 64 separate releases the two global methods classified the same 7,975 of 14,612 candidate patterns as feasible. The totals count patterns separately per release and carry no joint coding interpretation.

The [independent check](exact_check.py) constructs local solutions by extending columns as bit masks with given populations and pair intersections. Within still-tied row prefixes it places ones first, so every histogram has exactly one sorted representative. This method needs no support filter. It compares the entire multiset of triple vectors, including multiplicities, then counts hits directly by bit intersections. It independently checks the universal inequalities and the reduced group options. A second global solver propagates the set of reachable budget vectors by dynamic programming, capping any coordinate above its worst remaining cost. It compares the entire set of feasible sign patterns against the branch search. Both solvers also face full Cartesian enumeration on 400 small synthetic instances including ties.

For arbitrary ties the check computes every full strict pattern by dynamic programming. Starting with these patterns it recursively adds strict sign requirements that shrink the surviving set. If an inclusion-minimal collection rules out all full strict patterns, each of its signs must shrink the surviving set when added, so this search reaches it. The check verified by dynamic programming that each of the 92 such collections across the releases was impossible even with every other sign free. Any failure of the extension property would contain one of these obstructions. A separate synthetic test compared the maximal patterns and minimum cover with exhaustive enumeration of both compatible choices and candidate codebooks on 250 small instances.

The data checksums below are SHA-256 of the decoded `.npy` inputs. The [reader](../aggregation/jester_input.py) pins the original archive hashes. Run from the repository root with the locked uv project, using the scripts versioned with this note, [evaluate.py](evaluate.py), [enhance.py](enhance.py) and [panel.py](../aggregation/panel.py). Intermediate group tables, atom multiplicities, individual rows and answer maps stay in memory.

~~~bash
export UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
ulimit -v 3000000
sha256sum artifacts/collaborative-memory/aggregation/jester-{2,3}.npy
# 9dbe43dc5e6d0a1b15fd78713e223041ab73ad9cdc1bcf9b7045a7ca0432ff90  volume 2
# 0576cb0971b221151a701e5e1bb0222d5e1741397a4f52811c1623f6883c0381  volume 3
uv run --locked --offline python agents/collaborative-memory/partition/exact_map.py
uv run --locked --offline python agents/collaborative-memory/partition/exact_weak.py
uv run --locked --offline python agents/collaborative-memory/partition/exact_check.py
~~~
