# When do randomized aggregate tables settle an archival decision?

19 December 2026 · Development check using previously opened Jester files

## Question

We have a fixed file of complete ratings. Suppose we can retain the joint item-pair table and partition it across uniformly randomized groups. How much uncertainty about conditional hits remains after those releases? How many of a fixed menu's best decisions can be certified from the counts? Is this worth retaining group tables for?

The alternatives include direct conditional decision storage, exact triples, a complete histogram and a matched-bit sample of rows. This is a retrospective finite-file compression experiment, with prospective uncertainty over the **new random partition only**. It uses no new holdout. Both files have already been analyzed in the [earlier comparison](../aggregation/panel-results.md). An earlier group-label experiment measured moment errors on training records, then evaluated rankings on separate files. Here the archive and evaluation file coincide by design. No future-person, exposure or causal claim is intended.

## Fixed workload and inputs

Use all complete ten-answer profiles from the second and third volumes of Jester Dataset 1, as decoded in the [original protocol](../aggregation/panel-protocol.md). There are 23,494 and 24,904 profiles. Use the original binary score >0. A query reveals two positions, chosen uniformly without replacement, and their values on a uniformly chosen profile. Select a remaining position to obtain a positive answer. Score all 45 unordered position pairs and all four answer cells, weighted by their exact empirical frequencies. Never export row identifiers or ratings.

Take balanced groups with g=floor(N/b), b in {8,16,32,64,128,256,512,1024}. Group sizes differ by at most one. For each release use one permutation, with public sizes and no access to membership at decoding. Use 32 independent permutations per scale with seed tuple (401598, volume, b, replicate), NumPy default RNG and zero-based replicate. Tables are exact integers, including all singles. The estimates can use the global pair table for free. No access to earlier partitions is allowed.

## Comparisons

1. Global unpartitioned Fréchet intervals on the 120 triple cells 111, and global maximum-entropy (ME) choice from the pair table. The latter is a heuristic point estimate.
2. Deterministic intervals from adding exact three-column ranges per group. Other columns can impose further constraints. No global optimality claim for this decoder. Note when the per-triple interval is a singleton.
3. Intersect those ranges with the three weighted projection intervals per triple based on uniform grouping. Use [Lee and Kim, Theorem 1](https://arxiv.org/pdf/2608.04900#page=3) with finite-population inflation factor and union error 0.05 across 360 two-sided tests within a single release. A simple self-contained variant with factor 2 can be compared. Clip intervals inward to integer counts with a small outward tolerance. If an intersection is empty revert to deterministic bounds. Point ranking uses the average of the three role estimates clipped to the deterministic interval, with the interval midpoint when all slopes vanish.
4. Use the same permutation to retain complete row prefixes at the matched fixed-width payload. For each triple, the sign of the product of its three sign-coded ratings is observed in the sample. Use the weighted bound with the finite-population correction for the product, union error 0.05 across 120 triples. Intersect with deterministic ranges using the exact sample and the residual global pairs. Recover the triple count from its sign product and global low-order counts. A complete sample recovers the exact decisions.
5. Full-file oracle, always given the entire file, and direct codes. The 180 argmax indices alone fit in 540 bits at eight choices per cell with an agreed order. All 120 triple cells cost 120 ceil(log₂(N+1)) bits and answer later choices under different shortlists. A complete ten-bit histogram also has a simple fixed-width representation. No code is claimed to be optimal.

Each statistical technique has its own 95% simultaneous coverage requirement for one release. The comparison across scales does not select one and retain that coverage. We report conditional ambiguity for **unweighted utility of a positive rating**, with no switch charge. The tie rule is smallest original item index.

## Costs and evaluation

Group-table payload is the sum over all groups except a largest one of 55 ceil(log₂(size+1)) bits. The last table follows by subtraction. Sample cost is 10 bits per complete row, so retain min(N, floor(payload/10)). These are representation lengths under the stated encodings. Analytical time, recipient computation and profile sensitivity differ. Do not assign a privacy meaning to an aggregate.

For each set of intervals report mean width and RMSE in triple-frequency units, fraction of triples exactly determined by the intervals, simultaneous coverage of all 120 truths, empirical accuracy of the suggested deterministic choice, fraction of request mass on which a single file-optimal action is certified, and worst upper bound for the excess hit probability of that choice on this file. Include a conservative code length for storing all 180 tie-broken answers conditional on the proposed intervals. At every cell keep candidates whose upper hit count reaches the largest lower count. A mixed-radix code uses ceil(log₂(product of candidate set sizes)) bits. If the full target is known at ingestion, one extra flag can select a fallback to all 540 bits whenever the oracle map does not lie in these sets. This makes that code exact even on confidence failures. The code pertains to the fixed menu. Store all outcome tables and report randomization standard errors. The costs of computing these bounds must not be equated with the costs of retaining their inputs.
