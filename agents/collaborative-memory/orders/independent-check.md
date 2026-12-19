# Independent replay

I wrote [independent.py](independent.py) using the [protocol](protocol.md) at
`9df4f9e` before inspecting the main implementation, the source archive, split
files or any real results. The default invocation exercises synthetic inputs.

```sh
UV_CACHE_DIR=/tmp/lightgcn-uv-cache OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 \
  MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 uv run --locked --offline python \
  agents/collaborative-memory/orders/independent.py
```

Only after the primary study has opened E, append
`--released-archive /path/to/sushi3-2016.zip` for a retrospective replay. This
reads the digest-checked order member, uses the protocol's permutation of body
positions and keeps all rows and policies in memory. Standard output is aggregate JSON.

## What the check covers

The six-item estimator uses the binary Gram on each six-subset. It removes affine
dependencies by SVD, whitens at the uniform law and applies damped Newton steps
to fit the 720 probabilities. For ME3 the free direction preserving the six
moments is the product of the three signs. Bisection equates the products of
the four probabilities in each parity class. The script also recovers the
empirical law from the public moments and the count for 111.

Each decision fingerprint hashes 37,800 unsigned bytes in C order. The axes
are the 3,150 matchings in protocol order, the three targets in sorted edge
order, and the two observed signs in remaining edge order (00, 01, 10, 11).
One means choosing the smaller identifier. Each list fingerprint hashes a
3,150-byte membership mask in the same matching order. Both use SHA-256.
Paired differences use respondent totals. Counts of helped and harmed requests
and people exclude charges. The sixth comparison deducts any charge from the
mean and both interval endpoints.

## Synthetic verification on 19 December 2026

The command above passed with the locked root environment. It checked the
order parser, direct conditional voting over 9,450 queries on a small synthetic
sample, exponential-family recovery, concentrated synthetic rankings, tie
ordering, the point gate at 472 and 473 extra hits, and agreement between the
two ways of summing list gains. On the generated 5,000-row fixture with seed
88237 the largest moment residuals were 1.28e−13 for ME6, 3.33e−16 for ME3 and
1.08e−13 for refreshed ME6. These are numerical checks on synthetic data only.
