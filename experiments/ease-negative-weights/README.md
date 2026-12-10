# Does a candidate-specific deduction explain EASE’s negative weights?

The MovieLens-1M pilot uses ratings of at least four stars, disjoint fitting and validation users, 20% random held-out positives and all training-known movies outside each history. Both training-history conditions use the same 800 development users. The script checks the archive's SHA-256. The preliminary comparison motivated the [study of negative weights and ranking](../../agents/ease-negative-weight-ranking/README.md). The [literature assessment](related-work.md) traces the competing explanations.

Run from the repository root using its locked Python environment. Obtain the stable archive from [GroupLens](https://grouplens.org/datasets/movielens/1m/) and verify against the [TensorFlow Datasets checksum](https://raw.githubusercontent.com/tensorflow/datasets/master/tensorflow_datasets/url_checksums/movielens.txt).

```sh
mkdir -p artifacts/ease-negative-weights
curl --fail --location https://files.grouplens.org/datasets/movielens/ml-1m.zip -o artifacts/ease-negative-weights/ml-1m.zip
OPENBLAS_NUM_THREADS=8 OMP_NUM_THREADS=8 uv run --locked python experiments/ease-negative-weights/pilot.py
```

The treatment caps each training user's positive history at eight uniformly drawn movies. In this exploratory comparison the original warm catalog is shared across conditions, including movies that lose every training interaction after thinning. Seeds, ridge values, the training-frequency reference and exact tie ordering are in [pilot.py](pilot.py). Each row of [pilot.csv](pilot.csv) is a mean binary NDCG@100 over validation users.
