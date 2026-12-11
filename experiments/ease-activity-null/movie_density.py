"""Frozen movie positive weights and nested, sign-specific negative support budgets."""

import json
import subprocess
from fractions import Fraction
from hashlib import sha256

import numpy as np
from margins import digest_matrix
from movie_profiles import MOVIE_DATA, MOVIE_OUT, digest
from nulls import CACHE, HERE, OUT, ROOT
from scipy import sparse

LEVELS = {
    "yelp": Fraction(8080131, 1327254192),
    "p01": Fraction(1, 100),
    "p02": Fraction(2, 100),
    "p04": Fraction(4, 100),
    "p08": Fraction(8, 100),
    "movie": Fraction(3144885, 17703056),
}
ARCHIVE = CACHE / "movie-density"
RESULTS = OUT / "movie-density"
GATE = RESULTS / "stage-one-gate.json"
PROTOCOL = HERE / "movie-density-protocol.md"
AUDIT = ROOT / "experiments/ease-background-range"
FINITE = AUDIT / "candidates.csv"
LIMIT = AUDIT / "limit-candidates.csv"
RESERVE_SEED = 3212111
YELP_BANK_SHA = "39a2ccd24b4c8f01103b0016b52b5f9bdfdf08839f7c19ae13f903182489ca0b"
MOVIE_BANK_SHA = "1ef76186620996edb9333898ca866d0bc241e68d0be7623b8aefae9c50a5ac88"
MOVIE_TRAIN_SHA = "260c2d1c66733acf552ca964a880eec236309f0dfcbda5b0dbdd86b663f884f4"


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    partial = path.with_suffix(".partial.json")
    partial.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n")
    partial.replace(path)


def committed(path, revision="HEAD"):
    """Protect the prospective gate/lock: the working bytes must be committed."""
    name = str(path.resolve().relative_to(ROOT))
    content = subprocess.check_output(
        ["git", "-C", str(ROOT), "show", f"{revision}:{name}"]
    )
    if content != path.read_bytes():
        raise ValueError(f"{name} differs from its committed record at {revision}")
    return digest(path)


def stage_one_gate():
    # The research decision is recorded once, with the evidence reviewed, after
    # completing the preceding audit. No run command can manufacture a pass.
    committed(GATE)
    info = read_json(GATE)
    if info.get("movie_density_proceed") is not True or not info.get("rationale"):
        raise ValueError(
            "The committed stage-one scientific decision does not open this branch"
        )
    if not info.get("evidence_sha256"):
        raise ValueError("The stage-one decision must identify its committed evidence")
    for name, value in info["evidence_sha256"].items():
        if committed(ROOT / name) != value:
            raise ValueError(f"Stage-one evidence changed: {name}")
    return info


def read_training():
    train = sparse.load_npz(MOVIE_DATA / "train.npz").tocsr()
    bank_path = MOVIE_DATA / "empirical.npz"
    old = read_json(MOVIE_OUT / "frozen.json")
    assert MOVIE_TRAIN_SHA == digest_matrix(train) == old["train_sha256"]
    assert digest(bank_path) == MOVIE_BANK_SHA == old["bank_sha256"]
    bank = sparse.load_npz(bank_path).tocsr()
    warm = train.getnnz(axis=0) > 0
    assert train.has_canonical_format and bank.has_canonical_format
    assert np.all(train.data == 1) and np.all(bank.data != 0)
    assert bank.shape == (len(warm), len(warm)) and int(warm.sum()) == 4208
    assert not np.any(bank.diagonal())
    assert not np.any(bank.getnnz(axis=0)[~warm]) and not np.any(
        bank.getnnz(axis=1)[~warm]
    )
    assert np.count_nonzero(bank.data > 0) == 898432
    assert np.count_nonzero(bank.data < 0) == 3144885
    return train, bank


def value_hash(matrix):
    # digest_matrix covers shape and canonical row/column indices, but not weights.
    assert matrix.has_canonical_format
    h = sha256(digest_matrix(matrix).encode())
    h.update(np.asarray(matrix.data, dtype="<f4").tobytes())
    return h.hexdigest()


def budgets(warm_items, levels=LEVELS):
    den = warm_items * (warm_items - 1)
    counts = {}
    for name, q in levels.items():
        value = q * den
        counts[name] = (2 * value.numerator + value.denominator) // (
            2 * value.denominator
        )
        if not 0 < counts[name] <= den:
            raise ValueError(
                f"Invalid negative budget for {name}: {counts[name]} of {den}"
            )
    return counts


def threshold(magnitudes, requested):
    if requested <= 0 or requested > len(magnitudes):
        raise ValueError(
            f"Requested {requested} strict negatives; only {len(magnitudes)} available"
        )
    return float(np.partition(magnitudes, len(magnitudes) - requested)[-requested])


def density_record(mags, cutoff, requested, pair_count):
    kept = mags >= cutoff
    count = int(np.count_nonzero(kept))
    boundary = int(np.count_nonzero(mags == cutoff))
    assert count >= requested and count - boundary < requested
    return {
        "warm_ordered_pairs": pair_count,
        "requested_negative": requested,
        "retained_negative": count,
        "negative_density": count / pair_count,
        "threshold": cutoff,
        "boundary_ties": boundary,
        "negative_mass": float(np.sum(mags, where=kept, dtype=np.float64)),
    }


def empirical_levels(bank, warm_items, levels=LEVELS):
    """The archived top-|B| bank contains every negative needed by these budgets."""
    assert (
        bank.has_canonical_format
        and np.all(bank.data != 0)
        and not np.any(bank.diagonal())
    )
    mags = -bank.data[bank.data < 0]
    stored_high = mags.astype(np.float64)
    high_l1 = float(stored_high.sum())
    high_l2_squared = float(stored_high @ stored_high)
    positive = int(np.count_nonzero(bank.data > 0))
    pair_count = warm_items * (warm_items - 1)
    for name, count in budgets(warm_items, levels).items():
        cut = threshold(mags, count)
        info = density_record(mags, cut, count, pair_count)
        selected = bank.copy()
        selected.data[(selected.data < 0) & (selected.data > -cut)] = 0
        selected.eliminate_zeros()
        assert selected.nnz == positive + info["retained_negative"]
        kept = stored_high[mags >= cut]
        l2_squared = float(kept @ kept)
        yield (
            name,
            selected,
            {
                **info,
                "archived_high_negative_l1": high_l1,
                "fraction_of_archived_high_negative_l1": info["negative_mass"]
                / high_l1,
                "retained_negative_l2_squared": l2_squared,
                "archived_high_negative_l2_squared": high_l2_squared,
                "fraction_of_archived_high_negative_l2_squared": l2_squared
                / high_l2_squared,
                "positive": positive,
                "combined_support": selected.nnz,
                "combined_density": selected.nnz / pair_count,
            },
        )


def degree_tables(blocks, codes, levels=LEVELS):
    """Prune individual directed negative coefficients first; average cells second.

    A block row is a target and its column is a history source.  The returned
    table has the opposite orientation: T[source degree, target degree].
    """
    codes = np.asarray(codes, dtype=np.int32)
    n = len(codes)
    sizes = np.bincount(codes)
    width = len(sizes)
    pairs = sizes[:, None] * sizes[None, :] - np.diag(sizes)
    counts = budgets(n, levels)
    high = max(counts.values())
    mags, cells, saved, bound = [], [], 0, 0.0
    raw_count, raw_mass, next_start = 0, 0.0, 0
    for start, raw in blocks:
        assert start == next_start and raw.ndim == 2 and raw.shape[1] == n
        next_start += raw.shape[0]
        assert not np.any(raw[np.arange(raw.shape[0]), np.arange(start, next_start)])
        assert np.isfinite(raw).all()
        flat = raw.ravel()
        neg = np.flatnonzero(flat < 0)
        value = -flat[neg]
        raw_count += len(neg)
        raw_mass += float(value.sum(dtype=np.float64))
        if bound > 0:
            keep = value >= bound
            neg, value = neg[keep], value[keep]
        mags.append(value)
        cells.append(
            (codes[neg % n] * width + codes[start + neg // n]).astype(np.int32)
        )
        saved += len(value)
        if saved > 2 * high:
            all_mags, all_cells = np.concatenate(mags), np.concatenate(cells)
            bound = threshold(all_mags, high)
            keep = all_mags >= bound
            mags, cells = [all_mags[keep]], [all_cells[keep]]
            saved = len(mags[0])
    assert next_start == n and pairs.sum() == n * (n - 1)
    values, cell = np.concatenate(mags), np.concatenate(cells)
    records, tables = {}, {}
    for name, count in counts.items():
        cut = threshold(values, count)
        rec = density_record(values, cut, count, int(pairs.sum()))
        keep = values >= cut
        mass = np.bincount(
            cell[keep], weights=values[keep], minlength=width**2
        ).reshape(width, width)
        tables[name] = np.divide(mass, pairs, out=np.zeros_like(mass), where=pairs > 0)
        np.testing.assert_allclose(
            (tables[name] * pairs).sum(), rec["negative_mass"], rtol=1e-11
        )
        records[name] = {
            **rec,
            "raw_strict_negatives": raw_count,
            "raw_negative_mass": raw_mass,
            "fraction_of_unpruned_reference_negative_l1": rec["negative_mass"]
            / raw_mass,
        }
    return tables, records
