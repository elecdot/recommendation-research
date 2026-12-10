"""Keep the selected model banks and an explicit inventory of reproducible fit caches."""

from hashlib import file_digest

import numpy as np
from data import ART, RESULTS
from fit import weights_path
from scipy import sparse
from scoring import cutoff
from study import read_rows, write_rows


def digest(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def snapshot():
    configs = read_rows(RESULTS / "choices.csv") + read_rows(RESULTS / "gowalla/choices.csv")
    requested = {
        (r["dataset"], float(r["ridge"]), r["density"])
        for r in configs
        if (r["dataset"], r["density"])
        in (("ml-20m", "full"), ("yelp", "p01"), ("beer", "p01"), ("gowalla", "p01"))
        and r["family"] in ("split", "published_signed", "published_absolute")
    }
    records = []
    for dataset, ridge, density in sorted(requested):
        folder = ART / dataset
        path = weights_path(folder, "full", ridge)
        x = sparse.load_npz(folder / "fit-full.npz")
        warm = np.flatnonzero(x.getnnz(axis=0))
        if density == "p01":
            archive = folder / f"selected-ridge-{ridge:g}-p01.npz"
            if path.is_file():
                weights = np.load(path, mmap_mode="r")
                threshold = cutoff(weights, x.shape[1])
                blocks = []
                for start in range(0, len(weights), 256):
                    part = weights[start : start + 256]
                    blocks.append(sparse.csr_matrix(np.where(abs(part) >= threshold, part, 0)))
                compact = sparse.vstack(blocks, format="coo")
                full = sparse.csr_matrix(
                    (compact.data, (warm[compact.col], warm[compact.row])),
                    shape=(x.shape[1], x.shape[1]),
                )
                sparse.save_npz(archive, full)
                saved = sparse.load_npz(archive)
                # Check actual stored coefficients against the unpruned model.
                ids = np.linspace(0, len(warm) - 1, 31).astype(int)
                reference = np.asarray(weights[ids]).copy()
                reference[abs(reference) < threshold] = 0
                np.testing.assert_array_equal(saved[:, warm[ids]][warm].toarray().T, reference)
            orientation = "history_item_by_candidate_CSR"
        else:
            archive = path
            orientation = "candidate_by_warm_history_item_float32"
        records.append(
            {
                "dataset": dataset,
                "ridge": ridge,
                "storage": density,
                "orientation": orientation,
                "path": str(archive.relative_to(ART)),
                "bytes": archive.stat().st_size,
                "sha256": digest(archive),
            }
        )
        print("retained", archive.name, flush=True)
    write_rows(RESULTS / "selected-banks.csv", records)


if __name__ == "__main__":
    snapshot()
