"""Read the ten gauge ratings only. Run from the root as in the handoff."""

import argparse
import hashlib
import io
import zipfile
from pathlib import Path

import numpy as np
import xlrd


USUAL = [5, 7, 8, 13, 15, 16, 17, 18, 19, 20]
SHA256 = {
    1: "cb7841756ded125b15f3d95c9f8241224065e96354c132a46ae4214deeab7615",
    2: "4d312fd824d8c8cb2c9c952a7b1fb7c00d1f5fd3ece370f7285aa701d371748b",
    3: "7f548d3762d3506cf7cd37d8cb9e3adb67984a7da7aa2d2096d5e0b1b884758d",
}
ROOT = Path(__file__).resolve().parents[3] / "artifacts/collaborative-memory/aggregation"


def read(part):
    path = ROOT / f"jester-data-{part}.zip"
    raw = path.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == SHA256[part]
    with zipfile.ZipFile(io.BytesIO(raw)) as src:
        data = src.read(path.stem + ".xls")
    sheet = xlrd.open_workbook(file_contents=data).sheet_by_index(0)
    assert sheet.ncols == 101
    panel = np.asarray([sheet.col_values(i) for i in USUAL], dtype=np.float64).T
    keep = (panel != 99).all(axis=1)
    valid = np.ascontiguousarray(panel[keep], dtype="<f8")
    assert np.isfinite(valid).all() and (np.abs(valid) <= 10).all()
    output = ROOT / f"jester-{part}.npy"
    np.save(output, valid)
    print(part, sheet.nrows, len(valid), hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("volumes", nargs="+", type=int, choices=[1, 2, 3])
    for part in p.parse_args().volumes:
        read(part)
