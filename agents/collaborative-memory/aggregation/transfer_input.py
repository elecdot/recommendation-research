"""Version-pinned Jester later releases. Ignore headers and require numeric gauge answers."""

import argparse
import hashlib
import io
import re
import xml.etree.ElementTree as ET
import zipfile

import numpy as np
import xlrd

from panel import ROOT

SHA = {
    3: "0987d0d892f833ce9f889addb18c1960cb086658362a77a27216327ffb91614f",
    4: "98382f7f652daf67d7c6963afd7e007cea180b20af290c115fcb587387ea831b",
}
ITEMS = [7, 8, 13, 15, 16, 17, 18, 19]


def xlsx(data):
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        for name in sorted(z.namelist()):
            if not re.fullmatch(r"xl/worksheets/sheet\d+\.xml", name):
                continue
            with z.open(name) as f:
                for _, row in ET.iterparse(f):
                    if not row.tag.endswith("}row"):
                        continue
                    cells = {}
                    for cell in row:
                        coord = re.match(r"([A-Z]+)", cell.get("r", ""))
                        if coord is None or cell.get("t", "n") != "n":
                            continue
                        text = cell.findtext("{*}v")
                        if not text:
                            continue
                        v = 0
                        for s in coord.group(1):
                            v = v*26 + ord(s) - 64
                        cells[v-1] = float(text)
                    if max(cells, default=-1) >= 150:
                        yield [cells.get(j, 99.) for j in range(159)]
                    row.clear()


def read(part):
    data = (ROOT / f"JesterDataset{part}.zip").read_bytes()
    assert hashlib.sha256(data).hexdigest() == SHA[part]
    with zipfile.ZipFile(io.BytesIO(data)) as z:
        name, = [x for x in z.namelist() if not x.startswith("__") and x.endswith(("xls", "xlsx"))]
        book = z.read(name)
    if part == 3:
        sheets = xlrd.open_workbook(file_contents=book).sheets()
        print("worksheets", [(s.nrows, s.ncols) for s in sheets])
        rows = (sheet.row_values(j) for sheet in sheets if sheet.ncols == 151
                for j in range(sheet.nrows))
    else:
        rows = xlsx(book)
    valid, complete = [], []
    total = unmatched = 0
    for row in rows:
        if not isinstance(row[0], (int, float)):
            continue
        r = np.array([v if isinstance(v, (int, float)) else 99. for v in row])
        assert row[0] == int(row[0]) and 0 <= row[0] <= len(row)-1
        unmatched += int(row[0] != np.sum(r[1:] != 99))
        total += 1
        answers = r[ITEMS]
        if (answers == 99).any():
            continue
        complete.append(answers)
        if (np.abs(answers) <= 10).all():
            valid.append(answers)
    panel = np.asarray(valid, dtype="<f8")
    print(part, "rows", total, "count discrepancies", unmatched, "valid", len(panel))
    expected = {3: (54905, 1, 54905, 54905), 4: (7699, 0, 80, 78)}
    assert (total, unmatched, len(complete), len(panel)) == expected[part]
    if len(complete) > len(panel):
        np.save(ROOT / f"later-{part}-signs.npy", np.asarray(complete, dtype="<f8"))
    path = ROOT / f"later-{part}.npy"
    np.save(path, panel)
    print("array sha256", hashlib.sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("versions", nargs="+", type=int, choices=[3,4])
    for v in p.parse_args().versions:
        read(v)
