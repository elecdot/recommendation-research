"""Read only the five reviewed Jester archives, independently of xlrd.

This parser expects the pinned Excel files below. It is not a general spreadsheet reader.
It returns anonymous rows in memory. The optional text check only compares normalized question texts.
"""

import hashlib
import io
import re
import struct
from html import unescape
from pathlib import Path
from xml.etree import ElementTree
from zipfile import ZipFile

import numpy as np

ROOT = Path("artifacts/collaborative-memory/aggregation")
ITEMS = [5, 7, 8, 13, 15, 16, 17, 18, 19, 20]
OLD = [
    "cb7841756ded125b15f3d95c9f8241224065e96354c132a46ae4214deeab7615",
    "4d312fd824d8c8cb2c9c952a7b1fb7c00d1f5fd3ece370f7285aa701d371748b",
    "7f548d3762d3506cf7cd37d8cb9e3adb67984a7da7aa2d2096d5e0b1b884758d",
]
LATER = [
    "0987d0d892f833ce9f889addb18c1960cb086658362a77a27216327ffb91614f",
    "98382f7f652daf67d7c6963afd7e007cea180b20af290c115fcb587387ea831b",
]


def archive(path, digest):
    data = path.read_bytes()
    assert hashlib.sha256(data).hexdigest() == digest
    return ZipFile(io.BytesIO(data))


def workbook(raw):
    # Excel 97-2003 files use 512-byte compound document sectors.
    assert raw[:8].hex() == "d0cf11e0a1b11ae1" and raw[30:32] == b"\x09\x00"

    def u32(data, offset):
        return struct.unpack_from("<I", data, offset)[0]

    def sector(index):
        return raw[512*(index+1):512*(index+2)]

    ids = list(struct.unpack_from("<109I", raw, 76))
    extra = u32(raw, 68)
    for _ in range(u32(raw, 72)):
        ids.extend(struct.unpack_from("<127I", sector(extra)))
        extra = u32(sector(extra), 508)
    table = b"".join(sector(i) for i in ids[:u32(raw, 44)])
    fat = np.frombuffer(table, "<u4")

    def chain(index):
        blocks, visited = [], set()
        while index != 0xfffffffe:
            assert index not in visited
            visited.add(index)
            blocks.append(sector(index))
            index = int(fat[index])
        return b"".join(blocks)

    directory = chain(u32(raw, 48))
    for i in range(0, len(directory), 128):
        if directory[i:i+16].decode("utf-16-le") == "Workbook":
            return chain(u32(directory, i+116))[:u32(directory, i+120)]
    raise ValueError("Workbook stream missing")


def xls(raw, nitems):
    stream = workbook(raw)
    rows = []
    truncated = offset = 0
    while offset+4 <= len(stream):
        kind, size = struct.unpack_from("<HH", stream, offset)
        offset += 4
        if kind == 0xbd:  # All numeric rows in these four workbooks use MULRK.
            row, first = struct.unpack_from("<HH", stream, offset)
            last, = struct.unpack_from("<H", stream, offset+size-2)
            assert row == len(rows) and first == 0 and size == 6*(last+2)
            if last != nitems:
                assert nitems == 150 and last == 122
                truncated += 1
            missing = struct.pack("<HI", 0, 99*4+2)
            rows.append(stream[offset+4:offset+size-2] + missing*(nitems-last))
        offset += size
    assert truncated == int(nitems == 150)
    rk = np.frombuffer(b"".join(rows), dtype=[("style", "<u2"), ("rk", "<i4")])["rk"]
    floats = ((rk.astype(np.int64) & -4) << 32).view(np.float64)
    values = np.where(rk & 2, rk >> 2, floats) / np.where(rk & 1, 100., 1.)
    return values.reshape(-1, nitems+1)


def xlsx(raw):
    # Read in physical XML order. The published file contains a dense numeric rectangle.
    with ZipFile(io.BytesIO(raw)) as source:
        xml = source.read("xl/worksheets/sheet1.xml")
    rows = []
    for row in xml.split(b"</row>")[:-1]:
        values = re.findall(rb"<v>([^<]+)</v>", row)
        assert len(values) == 159
        rows.append(list(map(float, values)))
    assert len(rows) == 7699
    return np.asarray(rows)


def ratings(part, later=False):
    name = f"JesterDataset{part}" if later else f"jester-data-{part}"
    digest = LATER[part-3] if later else OLD[part-1]
    with archive(ROOT / (name+".zip"), digest) as z:
        member, = [s for s in z.namelist() if not s.startswith("__") and s.endswith(("xls", "xlsx"))]
        raw = z.read(member)
    whole = xlsx(raw) if later and part == 4 else xls(raw, 150 if later else 100)
    counts = (whole[:, 1:] != 99).sum(axis=1)
    differences = whole[:, 0] - counts
    assert sorted(differences[differences != 0]) == ([2] if later and part == 3 else [])
    if not later:
        assert len(whole) == [24983, 23500, 24938][part-1]
        assert (counts.min(), counts.max()) == ((15, 35) if part == 3 else (36, 100))
    subset = whole[:, ITEMS]
    selected = subset[:, 1:-1] if later else subset
    complete = (selected != 99).all(axis=1)
    valid = (np.abs(selected) <= 10).all(axis=1)
    decoded = "later" if later else "jester"
    assert np.array_equal(selected[valid], np.load(ROOT / f"{decoded}-{part}.npy"))
    if later and part == 4:
        assert np.array_equal(selected[complete], np.load(ROOT / "later-4-signs.npy"))
    observed = whole[:, 1:][whole[:, 1:] != 99]
    print(name, "input, complete, in range", len(whole), complete.sum(), valid.sum(),
          "total rated, zero, out of range", len(observed), (observed == 0).sum(),
          (np.abs(observed) > 10).sum())
    print("coverage", (selected != 99).sum(axis=0), "positive rates",
          (selected[valid] > 0).mean(axis=0).round(5))
    return subset, counts, valid


def check_text(folder):
    def normalize(text):
        return re.sub("[^a-z0-9]", "", re.sub("<[^>]*>", "", unescape(text)).lower())

    with archive(folder / "jester_dataset_1_joke_texts.zip",
                 "874a97180ac49a1d815ab6829fd9411021cdd25a92557dc39af46a26d5d1a9da") as z:
        original = {}
        for i in ITEMS:
            page = z.read(f"jokes/init{i}.html").decode("latin-1")
            original[i] = normalize(page.split("<!--begin of joke -->")[1].split("<!--end of joke -->")[0])
            assert original[i]
    for k, digest in enumerate((
        "e4afaada9bd3b04cd614b383812ec5f911f758198d0f175f8957f2b42f111047",
        "3a7645eaea4ba5185f238fd0ffbb7da6fb79920a7b50cc927a4e811de12cdede",
    ), 3):
        path = folder / f"Dataset{k}JokeSet.zip"
        with archive(path, digest) as z:
            xml = ZipFile(io.BytesIO(z.read(path.stem + ".xlsx")))
        labels = ElementTree.fromstring(xml.read("xl/sharedStrings.xml"))
        sheet = ElementTree.fromstring(xml.read("xl/worksheets/sheet1.xml"))
        texts = {}
        for row in sheet.findall(".//{*}row"):
            i = int(row.get("r"))
            if i in ITEMS:
                key = int(row[0].findtext("{*}v"))
                texts[i] = normalize("".join(labels[key].itertext()))
        assert texts == original
    print("Ten normalized question texts match in all three releases.")


if __name__ == "__main__":
    import sys

    for part in (1, 2, 3):
        ratings(part)
    for part in (3, 4):
        ratings(part, later=True)
    if len(sys.argv) > 1:
        check_text(Path(sys.argv[1]))
