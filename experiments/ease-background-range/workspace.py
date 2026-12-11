"""Shared paths and serialization; this module never reads assessment outcomes."""
import csv
import json
import sys
from hashlib import sha256
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OLD = HERE.parent / "ease-activity-null"
sys.path.insert(0, str(OLD))
from nulls import CACHE as OLD_CACHE, DATA
from study import write_rows

CACHE = ROOT / "artifacts/ease-background-range"
OUT = HERE / "results"
REAL = ("yelp-pilot", "yelp-A", "yelp-B")
SETTINGS = (*REAL, *(f"world-{i:03d}" for i in range(1, 25)))
CUTS = (20, 100, 500)


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def read_json(path):
    return json.loads(path.read_text())


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix(".partial.json")
    temp.write_text(json.dumps(value, indent=1, allow_nan=False) + "\n")
    temp.replace(path)


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def rules(name):
    return [tuple(float(r[x]) for x in ("a", "c", "b")) for r in read(HERE/f"{name}.csv")]
