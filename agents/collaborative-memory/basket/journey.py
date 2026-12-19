"""Load the pinned Complete Journey release without installing an R runtime."""
import datetime as dt
import gzip
import hashlib
import json
import struct
from collections import defaultdict
from functools import cache
from zoneinfo import ZoneInfo

import numpy as np

from retail import WORK, bucket

RAW = WORK / "transactions.rds"
LOCAL = WORK / "groceries.json"
SHA = "1fa0700033f1e5d9bb6b09e2be063d8d68474d346e95c50f2833e09d083e0007"
N = 1469307
TZ = ZoneInfo("America/New_York")


def parse():
    """Parse only this gzipped XDR file. Four strings and seven numeric vectors."""
    assert hashlib.sha256(RAW.read_bytes()).hexdigest() == SHA
    data = gzip.decompress(RAW.read_bytes())
    assert data[:6] == b"X\n\0\0\0\3" and struct.unpack_from(">II", data, 23) == (0x313, 11)
    pos = 31
    columns = []
    keep = np.ones(N, dtype=bool)
    for k in range(11):
        kind, size = struct.unpack_from(">II", data, pos)
        pos += 8
        assert size == N
        if k < 4:
            assert kind == 16
            column = np.zeros(N, dtype=np.int64)
            for i in range(N):
                flag, length = struct.unpack_from(">II", data, pos)
                assert flag & 255 == 9 and 1 <= length <= 15
                pos += 8
                if k != 1 and keep[i]:
                    # The R character columns include exact scientific
                    # notation for some integer codes. All fit in 53 bits.
                    value = float(data[pos:pos+length])
                    assert value.is_integer() and 0 < value < (1 << 53)
                    column[i] = int(value)
                pos += length
            if k == 0:
                split = cache(lambda x: bucket(str(x).encode()))
                keep = np.fromiter((split(n) < 16 for n in column), bool)
        else:
            assert kind == (13 if k == 9 else 0x30e if k == 10 else 14)
            column = np.frombuffer(data, dtype=">i4" if k == 9 else ">f8", count=N, offset=pos)
            pos += column.nbytes
        if k in (0, 2, 3, 4, 5, 10):
            columns.append(column[keep])
    assert b"America/New_York" in data[pos:] and b"transaction_timestamp" in data[pos:]
    return columns


def extract():
    households, baskets, products, quantity, price, timestamp = parse()
    eligible = (quantity>0) & (price>0)
    records = defaultdict(set)
    ids = {}
    for uid, basket, sku, ts in zip(*(a[eligible] for a in (households,baskets,products,timestamp))):
        user, invoice = int(uid), int(basket)
        month = dt.datetime.fromtimestamp(ts, TZ).date().isoformat()
        assert ids.setdefault(invoice, (user, month)) == (user, month)
        records[(month, user, invoice)].add(str(sku))
    data = [(day, bucket(str(uid).encode()), uid, bill, sorted(products))
            for (day,uid,bill),products in sorted(records.items())]
    print(len(quantity), int(eligible.sum()), len(records), sum(len(r[-1]) for r in data))
    LOCAL.write_text(json.dumps(data))


def load():
    data = json.loads(LOCAL.read_text())
    assert all(g == bucket(str(u).encode()) and g<16 for d,g,u,i,p in data)
    return data


if __name__ == "__main__":
    extract()
