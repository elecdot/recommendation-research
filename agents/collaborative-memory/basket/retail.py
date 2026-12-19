"""Read UCI Online Retail II locally. Do not emit any reserved customer's data."""

import collections
import datetime as dt
import hashlib
import io
import json
import re
import xml.etree.ElementTree as etree
import zipfile
from pathlib import Path


BASE = Path(__file__).resolve().parent
WORK = BASE.parents[2] / "artifacts/collaborative-memory/basket"
RAW = WORK / "retail2.zip"
SHA = "572e36277c2390fbfde10664750731e0a86f55e33470d91919085f0408e67bfb"
LOCAL = WORK / "orders.json"
COLUMNS = re.compile(rb'<c r="([A-H])[0-9]+"([^>]*)><v>([^<]+)</v></c>')
EPOCH = dt.date(1899, 12, 30)


def bucket(customer):
    digest = hashlib.sha256(b"basket-20261219/" + customer).digest()
    return int.from_bytes(digest[:8], "big") % 20


def xml_rows(file):
    carry = b""
    while chunk := file.read(1 << 20):
        *rows, carry = (carry + chunk).split(b"</row>")
        yield from rows
    assert b"<row " not in carry


def extract():
    assert hashlib.sha256(RAW.read_bytes()).hexdigest() == SHA
    with zipfile.ZipFile(RAW) as source:
        workbook = zipfile.ZipFile(io.BytesIO(source.read("online_retail_II.xlsx")))
    strings = [b"".join(t.encode() for t in row.itertext())
               for row in etree.fromstring(workbook.read("xl/sharedStrings.xml"))]
    orders = collections.defaultdict(set)
    audit = collections.Counter()
    for page in (1, 2):
        rows = xml_rows(workbook.open(f"xl/worksheets/sheet{page}.xml"))
        next(rows)
        for xml in rows:
            cells = dict((name, strings[int(v)] if b't="s"' in attrs else v)
                         for name, attrs, v in COLUMNS.findall(xml))
            customer = cells.get(b"G", b"")
            if not customer.isdigit() or bucket(customer) >= 16:
                continue
            audit["development_lines"] += 1
            invoice = cells[b"A"]
            sku = cells[b"B"].strip()
            if not (invoice.isdigit() and float(cells[b"D"]) > 0 and float(cells[b"F"]) > 0
                    and re.fullmatch(rb"\d{5}[a-zA-Z]*", sku)):
                continue
            date = EPOCH + dt.timedelta(days=int(float(cells[b"E"])))
            key = (date.isoformat(), bucket(customer), int(customer), int(invoice))
            orders[key].add(sku.decode())
            audit["purchase_lines"] += 1
    records = [(*key, sorted(items)) for key, items in sorted(orders.items())]
    by_invoice = collections.Counter(r[3] for r in records)
    audit["invoices_with_multiple_keys"] = sum(n > 1 for n in by_invoice.values())
    audit["orders"] = len(records)
    audit["order_skus"] = sum(len(r[-1]) for r in records)
    LOCAL.write_text(json.dumps(records))
    print(audit)


def load():
    records = json.loads(LOCAL.read_text())
    assert all(group == bucket(str(uid).encode()) and group < 16
               for d, group, uid, invoice, items in records)
    return records


if __name__ == "__main__":
    extract()
