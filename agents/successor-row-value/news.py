"""Second external replication on the NTNU/Adresseavisen article-view archive."""

import argparse
from array import array
import hashlib
import json
import tarfile
import numpy as np
from data import ART, GAP, HERE, digest

DEVELOP = ["2017-01-04T00", "2017-01-04T12", "2017-01-05T00", "2017-01-05T12"]
TEST = [f"2017-01-{day:02}T{hour:02}" for day in (6, 7) for hour in (0, 6, 12, 18)]


def prepare_news(part):
    archive = ART / "raw/adressa.tar.gz"
    if (
        digest(archive)
        != "a68a1af8322e7fabada7a8b8a118ba0564beab7eb0433e80b3dec13cf5158e03"
    ):
        raise ValueError("unexpected Adressa release")
    users = array("q")
    times = array("q")
    items = array("I")
    seen = {}
    user_codes = {}
    with tarfile.open(archive, "r|gz") as tar:
        for member in tar:
            if not member.isfile():
                continue
            date = member.name.rsplit("/", 1)[-1]
            if part == "train" and date > "20170105":
                continue
            stream = tar.extractfile(member)
            for line in stream:
                x = json.loads(line)
                doc = x.get("id")
                uid = x.get("userId")
                if not doc or not uid:
                    continue
                item = int.from_bytes(
                    hashlib.blake2s(doc.encode(), digest_size=4).digest(), "little"
                )
                if seen.setdefault(item, doc) != doc:
                    raise ValueError("article key collision")
                if uid not in user_codes:
                    user_codes[uid] = int.from_bytes(
                        hashlib.blake2b(uid.encode(), digest_size=8).digest(), "little"
                    ) & ((1 << 63) - 1)
                users.append(user_codes[uid])
                times.append(int(x["time"]) * 1000)
                items.append(item)
    if len(set(user_codes.values())) != len(user_codes):
        raise ValueError("user key collision")
    u, t, i = map(np.asarray, (users, times, items))
    order = np.lexsort((i, t, u))
    u, t, i = u[order], t[order], i[order]
    change = (u[1:] != u[:-1]) | (np.diff(t) > GAP)
    start = np.r_[0, 1 + np.flatnonzero(change)]
    lengths = np.diff(np.r_[start, len(i)])
    same = np.r_[False, (np.diff(t) == 0) & ~change]
    conflict = same & (i != np.roll(i, 1))
    cut = np.minimum.reduceat(np.where(conflict, t, np.iinfo(np.int64).max), start)
    keep = (t < np.repeat(cut, lengths)) & ~same
    lens = np.add.reduceat(keep.astype(np.int32), start)
    valid = lens > 0
    out = ART / f"adressa-{part}"
    out.mkdir(exist_ok=True, parents=True)
    for name, v in {
        "item": i[keep],
        "time": t[keep],
        "user": u[start[valid]],
        "offsets": np.r_[0, np.cumsum(lens[valid])],
    }.items():
        np.save(out / (name + ".npy"), v)
    info = dict(
        archive_sha256=digest(archive),
        part=part,
        raw_article_views=len(i),
        events=int(keep.sum()),
        episodes=int(valid.sum()),
        singletons=int((lens == 1).sum()),
        users=len(user_codes),
        articles=len(seen),
    )
    (out / "data.json").write_text(json.dumps(info, indent=2) + "\n")
    print(info, flush=True)


def run(stage):
    from external import choose_reference
    from models import build, queries
    from study import prepare_bank

    if stage == "reference":
        date = "2017-01-04T00"
        build("adressa", date)
        choose_reference("adressa", date)
        return
    test = stage == "confirm"
    if test and not (HERE / "frozen-adressa.json").is_file():
        raise ValueError("freeze news policies before confirmation")
    part = "all" if test else "train"
    if not (ART / f"adressa-{part}/data.json").exists():
        prepare_news(part)
    dates = (
        TEST
        if test
        else ["2017-01-04T12", "2017-01-04T18", "2017-01-05T00", "2017-01-05T12"]
    )
    for date in dates:
        build("adressa", date, part=part)
        queries("adressa", date, part, 6, 16000 if test else 10000, date)
        prepare_bank("adressa", date)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "part", choices=["train", "all", "reference", "development", "confirm"]
    )
    action = parser.parse_args().part
    if action in ["train", "all"]:
        prepare_news(action)
    else:
        run(action)
