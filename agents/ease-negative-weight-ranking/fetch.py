"""Restore the public, hash-pinned study inputs without installing historical model code."""

import subprocess
from hashlib import file_digest
from pathlib import Path
from tempfile import TemporaryDirectory

from author_data import ARCHIVES
from city import HASH
from data import ART, DIGESTS, graph_source_file
from external_study import GOWALLA_HASHES


def verify(path, expected):
    with path.open("rb") as f:
        digest = file_digest(f, "sha256").hexdigest()
    if digest != expected:
        raise ValueError(f"SHA-256 mismatch for {path.name}: {digest}")


def obtain(path, url, digest, group_lens=False):
    if path.is_file():
        verify(path, digest)
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=path.parent) as tmp:
        download = Path(tmp) / path.name
        cmd = [
            "curl",
            "--disable",
            "--proto",
            "=https",
            "--proto-redir",
            "=https",
            "--fail",
            "--silent",
            "--show-error",
            "--retry",
            "2",
            "--location",
            "--output",
            str(download),
            url,
        ]
        result = subprocess.run(cmd, check=False)
        if group_lens and result.returncode == 60:
            # The GroupLens TLS chain did not validate locally in the recorded run.
            # The independently pinned TFDS SHA-256 authenticates these public ZIPs.
            subprocess.run([*cmd[:2], "--insecure", *cmd[2:]], check=True)
        else:
            result.check_returncode()
        verify(download, digest)
        download.replace(path)


def main():
    for name in ("ml-1m.zip", "ml-20m.zip"):
        obtain(
            ART / name, f"https://files.grouplens.org/datasets/movielens/{name}", DIGESTS[name], True
        )
    for name, handle in [("beer", "93r2q"), ("yelp", "jg4s6")]:
        obtain(ART / f"{name}-author.csv", f"https://osf.io/download/{handle}/", ARCHIVES[name])
    kg = "https://raw.githubusercontent.com/xiangwang1223/knowledge_graph_attention_network/c03737be46ac26a0b5431efe149828e982ffbbfb/Data/yelp2018"
    for name, digest in HASH.items():
        obtain(ART / "kgat-yelp" / name, f"{kg}/{name}", digest)
    graph = "https://raw.githubusercontent.com/gusye1234/LightGCN-PyTorch/947ca2b3b1d2d3545b114145710cb06c4e57b3d2/data"
    yelp = {name: DIGESTS[name] for name in ("train.txt", "test.txt")}
    yelp["item_list.txt"] = "1091bc824b60561906df552f2f7cb3ec61767b1e46fd4386b44400ae49712007"
    for dataset, hashes in [("yelp2018", yelp), ("gowalla", GOWALLA_HASHES)]:
        for name, digest in hashes.items():
            obtain(graph_source_file(dataset, name), f"{graph}/{dataset}/{name}", digest)
    print(
        "Verified four ratings/interaction releases, three KGAT files and five LightGCN source files."
    )


if __name__ == "__main__":
    main()
