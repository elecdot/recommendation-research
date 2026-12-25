"""Replay synthetic checks and optionally rebuild the manuscripts without reading any survey."""

from __future__ import annotations

import argparse
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
PAPERS = (
    "arity/paper",
    "coloring/paper",
    "intersections/paper",
    "loss/paper",
    "loss/queries",
    "matched/paper",
    "orders/paper",
    "orders/precision",
    "pooled/paper",
    "queries/paper",
    "radius/paper",
    "retention/paper",
    "sampling/paper",
    "surrogates/audit",
    "tags/paper",
    "tags/repeated",
    "brief",
)
CHECKS = [
    ("check_design.py", None),
    ("orders/exhibit.py", "exhibit.json"),
    ("orders/exhibit.py", "cells.tex", "--tex"),
    ("orders/decision.py", "decision.json"),
    ("intersections/verify.py", "verify.json"),
    ("loss/verify.py", "verify.json"),
    ("tags/verify.py", "verify.json"),
    ("queries/verify.py", "verify.json"),
    ("sampling/verify.py", "verify.json"),
    ("arity/verify.py", "verify.json"),
    ("coloring/verify.py", "verify.json"),
    ("retention/verify.py", "verify.json"),
    ("matched/verify.py", "checks.json"),
    ("matched/verify_learning.py", "learning-checks.json"),
    ("matched/verify_spectrum.py", None),
    ("matched/verify_coverage.py", None),
    ("radius/exact_binary.py", "finite.json"),
    ("radius/verify_calibration.py", None),
    ("surrogates/limits.py", "limits.json"),
    ("surrogates/verify.py", None),
    ("surrogates/check_orientation.py", None),
    ("surrogates/two_actions.py", None, "--verify", "weights8.txt"),
    (
        "surrogates/two_actions.py",
        None,
        "--source",
        "18",
        "--target",
        "4",
        "--verify",
        "weights18.txt",
    ),
    ("pooled/exact_search.py", "exact9.json", "--budget", "9"),
    ("pooled/verify_identification.py", None),
    ("pooled/verify_pauli.py", None),
]


def run(*command, directory=ROOT):
    job = subprocess.run(command, cwd=directory, stdout=subprocess.PIPE, check=False)
    if job.returncode:
        print(job.stdout.decode(errors="replace")[-2000:], file=sys.stderr)
        job.check_returncode()
    return job.stdout


def replay():
    for path, result, *args in CHECKS:
        script = HERE / path
        if "--verify" in args:
            args[-1] = str(script.parent / args[-1])
        out = run(sys.executable, "-B", "-W", "error", str(script), *args)
        if result:
            expected = (script.parent / result).read_bytes()
            if result.endswith(".json"):
                json.loads(out)
            if out != expected:
                raise ValueError(f"Output differs for {path} and {result}")
        print("PASS", path, result or "assertions", flush=True)
    print(len(CHECKS), "synthetic commands passed")


def check_figures(document):
    """Read the rendered cell centers of the two synthetic illustrations."""
    import numpy as np
    from orders.decision import pair
    from orders.exhibit import build

    def edges(mask, axis, minimum):
        hits = np.flatnonzero(mask.sum(axis) > minimum)
        pieces = np.split(hits, np.flatnonzero(np.diff(hits) > 1) + 1)
        return np.array([part.mean() for part in pieces])

    for page in (1, 2):
        out = run(
            "pdftoppm",
            "-singlefile",
            "-f",
            str(page),
            "-l",
            str(page),
            "-scale-to",
            "3200",
            str(document),
        )
        prefix, dimensions, maximum, payload = out.split(b"\n", 3)
        if (prefix, maximum) != (b"P6", b"255"):
            raise ValueError("Expected an 8-bit PPM from Poppler")
        width, height = map(int, dimensions.split())
        pixels = np.frombuffer(payload, dtype=np.uint8).reshape(height, width, 3)
        # Locate the orange outlines without depending on page margins.
        orange = np.all((pixels >= [161, 56, 31]) & (pixels <= [187, 82, 57]), axis=2)
        xx, yy = edges(orange, 0, 30), edges(orange, 1, 120)
        if page == 1:
            rectangles = [
                (lo, yy[0], (hi - lo) / 32, 12, 32) for lo, hi in xx.reshape(2, 2)
            ]
        else:
            step = (yy[3] - yy[1]) / 51
            rectangles = [
                (x - 35 * step, yy[3] - 102 * step, step, 102, 102) for x in xx[::4]
            ]
        seen = []
        for x, y, step, r, c in rectangles:
            col = np.rint(x + (np.arange(c) + 0.5) * step).astype(int)
            row = np.rint(y + (np.arange(r) + 0.5) * step).astype(int)
            colors = pixels[row[:, None], col[None, :]]
            dark = np.linalg.norm(colors - [18, 58, 85], axis=2)
            light = np.linalg.norm(colors - [233, 239, 240], axis=2)
            seen.append((dark < light).astype(int))
        if page == 1:
            # One common permutation of users may move both tables.
            actual = sorted(map(tuple, np.c_[seen[0].T, seen[1].T]))
            a, b = pair()
            match = actual == sorted(map(tuple, np.c_[a, b]))
        else:
            match = all(
                np.array_equal(x, y) for (x, _), y in zip(build(), seen, strict=True)
            )
        if not match:
            raise ValueError(f"Illustrated answers differ on page {page}")
        print(
            "PASS brief.pdf page", page, sum(x.size for x in seen), "cells", flush=True
        )


def papers():
    # Use a separate build directory for each source file. In particular
    # arity includes the full sampling paper, which is also rebuilt alone.
    stack = [HERE / f"{stem}.pdf" for stem in PAPERS]
    with tempfile.TemporaryDirectory(prefix="before-papers-") as tmp:
        for target in stack:
            output = Path(tmp) / target.parent.name / target.stem
            output.mkdir(parents=True)
            run(
                "latexmk",
                "-xelatex" if target.name == "brief.pdf" else "-pdf",
                "-jobname=checked",
                "-interaction=nonstopmode",
                "-halt-on-error",
                f"-outdir={output}",
                target.stem + ".tex",
                directory=target.parent,
            )
            log = (output / "checked.log").read_text(errors="replace")
            warnings = re.findall(
                r"^.*(?:Warning|Overfull|Underfull|^!).*$", log, re.MULTILINE
            )
            if warnings:
                raise ValueError(f"{target.name} build warnings {warnings[:10]}")
            new = run("pdftotext", str(output / "checked.pdf"), "-")
            old = run("pdftotext", str(target), "-")
            if new != old or len(new) < 1000:
                raise ValueError(f"Rebuilt PDF text differs in {target}")
            print(
                "PASS",
                target.relative_to(HERE),
                new.count(b"\x0c"),
                "pages",
                flush=True,
            )
            if target.name == "brief.pdf":
                check_figures(output / "checked.pdf")
    print(len(stack), "clean builds with matching extracted text")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "mode", choices=("synthetic", "papers", "all"), nargs="?", default="synthetic"
    )
    args = parser.parse_args()
    for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ[key] = "1"
    os.environ.pop("PYTHONOPTIMIZE", None)
    if args.mode in ("synthetic", "all"):
        replay()
    if args.mode in ("papers", "all"):
        papers()


if __name__ == "__main__":
    main()
