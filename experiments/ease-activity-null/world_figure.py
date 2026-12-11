"""Plot one point per independent null world and paired intervals for the real replays."""

import math
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
from analyze_null import read_csv
from nulls import OUT


def main():
    rows = read_csv(OUT / "pure-null/effects.csv")
    worlds = [
        r
        for r in rows
        if r["contrast"] == "native_selected"
        and r["k"] == "100"
        and 1 <= int(r["world"]) <= 24
    ]
    assert len(worlds) == 24 and {int(r["world"]) for r in worlds} == set(range(1, 25))
    values = [1000 * float(r["diff"]) for r in worlds]
    real = [
        next(
            r
            for r in read_csv(OUT / "degree-centered-fixed.csv")
            if (r["reference"], r["background_anchor"], r["k"])
            == ("native_magnitude", "degree_null", "100")
        )
    ]
    for name in ("matched-yelp", "matched-yelp-second"):
        real.append(
            next(
                r
                for r in read_csv(OUT / name / "effects.csv")
                if r["contrast"] == "native_selected" and r["k"] == "100"
            )
        )
    lower = math.floor(min(*values, *(1000 * float(r["lo"]) for r in real)) - 0.2)
    upper = math.ceil(max(*values, *(1000 * float(r["hi"]) for r in real)) + 0.2)
    body = r"""\documentclass[border=6pt]{standalone}
\usepackage{fontspec,xeCJK,pgfplots}
\setmainfont{TeX Gyre Heros}\setCJKmainfont{Noto Sans CJK SC}\pgfplotsset{compat=1.18}
\definecolor{nullcolor}{HTML}{006C73}\definecolor{realcolor}{HTML}{714462}
\begin{document}\begin{tikzpicture}\begin{axis}[
width=11cm,height=4.6cm,scale only axis,axis x line*=bottom,axis y line*=left,
ytick={0,1,2,3},yticklabels={固定边际模拟,Yelp 长链 B,Yelp 长链 A,Yelp 先导},
ymin=-.55,ymax=3.45,ytick style={draw=none},axis line style={gray!55},
xmajorgrids,grid style={gray!20},scaled x ticks=false, tick label style={font=\small},
xlabel={固定度数背景的 $\Delta$NDCG@100（$\times 10^{-3}$）},
"""
    body += f"xmin={lower},xmax={upper}]\n"
    body += r"\draw[gray!70] (axis cs:0,-.48) -- (axis cs:0,3.32);" + "\n"
    # Vertical staggering makes close values visible; it has no statistical meaning.
    for value, y in zip(values, np.linspace(-0.27, 0.27, len(values))):
        body += (
            rf"\fill[nullcolor] (axis cs:{value:.6f},{y:.4f}) circle[radius=1.9pt];"
            + "\n"
        )
    for y, r in zip((3, 2, 1), real):
        v, lo, hi = [1000 * float(r[k]) for k in ("diff", "lo", "hi")]
        body += (
            rf"\draw[realcolor,line width=1.15pt] (axis cs:{lo:.6f},{y}) -- (axis cs:{hi:.6f},{y});"
            + "\n"
        )
        body += rf"\fill[realcolor] (axis cs:{v:.6f},{y}) circle[radius=2.2pt];" + "\n"
    body += r"\end{axis}\end{tikzpicture}\end{document}"
    with TemporaryDirectory(prefix="ease-null-figure-") as temp:
        root = Path(temp)
        (root / "effect.tex").write_text(body)
        subprocess.run(
            ["xelatex", "-halt-on-error", "-interaction=batchmode", "effect.tex"],
            cwd=root,
            check=True,
        )
        out = OUT / "pure-null"
        shutil.copyfile(root / "effect.pdf", out / "world-gains.pdf")
        subprocess.run(
            [
                "pdftocairo",
                "-png",
                "-singlefile",
                "-r",
                "160",
                str(root / "effect.pdf"),
                str(out / "world-gains"),
            ],
            check=True,
        )


if __name__ == "__main__":
    main()
