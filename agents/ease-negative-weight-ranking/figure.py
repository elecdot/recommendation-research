"""Draw the paired test differences and fixed-fit sign interventions with PGFPlots."""

import math
import shutil
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory

from data import RESULTS
from study import read_rows


def forest(points, xlabel, filename):
    numeric = [[1000 * float(r[k]) for k in ("diff", "lo", "hi")] for _, _, r in points]
    low = min(0, min(v[1] for v in numeric))
    high = max(0, max(v[2] for v in numeric))
    pad = max(0.5, 0.07 * (high - low))
    ticks = ",".join(str(i) for i in range(len(points)))
    labels = ",".join("{" + text + "}" for text, _, _ in reversed(points))
    content = (
        r"""\documentclass[border=5pt]{standalone}
\usepackage{fontspec,xeCJK,pgfplots}
\setmainfont{TeX Gyre Heros}
\setCJKmainfont{Noto Sans CJK SC}
\pgfplotsset{compat=1.18}
\definecolor{sea}{HTML}{006E77}
\definecolor{plum}{HTML}{85445D}
\begin{document}\begin{tikzpicture}
\begin{axis}[width=10.3cm,height=5cm,scale only axis,axis x line*=bottom,axis y line*=left,
tick label style={font=\small},axis line style={gray!55},ytick style={draw=none},
ymin=-.6,ymax=5.6,xmajorgrids,grid style={gray!18},scaled x ticks=false,
"""
        + f"xmin={math.floor(low - pad)},xmax={math.ceil(high + pad)},ytick={{{ticks}}},yticklabels={{{labels}}},"
        + r"""
xlabel={LABEL},xlabel style={font=\small}]
\draw[gray!75] (axis cs:0,-.5) -- (axis cs:0,5.5);
""".replace("LABEL", xlabel)
    )
    for idx, (_, color, _) in enumerate(points):
        v, lo, hi = numeric[idx]
        y = len(points) - idx - 1
        content += (
            rf"\draw[{color},line width=1.1pt] (axis cs:{lo:.7f},{y}) -- (axis cs:{hi:.7f},{y});" + "\n"
        )
        content += rf"\fill[{color}] (axis cs:{v:.7f},{y}) circle[radius=2pt];" + "\n"
    content += r"\end{axis}\end{tikzpicture}\end{document}"
    with TemporaryDirectory(prefix="ease-ranking-figure-") as tmp:
        root = Path(tmp)
        (root / "plot.tex").write_text(content)
        run = subprocess.run(
            ["xelatex", "-halt-on-error", "-interaction=nonstopmode", "plot.tex"],
            cwd=root,
            capture_output=True,
            text=True,
            check=False,
        )
        if run.returncode:
            raise RuntimeError(run.stdout[-3000:])
        shutil.copyfile(root / "plot.pdf", RESULTS / f"{filename}.pdf")
        subprocess.run(
            [
                "pdftocairo",
                "-png",
                "-singlefile",
                "-r",
                "190",
                str(root / "plot.pdf"),
                str(RESULTS / filename),
            ],
            check=True,
        )


def main():
    primary = read_rows(RESULTS / "primary.csv")
    factorial = read_rows(RESULTS / "factorial.csv")
    names = {"ml-20m": "MovieLens-20M", "yelp": "Yelp", "beer": "BeerAdvocate"}
    points = []
    for r in primary:
        tied = r["comparison"].endswith("_tied")
        base = "同系数" if tied else "只用候选平均值"
        points.append((f"{names[r['dataset']]} · {base}", "sea" if tied else "plum", r))
    forest(points, "双系数规则相对各基线的 NDCG@100 差值（乘以 1000）", "primary-effects")
    points = []
    for dataset, title in names.items():
        for density, desc, color in [("full", "稠密", "sea"), ("p01", r"保留 1\%", "plum")]:
            r = next(
                r
                for r in factorial
                if (r["dataset"], r["density"], r["fit_choice"], r["background"])
                == (dataset, density, "anchor", "-1")
            )
            points.append((f"{title} · {desc}", color, r))
    forest(points, "残差加分相对扣分的 NDCG@100 差值（乘以 1000）", "residual-sign")


if __name__ == "__main__":
    main()
