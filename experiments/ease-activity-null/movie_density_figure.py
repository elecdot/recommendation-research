"""Plot the six registered movie switches and their paired endpoint interaction."""

import argparse
import csv
import math
import shutil
import subprocess
from itertools import pairwise
from pathlib import Path
from tempfile import TemporaryDirectory

LEVELS = ("yelp", "p01", "p02", "p04", "p08", "movie")
RESULTS = Path(__file__).resolve().parent / "results/movie-density"


def read(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def single(rows, **match):
    picked = [r for r in rows if all(r[k] == v for k, v in match.items())]
    if len(picked) != 1:
        raise ValueError(
            f"Expected one registered row for {match}, found {len(picked)}"
        )
    return picked[0]


def interval(row):
    x, lo, hi = (float(row[k]) for k in ("diff", "lo", "hi"))
    if not all(map(math.isfinite, (x, lo, hi))) or not lo <= x <= hi:
        raise ValueError("Missing or invalid paired estimate/interval")
    return (x, lo, hi)


def extract(budgets, choices, gains, endpoints, expected_n):
    curve = []
    for level in LEVELS:
        budget = single(budgets, level=level)
        q = int(budget["retained_negative"]) / int(budget["warm_ordered_pairs"])
        assert math.isclose(q, float(budget["negative_density"]), abs_tol=1e-14)
        choice = single(
            choices, level=level, mode="p1", family="plus_observed_residual"
        )
        beta = float(choice["b"])
        gain = single(gains, level=level, contrast="native_selected", cutoff="100")
        assert int(gain["users"]) == expected_n
        val = interval(gain)
        if beta == 0:
            assert val == (0.0, 0.0, 0.0)
        curve.append((100 * q, beta, *val))
    assert all(0 < a[0] <= b[0] for a, b in pairwise(curve))
    pair = single(
        endpoints, level="endpoints", contrast="low_gain_minus_high_gain", cutoff="100"
    )
    assert int(pair["users"]) == expected_n
    primary = interval(pair)
    # Off/on in the endpoint table are the high- and low-density switches.
    assert math.isclose(float(pair["off"]), curve[-1][2], abs_tol=1e-12)
    assert math.isclose(float(pair["on"]), curve[0][2], abs_tol=1e-12)
    assert math.isclose(primary[0], curve[0][2] - curve[-1][2], abs_tol=1e-12)
    return curve, primary


def bounds(values):
    lo, hi = min(values), max(values)
    pad = max(0.35, (hi - lo) * 0.1)
    return (lo - pad, hi + pad)


def latex(curve, primary, n, fixture):
    qs = [r[0] for r in curve]
    ticks = list(dict.fromkeys(qs))  # a boundary tie can make adjacent budgets coincide
    marks = ",".join(f"{q:.10f}" for q in ticks)
    labels = ",".join(f"{q:.3f}".rstrip("0").rstrip(".") for q in ticks)
    ylo, yhi = bounds([0.0] + [1000 * s for r in curve for s in r[3:5]])
    xlo, xhi = bounds([0.0, 2.0, 1000 * primary[1], 1000 * primary[2]])
    origin = "合成示例（仅验证排版）" if fixture else "MovieLens 32M 保留用户"
    body = [
        r"\documentclass[border=8pt]{standalone}",
        r"\usepackage{fontspec,xeCJK,pgfplots}\usetikzlibrary{calc}",
        r"\setmainfont{TeX Gyre Heros}\setCJKmainfont{Noto Sans CJK SC}",
        r"\pgfplotsset{compat=1.18,every axis/.append style={scale only axis,axis line style={gray!55},tick label style={font=\small},title style={font=\bfseries},scaled ticks=false}}",
        r"\definecolor{curveink}{HTML}{006C73}\definecolor{testink}{HTML}{714462}\definecolor{refink}{HTML}{A15C18}",
        r"\begin{document}\begin{tikzpicture}",
        r"\begin{axis}[name=curve,width=11.6cm,height=4.05cm,axis x line*=bottom,axis y line*=left,"
        r"ymajorgrids,grid style={gray!17},xmode=log,log basis x=2,"
        r"title={A\quad 六档负权重支持率与残差增量},xlabel={实际负支持率（\%，对数刻度）},"
        r"ylabel={$\Delta$NDCG@100（$\times10^{-3}$）},"
        + f"xmin={qs[0] * 0.86:.10f},xmax={qs[-1] * 1.15:.10f},ymin={ylo:.8f},ymax={yhi:.8f},"
        + f"xtick={{{marks}}},xticklabels={{{labels}}}]",
        rf"\draw[gray!70] (axis cs:{qs[0] * 0.86:.10f},0)--(axis cs:{qs[-1] * 1.15:.10f},0);",
        r"\addplot+[no marks,color=curveink!58,line width=0.75pt] coordinates {"
        + " ".join(f"({q:.10f},{v * 1000:.8f})" for q, _, v, _, _ in curve)
        + "};",
    ]
    for q, beta, value, lo, hi in curve:
        a, s, b = (v * 1000 for v in (lo, value, hi))
        body.append(
            rf"\draw[curveink,line width=1.05pt] (axis cs:{q:.10f},{a:.8f}) -- (axis cs:{q:.10f},{b:.8f});"
        )
        for tick in (a, b):
            body.append(
                rf"\draw[curveink] ([xshift=-2pt]axis cs:{q:.10f},{tick:.8f}) -- ([xshift=2pt]axis cs:{q:.10f},{tick:.8f});"
            )
        fill = "white" if beta == 0 else "curveink"
        body.append(
            rf"\draw[draw=curveink,fill={fill},line width=1pt] (axis cs:{q:.10f},{s:.8f}) circle[radius=2.65pt];"
        )
    p, lower, upper = (v * 1000 for v in primary)
    body += [
        r"\end{axis}",
        r"\begin{axis}[name=endpoint,at={($(curve.south west)+(0,-2.35cm)$)},anchor=north west,"
        r"width=11.6cm,height=1.2cm,axis x line*=bottom,axis y line=none,ytick=\empty,"
        r"title={B\quad 预设主比较：低档增量减高档增量},"
        r"xlabel={配对增量之差（$\times10^{-3}$）},"
        + f"xmin={xlo:.8f},xmax={xhi:.8f},ymin=.0,ymax=1]",
        r"\draw[gray!70] (axis cs:0,.0) -- (axis cs:0,.85);",
        r"\draw[refink,densely dashed,line width=.9pt] (axis cs:2,.0) -- (axis cs:2,.85);",
        rf"\draw[testink,line width=1.65pt] (axis cs:{lower:.8f},.43) -- (axis cs:{upper:.8f},.43);",
        rf"\draw[testink] (axis cs:{lower:.8f},.32) -- (axis cs:{lower:.8f},.54);",
        rf"\draw[testink] (axis cs:{upper:.8f},.32) -- (axis cs:{upper:.8f},.54);",
        rf"\fill[testink] (axis cs:{p:.8f},.43) circle[radius=3pt];",
        r"\end{axis}",
        r"\node[anchor=north west,align=left,font=\small] at ($(endpoint.south west)+(-.85cm,-1.18cm)$) {"
        + f"{origin}，$n={n:,}$。误差线是按同一用户计算的 95\\% 配对区间。"
        + r"\\A：空心点表示筛选选择 $\beta=0$，增量按定义为零。B：虚线为预设实际量级 $+0.002$。};",
        r"\end{tikzpicture}\end{document}",
    ]
    return "\n".join(body)


def render(curve, primary, n, prefix, fixture=False):
    with TemporaryDirectory(prefix="ease-density-tex-") as temp:
        work = Path(temp)
        (work / "plot.tex").write_text(latex(curve, primary, n, fixture))
        cmd = [
            "xelatex",
            "-no-shell-escape",
            "-halt-on-error",
            "-interaction=nonstopmode",
            "plot.tex",
        ]
        job = subprocess.run(
            cmd,
            cwd=work,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            check=False,
        )
        if job.returncode:
            raise RuntimeError("\n".join(job.stdout.splitlines()[-25:]))
        prefix.parent.mkdir(parents=True, exist_ok=True)
        pdf = prefix.with_suffix(".pdf")
        shutil.copyfile(work / "plot.pdf", pdf)
        subprocess.run(
            ["pdftocairo", "-png", "-singlefile", "-r", "190", str(pdf), str(prefix)],
            check=True,
        )


def fixture(prefix):
    # No project input is opened. One user's four values give each endpoint
    # interaction, so the direct paired CI can differ from marginal CI arithmetic.
    import numpy as np
    from scipy.stats import t

    n = 64
    rng = np.random.default_rng(7189)
    common = rng.normal(0, 0.0007, n)
    groups = [
        m + common + rng.normal(0, 0.00045, n)
        for m in (0.0023, 0.0017, 0.0006, 0.0003, 0.0001, -0.0004)
    ]
    groups[3] = np.zeros(n)
    budgets, choices, gains = [], [], []

    def vals(delta):
        avg = delta.mean()
        half = t.ppf(0.975, n - 1) * delta.std(ddof=1) / math.sqrt(n)
        return {
            "users": n,
            "cutoff": "100",
            "diff": avg,
            "lo": avg - half,
            "hi": avg + half,
        }

    for tag, count, beta, delta in zip(
        LEVELS,
        [107774, 177031, 354061, 708122, 1416244, 3144885],
        [1, 0.75, 1, 0, 0.25, -0.25],
        groups,
        strict=True,
    ):
        budgets.append(
            {
                "level": tag,
                "retained_negative": count,
                "warm_ordered_pairs": 17703056,
                "negative_density": count / 17703056,
            }
        )
        choices.append(
            {"level": tag, "mode": "p1", "family": "plus_observed_residual", "b": beta}
        )
        gains.append({"level": tag, "contrast": "native_selected", **vals(delta)})
    end = [
        {
            "level": "endpoints",
            "contrast": "low_gain_minus_high_gain",
            "off": groups[-1].mean(),
            "on": groups[0].mean(),
            **vals(groups[0] - groups[-1]),
        }
    ]
    curve, primary = extract(budgets, choices, gains, end, n)
    render(curve, primary, n, prefix, fixture=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--fixture-prefix",
        type=Path,
        help="Render synthetic data outside the research output directory",
    )
    args = parser.parse_args()
    if args.fixture_prefix:
        if args.fixture_prefix.resolve().is_relative_to(RESULTS.resolve()):
            parser.error("Synthetic output must not enter the movie results directory")
        fixture(args.fixture_prefix)
    else:
        # This script reads published summary tables; it never constructs/scans reserve histories.
        if not (RESULTS / "assessment.json").exists():
            parser.error(
                "The reserve assessment is absent. No research figure was created."
            )
        plot = extract(
            *(
                read(RESULTS / f)
                for f in (
                    "empirical-budgets.csv",
                    "choices.csv",
                    "reserve-results.csv",
                    "endpoint-contrasts.csv",
                )
            ),
            7884,
        )
        render(*plot, 7884, RESULTS / "movie-density-gains")
