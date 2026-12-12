"""Generate the report figures from published aggregates and build the checked PDF."""

import csv
import math
import os
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
E = ROOT / "experiments/ease-market-granularity"
A = E / "results/assessment"
TMP = ROOT / "artifacts/ease-market-granularity/publication"


def read(p):
    with p.open() as f:
        return list(csv.DictReader(f))


def only(rows, **which):
    found = [r for r in rows if all(r[k] == str(v) for k, v in which.items())]
    if len(found) != 1:
        raise ValueError((len(found), which))
    return found[0]


class Drawing:
    def __init__(self, height):
        self.lines = [
            r"\begin{tikzpicture}[x=1mm,y=1mm,font=\sffamily\fontsize{9}{11}\selectfont]",
            rf"\path[use as bounding box] (0,0) rectangle (168,{height});",
        ]

    def line(self, x, y, x2, y2, style="Grid"):
        self.lines.append(rf"\draw[{style}] ({x:.3f},{y:.3f}) -- ({x2:.3f},{y2:.3f});")

    def rect(self, x, y, x2, y2, style):
        self.lines.append(rf"\fill[{style}] ({x:.3f},{y:.3f}) rectangle ({x2:.3f},{y2:.3f});")

    def dot(self, x, y, style, r=0.83):
        self.lines.append(rf"\fill[{style}] ({x:.3f},{y:.3f}) circle ({r}mm);")

    def label(self, x, y, string, side="center", style="Ink"):
        self.lines.append(
            rf"\node[anchor={side},inner sep=0pt,text={style}] at ({x:.3f},{y:.3f}) {{{string}}};"
        )

    def save(self, file):
        (TMP / file).write_text("\n".join(self.lines + [r"\end{tikzpicture}"]) + "\n")


def waterfall():
    a = read(A / "fsq-test/support.csv")

    def get(x, y):
        return 1000 * float(only(a, lhs=x, rhs=y)["delta"])

    effects = [get("S", "M"), get("C", "S"), get("G", "C")]
    net = get("G", "M")
    assert abs(sum(effects) - net) < 1.0e-10
    fig = Drawing(54)
    zero = 33
    unit = 12.4
    fig.line(0, zero, 167, zero, "Slate,thin")
    fig.label(0, zero + 3, "基准 F", "west", "Slate")
    cumulative = 0
    for i, (name, d) in enumerate(
        zip(["抹平负边幅度", "摊开负边位置", "给正边补分", "总变化"], effects + [net])
    ):
        color = "Coral" if d < 0 else ("Teal" if i == 2 else "Ink")
        left = 14 + i * 39
        right = left + 27
        if i == 3:
            cumulative = 0
        fig.rect(left, zero + unit * cumulative, right, zero + unit * (cumulative + d), color)
        cumulative += d
        y = zero + unit * cumulative
        if i < 2:
            fig.line(right, y, right + 12, y, "Slate,thin,dashed")
        fig.label((left + right) / 2, 5, name)
        fig.label(
            (left + right) / 2, y + (3 if d > 0 else -3), rf"\bfseries \({d:+.3f}\)", style=color
        )
    fig.save("waterfall.tex")


def nulls():
    a = read(E / "results/worlds/outcomes.csv")
    c = read(E / "results/resolution/draws.csv")
    f = Drawing(61)

    def center(x):
        return 27 + 116 * (x + 2) / 16

    for t in range(-2, 15, 2):
        x = center(t)
        f.line(x, 9, x, 53, "Grid" if t else "Slate")
        f.label(x, 5, rf"\({t}\)", style="Slate")
    for i, (key, label) in enumerate(
        [
            ("transfer_M-D", r"$M-D$"),
            ("transfer_M-N", r"$M-N$"),
            ("M-Q", r"$M-Q$"),
            ("M-Qplus", r"$M-Q_+$"),
            ("M-Nplus", r"$M-N_+$"),
        ]
    ):
        if i <= 1:
            vals = {
                int(r["world"]): float(r["delta"]) * 1000
                for r in a
                if r["pool"] == "pilot" and r["contrast"] == key and r["k"] == "100"
            }
        else:
            vals = {
                int(r["world"]): float(r["delta"]) * 1000
                for r in c
                if r["contrast"] == key
                and r["component"] == "total"
                and (r["world"] == "0" or int(r["world"]) > 24)
            }
        y = 49 - i * 9
        f.label(1, y, label, "west")
        obs = vals.pop(0)
        for j, x in vals.items():
            f.dot(center(x), y + 1.7 * math.sin(j * 2.39), "Teal,opacity=.55", 0.63)
        f.line(center(obs), y - 2.65, center(obs), y + 2.65, "Coral,line width=1.25pt")
        f.label(166, y, f"{sum(x >= obs for x in vals.values())} / {len(vals)}", "east")
    f.dot(29, 58, "Teal")
    f.label(32, 58, "模拟", "west")
    f.line(53, 56.6, 53, 59.4, "Coral,line width=1.3pt")
    f.label(56, 58, "真实开发值", "west")
    f.label(166, 58, "达到真实值", "east", "Slate")
    f.save("market-null.tex")


def contexts():
    data = read(E / "fragment/results/test-primary.csv")
    labeldata = read(E / "fragment/results/labels.csv")
    fig = Drawing(64)
    for left, width, xmin, xmax, ticks in (
        (26, 53, -4, 4, (-4, -2, 0, 2, 4)),
        (108, 59, -54, 34, (-50, -25, 0, 25)),
    ):

        def scale(x, start=left, len_=width, lo=xmin, hi=xmax):
            return start + len_ * (x - lo) / (hi - lo)

        for xt in ticks:
            x = scale(xt)
            fig.line(x, 10, x, 53, "Grid" if xt else "Slate")
            fig.label(x, 6, rf"\({xt}\)", style="Slate")
        if left < 50:
            fig.label(1, 60, r"\bfseries 两套完整训练图", "west")
            tags = [
                ("original2", "原图，两件"),
                ("original6", "原图，六件"),
                ("second2", "新图，两件"),
                ("second6", "新图，六件"),
            ]
            for j, (tag, name) in enumerate(tags):
                y = 48 - j * 11
                r = only(data, name=tag)
                x, l, h = [float(r[p]) * 1000 for p in ("delta", "lo16", "hi16")]
                color = "Teal" if x > 0 else "Coral"
                fig.label(1, y, name, "west")
                fig.line(scale(l), y, scale(h), y, color + ",line width=1.35pt")
                fig.dot(scale(x), y, color, 1.1)
        else:
            fig.label(86, 60, r"\bfseries 切段训练，两件输入", "west")
            for j, (tag, name) in enumerate(
                (
                    ("market", "市场"),
                    ("original", "独立簇"),
                    ("fragmented", "本地簇"),
                    ("shuffled", "打乱簇"),
                )
            ):
                y = 48 - j * 11
                r = only(labeldata, arm="fragmented", depth=2, lhs=tag, rhs="empirical")
                x = float(r["delta"]) * 1000
                color = "Teal" if x > 0 else "Coral"
                fig.label(86, y, name, "west")
                fig.rect(scale(0), y - 2.2, scale(x), y + 2.2, color)
                fig.label(
                    scale(x) + (1 if x > 0 else -1),
                    y,
                    rf"\({x:+.1f}\)",
                    "west" if x > 0 else "east",
                    color,
                )
    fig.save("length.tex")


def compression():
    primary = read(E / "results/posthoc/pruning.csv")
    sparse = read(E / "transfer/results/pruning.csv")
    fig = Drawing(67)
    for j, (title, top) in enumerate([("Foursquare", 3), ("短训练档案", 20)]):
        x0 = j * 86 + 10
        step = 15.5
        sy = 40 / top
        fig.label(1 + 86 * j, 63, r"\bfseries " + title, "west")
        for t in [0, 1, 2, 3] if j == 0 else [0, 5, 10, 15, 20]:
            fig.line(x0, 14 + sy * t, x0 + step * 4, 14 + sy * t, "Grid")
            fig.label(x0 - 2, 14 + sy * t, str(t), "east", "Slate")
        for i, d in enumerate((64, 32, 16, 8, 4)):
            x = x0 + i * step
            fig.label(x, 7, f"1/{d}", style="Slate")
        fig.line(x0, 14 + sy, x0 + 4 * step, 14 + sy, "Slate,dashed")
        datasets = (
            [("fsq", "test", "Teal"), ("fsq", "chronology", "Sky")]
            if j == 0
            else [("bright", "test", "Teal"), ("gowalla", "test", "Coral")]
        )
        for name, role, color in datasets:
            for policy in ("rows", "abs"):
                prev = None
                for i, d in enumerate((64, 32, 16, 8, 4)):
                    if name == "gowalla":
                        if d > 8:
                            continue
                        r = only(sparse, lhs="F", rhs=f"prune:{policy}:{1 / d}")
                    else:
                        r = only(
                            primary, dataset=name, role=role, competitor=f"prune:{policy}:{1 / d}"
                        )
                    x = x0 + i * step
                    y = 14 + sy * float(r["delta"]) * 1000
                    if prev:
                        fig.line(
                            *prev,
                            x,
                            y,
                            color + (",dotted" if policy == "abs" else "") + ",line width=.95pt",
                        )
                    fig.dot(x, y, color, 0.9 if policy == "rows" else 0.62)
                    prev = (x, y)
    fig.label(40, 62, "随机", style="Teal")
    fig.label(63, 62, "时间顺序", style="Sky")
    fig.label(130, 62, "Brightkite", style="Teal")
    fig.label(155, 62, "Gowalla", style="Coral")
    fig.save("pruning.tex")


def quality():
    scores = read(A / "fsq-suffix/scores.csv")
    costs = read(E / "results/timing/fsq.csv")
    extra = read(E / "results/posthoc/paired-walk-cost.csv")
    later = read(A / "fsq-suffix/walk-retention.csv")
    fig = Drawing(78)

    def xx(b):
        return 20 + 135 * (math.log10(b) - 0.11) / 1.97

    def yy(q):
        return 13 + 55 * (q - 0.35) / 0.03

    for t in (2, 3, 5, 10, 20, 30, 50, 90):
        x = xx(t)
        fig.line(x, 13, x, 68)
        fig.label(x, 9, str(t), style="Slate")
    for t in (0.35, 0.355, 0.36, 0.365, 0.37, 0.375, 0.38):
        fig.line(20, yy(t), 155, yy(t))
        fig.label(17, yy(t), f"{t:.3f}", "east", "Slate")
    fig.label(87, 2, "常驻数组  /  MB，对数轴", style="Slate")
    fig.label(8, 74, r"\bfseries NDCG@100", "west")
    labels = [
        ("incidence_graph_walk", "单跳", 0, -5),
        ("incidence_walk_static_centered", "静态 4", 4, 4),
        ("incidence_walk_centered_best", "动态 64", 0, 8),
        ("graph_walk", "单跳表", -8, -4),
        ("ease_centered_128", "正表二跳", 0, -5),
        ("full", "完整 F", 0, -4),
        ("alt:visits-64:nonzero_mean", "分组 G", 0, -4),
        ("walk_static_centered", "静态表", -9, 5),
        ("rows_8", "加 1/8 负表", 2, 10),
        ("with_M", "加完整负表", 0, 5),
    ]
    for key, label, dx, dy in labels:
        if key in ("with_M", "rows_8"):
            b = int(only(extra, model=key)["bytes"]) / 1e6
            obs = only(later, lhs="with_M", rhs="rows_8", k=100)
            v = float(obs["left" if key == "with_M" else "right"])
            color = "Coral"
        else:
            b = int(only(costs, label=key)["payload"]) / 1e6
            v = float(only(scores, model=key, k=100)["ndcg"])
            color = "Teal" if key.startswith("incidence") else "Sky"
        x, y = xx(b), yy(v)
        fig.line(x, y, x + dx, y + dy * 0.7, color + ",thin")
        fig.dot(x, y, color, 1.15)
        fig.label(x + dx, y + dy, label, style=color)
    fig.save("quality.tex")


def additions():
    """Paired NDCG changes in thousandths, with the common comparison family."""
    chart = Drawing(76)
    arms = [("M", "负幅度", "Sky"), ("binary", "负边数", "Coral"), ("W4", "四入口二跳", "Teal")]
    cases = [
        ("Foursquare 随机", A / "fsq-test"),
        ("Foursquare 时间", A / "fsq-chronology"),
        ("Brightkite", A / "bright-test"),
        ("Gowalla", E / "transfer/results"),
    ]

    def xx(value):
        return 64 + 20.5 * value

    for tick in (-1, 0, 1, 2, 3, 4):
        x = xx(tick)
        chart.line(x, 7.3, x, 67.0, "Slate,thin" if tick == 0 else "Grid,thin")
        chart.label(x, 3.7, rf"\({tick}\)", style="Slate")
    chart.label(0, 73, r"\bfseries 用户与基准 Z", "west")
    chart.label(167, 73, r"\bfseries 增量", "east")
    for col, (_, title, color) in enumerate(arms):
        x = 47 + 32 * col
        chart.dot(x, 73, color, 1.1)
        chart.label(x + 3, 73, title, "west", color)
    for i, (label, dest) in enumerate(cases):
        rows = read(dest / "spatial-additions.csv")
        height = 59.7 - i * 15
        chart.label(0, height + 2.3, label, "west")
        z = float(only(rows, lhs="M", rhs="Z")["right"])
        chart.label(0, height - 2.5, f"Z   {z:.5f}", "west", "Slate")
        if i:
            chart.line(0, height + 7.5, 167, height + 7.5, "Grid,thin")
        for j, (key, _, color) in enumerate(arms):
            y = height + (1 - j) * 4.6
            row = only(rows, lhs=key, rhs="Z")
            v, lo, hi = [1000 * float(row[k]) for k in ("delta", "lo_84", "hi_84")]
            assert -1 < lo <= v <= hi < 4
            chart.line(xx(lo), y, xx(hi), y, color + ",line width=.8pt")
            for edge in (lo, hi):
                chart.line(xx(edge), y - .85, xx(edge), y + .85, color + ",thin")
            chart.dot(xx(v), y, color, 1)
            chart.label(167, y, rf"\({v:+.3f}\)", "east", color)
    chart.save("spatial.tex")


def main():
    TMP.mkdir(parents=True, exist_ok=True)
    waterfall()
    nulls()
    contexts()
    compression()
    quality()
    additions()
    env = os.environ.copy()
    env.update(
        SOURCE_DATE_EPOCH="1797091200",
        TZ="UTC",
        TEXINPUTS=str(HERE) + os.pathsep + os.environ.get("TEXINPUTS", ""),
    )
    for _ in range(2):
        result = subprocess.run(
            [
                "xelatex",
                "-interaction=nonstopmode",
                "-halt-on-error",
                "-no-shell-escape",
                str(HERE / "report.tex"),
            ],
            cwd=TMP,
            env=env,
            check=False,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
        )
        if result.returncode:
            print(result.stdout.decode("utf8", errors="replace")[-2600:])
            result.check_returncode()
    log = (TMP / "report.log").read_text(errors="replace")
    warnings = [
        line
        for line in log.splitlines()
        if any(
            word in line
            for word in (
                "Overfull",
                "Missing character",
                "undefined references",
                "Font Warning",
                "LaTeX Warning",
            )
        )
    ]
    if warnings:
        print("\n".join(warnings[:18]))
    shutil.copyfile(TMP / "report.pdf", HERE / "report.pdf")
    folder = TMP / "pages"
    folder.mkdir(exist_ok=True)
    subprocess.run(
        ["pdftoppm", "-scale-to", "1100", "-png", str(TMP / "report.pdf"), str(folder / "p")],
        check=True,
    )
    print(subprocess.check_output(["pdfinfo", str(TMP / "report.pdf")], text=True))


if __name__ == "__main__":
    main()
