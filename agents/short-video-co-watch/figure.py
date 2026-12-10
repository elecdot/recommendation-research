"""Draw the two evidence settings on a common decision scale using PGFPlots."""

import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent


def rows(name):
    with (HERE/"results"/name).open(encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def main():
    real = {(r["model"],r["base"]):r for r in rows("test-effects.csv")
            if r["cohort"]=="pooled" and r["source"]=="RR"}
    dense = {r["comparison"]:r for r in rows("dense-crossed.csv")
             if r["target"]=="long" and r["selection"]=="all"}
    points = []
    for y,label,key in ((8,"加入旧分发信息",("audience","content")),
                        (7,"按本次反馈更新内容偏好",("compact","state")),
                        (6,"总是按具体视频对更新",("always","pair_prior")),
                        (5,"仅在两批观众同号时更新",("agreement","pair_prior")),
                        (4,"完整视频对模型相对紧凑模型",("always","compact"))):
        r=real[key]
        points.append((y,label,"navy",*[float(r[k]) for k in ("gain_per_1000","bounded_lo","bounded_hi")]))
    for y,label,key in ((2,"基础排序的共同观众从32人增至全体","base_full_minus_uniform32"),
                        (1,"总是按具体视频对更新","always"),(0,"仅在两批观众同号时更新","agree")):
        r=dense[key]
        points.append((y,label,"rust",*[1000*float(r[k]) for k in ("gain","crossed_low","crossed_high")]))
    labels=",".join("{"+p[1]+"}" for p in points)
    ticks=",".join(str(p[0]) for p in points)
    tex=r"""\documentclass[border=5pt]{standalone}
\usepackage{fontspec,xeCJK,pgfplots}
\setmainfont{TeX Gyre Heros}
\setCJKmainfont{Noto Sans CJK SC}
\pgfplotsset{compat=1.18}
\definecolor{navy}{HTML}{155E75}
\definecolor{rust}{HTML}{AC4B26}
\begin{document}
\begin{tikzpicture}
\begin{axis}[width=12cm,height=6.5cm,scale only axis,xmin=-2.5,xmax=5.0,ymin=-.55,ymax=9,
xtick={-2,-1,0,1,2,3,4,5},ytick={TICKS},yticklabels={LABELS},
ytick style={draw=none},tick label style={font=\small},
axis x line*=bottom,axis y line*=left,axis line style={gray!60},xmajorgrids,grid style={gray!18},
xlabel={每 1,000 次二选一多选中的长看次数},xlabel style={font=\small},
clip=false]
\draw[gray!65] (axis cs:0,-.45) -- (axis cs:0,8.4);
\node[navy,anchor=west,font=\bfseries\small] at (axis cs:-2.45,8.78)
{KuaiRand\quad 随机插播};
\node[rust,anchor=west,font=\bfseries\small] at (axis cs:-2.45,2.85)
{KuaiRec\quad 近稠密面板};
""".replace("TICKS",ticks).replace("LABELS",labels)
    for y,_,color,est,lo,hi in points:
        tex += (r"\addplot[only marks,mark=*,mark size=2.4pt,color=COLOR,mark options={fill=COLOR,draw=COLOR},"
                r"error bars/.cd,x dir=both,x explicit,error bar style={line width=1.05pt}] "
                r"coordinates {(EST,Y) += (PLUS,0) -= (MINUS,0)};" + "\n").replace(
                    "COLOR",color).replace("EST",f"{est:.8f}").replace("Y",str(y)).replace(
                    "PLUS",f"{hi-est:.8f}").replace("MINUS",f"{est-lo:.8f}")
    tex+=r"\end{axis}\end{tikzpicture}\end{document}"
    with TemporaryDirectory(prefix="cowatch-plot-") as tmp:
        d=Path(tmp)
        (d/"forest.tex").write_text(tex,encoding="utf-8")
        run=subprocess.run(["xelatex","-halt-on-error","-interaction=nonstopmode","forest.tex"],
                           cwd=d,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
        if run.returncode:
            raise RuntimeError(run.stdout[-2500:])
        subprocess.run(["pdftocairo","-png","-singlefile","-r","200",d/"forest.pdf",
                        HERE/"results/ranking-effects"],check=True)


if __name__=="__main__":
    main()
