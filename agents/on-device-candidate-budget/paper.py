"""Typeset the standalone Chinese report with Pandoc, XeLaTeX and Noto CJK fonts."""

from pathlib import Path
import os
import re
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
source = (HERE / "report.md").read_text()
title = source.splitlines()[0].removeprefix("# ")
body = source[source.index("## 摘要") :]
body = re.sub(r"^##(#?) ", r"#\1 ", body, flags=re.MULTILINE)
# The PDF figure has vector text and points in the original study directory.
body = body.replace("](results/budget-curves.png)", "](results/budget-curves.pdf)")
preamble = r"""
\usepackage{fancyhdr}
\usepackage{titlesec}
\usepackage{needspace}
\fancyhf{}
\fancyhead[L]{\small\sffamily 端侧推荐研究}
\fancyhead[R]{\small\sffamily 候选缓存与协同信息}
\fancyfoot[C]{\small\thepage}
\setlength{\headheight}{15pt}
\renewcommand{\headrulewidth}{0.25pt}
\pagestyle{fancy}
\titleformat{\section}{\Large\sffamily\bfseries}{}{0pt}{}
\titleformat{\subsection}{\large\sffamily\bfseries}{}{0pt}{}
\setlength{\emergencystretch}{3em}
\usepackage{xcolor}
\definecolor{CacheLink}{HTML}{285F76}
\AtBeginDocument{\renewcommand{\figurename}{图}\hypersetup{pdfauthor={elecdot research workspace}}}
"""
with tempfile.TemporaryDirectory() as tmp:
    header = Path(tmp) / "header.tex"
    header.write_text(preamble)
    cmd = [
        "pandoc",
        "--from=markdown+tex_math_dollars",
        "--pdf-engine=xelatex",
        "--resource-path=.",
        "--include-in-header",
        str(header),
        "-M",
        "title=" + title,
        "-M",
        "subtitle=基于三个点击日志与真实字节预算的独立研究",
        "-M",
        "date=2026 年 12 月 1 日",
        "-V",
        "papersize=a4",
        "-V",
        "geometry:margin=21mm",
        "-V",
        "fontsize=11pt",
        "-V",
        "linestretch=1.17",
        "-V",
        "mainfont=TeX Gyre Pagella",
        "-V",
        "sansfont=TeX Gyre Heros",
        "-V",
        "monofont=DejaVu Sans Mono",
        "-V",
        "CJKmainfont=Noto Serif CJK SC",
        "-V",
        "CJKsansfont=Noto Sans CJK SC",
        "-V",
        "colorlinks=true",
        "-V",
        "urlcolor=CacheLink",
        "-o",
        str(HERE / "report.pdf"),
    ]
    subprocess.run(
        cmd,
        input=body,
        text=True,
        cwd=HERE,
        check=True,
        env=dict(os.environ, SOURCE_DATE_EPOCH="1796083200", FORCE_SOURCE_DATE="1"),
    )
