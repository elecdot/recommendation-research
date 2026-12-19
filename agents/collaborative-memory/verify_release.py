"""Offline checks for the research bundle. No new evaluation data are opened.

The optional checks use synthetic inputs, code, and the aggregate tables in Git.
Use the study-specific reproduction notes for licensed respondent archives.
"""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from urllib.parse import unquote, urlsplit


ROOT = Path(__file__).resolve().parent
ENV = {**os.environ, "OPENBLAS_NUM_THREADS":"1","MKL_NUM_THREADS":"1",
       "OMP_NUM_THREADS":"1","NUMEXPR_NUM_THREADS":"1","PYTHONDONTWRITEBYTECODE":"1"}
PAPERS = (
    "heterogeneity/paper", "heterogeneity/tails", "heterogeneity/actions",
    "anchors/paper", "power/paper", "orders/paper", "partition/paper",
    "aggregation/paper", "valuation/paper", "valuation/budget",
    "collective/sphere", "relearning/feedback",
    "brief",
)


def links():
    count=0
    bad=[]
    for f in sorted(ROOT.rglob("*.md")):
        for i,line in enumerate(f.read_text().splitlines(),1):
            for link in re.findall(r"\]\(([^)]+)\)",line):
                u=urlsplit(link)
                if u.scheme or not u.path:
                    continue
                count+=1
                if not (f.parent/unquote(u.path)).exists():
                    bad.append((str(f.relative_to(ROOT)),i,u.path))
    if bad:
        raise RuntimeError(f"unavailable local paths {bad}")
    for target in re.findall(r"\\href\{([^}]+)\}", (ROOT/"brief.tex").read_text()):
        if not urlsplit(target).scheme:
            if not (ROOT/target).is_file():
                raise RuntimeError(f"invalid brief target {target}")
            count+=1
    print("Local link targets checked",count,flush=True)


def run(cwd,*cmd):
    p=subprocess.run(cmd,cwd=cwd,env=ENV,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    if p.returncode:
        print(p.stdout[-3500:].decode(errors="replace"),file=sys.stderr)
        raise RuntimeError(f"{cmd} returned {p.returncode}")
    return p.stdout


def builds(out):
    total=0
    for f in PAPERS:
        source=(ROOT/f).with_suffix(".tex")
        archive=source.with_suffix(".pdf")
        directory=out/source.parent.name/source.stem
        directory.mkdir(parents=True)
        engine="-xelatex" if f=="brief" else "-pdf"
        run(source.parent,"latexmk",engine,"-interaction=nonstopmode","-halt-on-error",
            "-outdir="+str(directory),source.name)
        compiled=directory/archive.name
        log=(directory/(source.stem+".log")).read_text(errors="replace")
        issues=[x for x in log.splitlines() if "Overfull" in x or "undefined" in x.lower()
                or "Warning:" in x]
        if issues:
            print(f"{f} diagnostics",issues[:12],flush=True)
        built=run(directory,"pdftotext","-layout",compiled.name,"-")
        saved=run(directory,"pdftotext","-layout",str(archive),"-")
        if not built or b"??" in built or built!=saved:
            raise RuntimeError(f"{f} text changed on rebuild or contains an unresolved reference")
        pages=built.count(b"\f")
        total+=pages
        print(f"{f} reproduced {pages} pages",flush=True)
    print(f"All {len(PAPERS)} PDFs matched extracted page text, {total} pages",flush=True)


def check_py(area, filename, *args):
    run(ROOT/area,sys.executable,"-B",filename+".py",*map(str,args))
    print("passed",area,filename,flush=True)


def synthetic(out):
    modules={
        "heterogeneity":("check_pointwise","check_lattice_review","check_instance",
                         "check_tail_review","check_contexts","check_flag",
                         "verify_matrix","review_check","check_records","check_tiny"),
        "assurance":("check_interval","check_frontier","check_final"),
        "power":("test_code",),
        "orders":("check","cross","check_simple"),
        "partition":("check_convex","minimax_check"),
        "anchors":("check_archive","check_rank_review","check_positive","check_final",
                   "check_star_audit","check_levels","verify_levels"),
        "collective":("short_final","geometry_check","verify-bracket-review"),
    }
    for area, names in modules.items():
        for name in names:
            check_py(area,name)
    check_py("power","verify_finite","--skip-menu")
    targets={
        "tail":"tail.csv","tail_plot":"tail-plot.csv","tail_loss":"tail-loss.csv",
        "flag":"flag.json","context_tail":"context-tail.json"
    }
    for name,target in targets.items():
        check_py("heterogeneity",name,"--out",out/target)
        if (ROOT/"heterogeneity"/target).read_bytes()!=(out/target).read_bytes():
            raise RuntimeError(f"{target} was not reproduced")
    demo=run(ROOT/"heterogeneity",sys.executable,"-B","tail_demo.py","--example","all")
    if demo!=(ROOT/"heterogeneity"/"tail-demo.json").read_bytes():
        raise RuntimeError("the pre-feedback demo did not reproduce")
    print("Synthetic summary files and five demos matched byte for byte",flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--papers",action="store_true")
    cli.add_argument("--synthetic",action="store_true")
    args=cli.parse_args()
    links()
    with tempfile.TemporaryDirectory(prefix="collaborative-memory-") as path:
        if args.papers:
            builds(Path(path))
        if args.synthetic:
            synthetic(Path(path))
