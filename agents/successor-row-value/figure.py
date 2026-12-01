"""Plot both quality bounds against transmitted bytes, plus matched row-value evidence."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent / "results"


def read(name):
    with (ROOT / name).open() as f:
        return list(csv.DictReader(f))


plt.rcParams.update(
    {
        "pdf.fonttype": 42,
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, axes = plt.subplots(1, 2, figsize=(10, 4.15), sharey=True)
symbols = [
    ("reference", "Reference", "s", "#63676c"),
    ("exact", "Lossless", "D", "#397775"),
    ("simple", "Simple", "o", "#246aa2"),
    ("value", "Signed value", "^", "#bd561c"),
]
for ax, (ds, title) in zip(
    axes, [("otto", "OTTO · shopping"), ("adressa", "Adressa · news")]
):
    table = {r["role"]: r for r in read(ds + "-policies.csv")}
    ax.axhspan(-0.30, 1, color="#eaf4ed")
    ax.axhline(1, color="#526b55", ls="--", lw=1)
    for role, label, marker, color in symbols:
        r = table[role]
        x = float(r["bytes"])
        y = max(float(r["hit_upper"]) / 0.0025, float(r["ndcg_upper"]) / 0.001)
        ax.scatter(
            x,
            y,
            s=96,
            marker=marker,
            color=color,
            edgecolor="white",
            linewidth=0.7,
            zorder=3,
            label=label,
        )
        offsets = {
            "reference": (-4, 12),
            "exact": (-5, 14),
            "simple": (-12, -15),
            "value": (8, 8),
        }
        if ds == "adressa":
            offsets.update(exact=(-20, 15), reference=(0, -13))
        ax.annotate(
            f"{x:.1f} B" if role in ("simple", "value") else f"{x:.0f} B",
            (x, y),
            xytext=offsets[role],
            textcoords="offset points",
            ha="right" if role == "exact" else "left",
            fontsize=9,
        )
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel("Mean downlink bytes per refresh")
    ax.set_xlim(365, 1090)
    ax.set_ylim(-0.35, 4.05)
    ax.grid(axis="y", alpha=0.18)
axes[0].set_ylabel(
    "Larger of the two loss upper bounds\nrelative to its permitted loss"
)
handles, labels = axes[-1].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False)
fig.subplots_adjust(left=0.11, bottom=0.24, top=0.91, right=0.98, wspace=0.12)
for ext in ["png", "pdf"]:
    fig.savefig(
        ROOT / f"quality-bytes.{ext}",
        dpi=200,
        facecolor="white",
        metadata={"CreationDate": None, "ModDate": None} if ext == "pdf" else None,
    )

fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), sharey=True)
settings = [
    ("anchor", "Anchor, reach, row length"),
    ("anchor_turnover", "+ top-10 turnover"),
    ("identical_row", "Identical source & successors"),
    ("identical_row_turnover", "+ top-10 turnover"),
]
for ax, ds in zip(axes, ["otto", "adressa"]):
    rows = {
        r["matching"]: r
        for r in read(ds + "-mechanism.csv")
        if r["predictor"] == "plugin"
    }
    for y, (key, _) in enumerate(settings[::-1]):
        r = rows[key]
        v = float(r["within_hit"]) * 100
        lo = float(r["within_hit_lo95"]) * 100
        hi = float(r["within_hit_hi95"]) * 100
        ax.errorbar(
            v, y, xerr=[[v - lo], [hi - v]], fmt="o", color="#35678c", capsize=3
        )
    ax.axvline(0, color="#777", lw=0.8)
    ax.set_title(
        ds.upper() if ds == "otto" else "Adressa", loc="left", fontweight="bold"
    )
    ax.grid(axis="x", alpha=0.2)
    ax.set_xlabel("Difference in net hits per 100 activations")
    ax.set_xlim(-17, 18)
    ax.set_ylim(-0.6, 3.6)
axes[0].set_yticks(np.arange(4), [s for _, s in settings[::-1]])
fig.subplots_adjust(left=0.23, right=0.98, top=0.88, bottom=0.20, wspace=0.12)
for ext in ["png", "pdf"]:
    fig.savefig(
        ROOT / f"row-utility.{ext}",
        dpi=200,
        facecolor="white",
        metadata={"CreationDate": None, "ModDate": None} if ext == "pdf" else None,
    )
