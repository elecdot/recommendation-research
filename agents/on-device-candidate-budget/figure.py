"""Draw the confirmatory budget curves from the published paired estimates."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent / "results"
with (ROOT / "effects.csv").open() as f:
    data = [
        r
        for r in csv.DictReader(f)
        if (r["mode"], r["a"], r["b"]) == ("main", "routed", "static")
    ]
colors = {"packet": "#3665a1", "browsed": "#c65526"}
plt.rcParams.update(
    {
        "font.size": 10,
        "pdf.fonttype": 42,
        "axes.spines.top": False,
        "axes.spines.right": False,
    }
)
fig, axes = plt.subplots(1, 3, figsize=(10.6, 3.8), sharey=True)
for ax, (dataset, title) in zip(
    axes,
    [
        ("yoochoose", "YOOCHOOSE"),
        ("retailrocket", "Retailrocket"),
        ("globo", "Globo G1"),
    ],
):
    for reg in ["packet", "browsed"] if dataset != "globo" else ["browsed"]:
        rows = sorted(
            (r for r in data if r["dataset"] == dataset and r["eligibility"] == reg),
            key=lambda r: int(r["cap"]),
        )
        xs = [int(r["cap"]) / 1024 for r in rows]
        ys = [float(r["delta"]) * 100 for r in rows]
        low = [y - float(r["lo95"]) * 100 for r, y in zip(rows, ys)]
        high = [float(r["hi95"]) * 100 - y for r, y in zip(rows, ys)]
        label = {
            "packet": "Only prefetched IDs",
            "browsed": "Browsed IDs also eligible",
        }[reg]
        if dataset == "globo":
            label = "Both eligibility rules"
        ax.errorbar(
            xs,
            ys,
            yerr=[low, high],
            marker="o" if reg == "browsed" else "s",
            capsize=3,
            color=colors[reg] if dataset != "globo" else "#31695f",
            linewidth=1.8,
            label=label,
        )
    ax.set_xscale("log", base=2)
    ax.set_xticks([0.25, 0.5, 1, 2], ["0.25", "0.5", "1", "2"])
    ax.axhline(0, color="#777777", linewidth=0.7)
    ax.axhline(1, color="#777777", ls=(0, (3, 3)), linewidth=0.9)
    ax.set_title(title, loc="left", fontweight="bold")
    ax.set_xlabel("Persistent state cap (KiB)")
    ax.grid(axis="y", alpha=0.16)
    ax.set_ylim(-0.35, 8.2)
axes[0].set_ylabel("Additional top-10 hits per 100\nfresh next-item predictions")
handles, labels = axes[0].get_legend_handles_labels()
h, l = axes[-1].get_legend_handles_labels()
fig.legend(
    handles + h,
    labels + l,
    loc="lower center",
    ncol=3,
    frameon=False,
    bbox_to_anchor=(0.5, -0.015),
)
fig.subplots_adjust(left=0.1, right=0.99, bottom=0.27, top=0.9, wspace=0.14)
fig.savefig(ROOT / "budget-curves.png", dpi=220, facecolor="white")
fig.savefig(
    ROOT / "budget-curves.pdf",
    metadata={"CreationDate": None, "ModDate": None},
    facecolor="white",
)
