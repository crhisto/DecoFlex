"""Draw the plot of BENCHMARKS.md from results/speed.json. Needs matplotlib.

    python plots.py
"""

import json
from pathlib import Path

import matplotlib.pyplot as plt

RESULTS = Path(__file__).resolve().parent / "results"
INK, MUTED, GRID = "#191919", "#666666", "#e7e7e7"
COLORS = {"Python": "#f47230", "Go": "#00b894", "Rust": "#257de0"}

plt.rcParams.update({
    "font.family": "sans-serif", "font.size": 11,
    "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
    "text.color": INK, "axes.edgecolor": "#c2c2c2", "xtick.color": MUTED,
    "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})

speed = json.loads((RESULTS / "speed.json").read_text())
figure, axes = plt.subplots(figsize=(9, 3.9))
rows = range(len(speed) - 1, -1, -1)
axes.axvline(1, color=MUTED, linewidth=1.5, dashes=(6, 4), zorder=1)
axes.text(1, len(speed) - 0.42, "R = 1x", color=MUTED, ha="center")
for version, color in COLORS.items():
    seconds = [[problem["versions"][v]["seconds"]["tree"] for v in ("R", version)]
               for problem in speed.values()]
    ratios = [r / other for r, other in seconds]
    axes.scatter(ratios, rows, s=110, color=color, edgecolor="white", linewidth=2,
                 label=version, zorder=3)
    side = -1 if version == "Go" else 1  # Go and Rust are close
    for ratio, row in zip(ratios, rows):
        axes.annotate(f"{ratio:.0f}x", (ratio, row), (10 * side, 0), va="center",
                      ha="left" if side == 1 else "right",
                      textcoords="offset points")
axes.set_xscale("log")
ticks = [1, 3, 10, 30, 100, 300, 1000]
axes.set_xticks(ticks, [f"{tick}x" for tick in ticks])
axes.minorticks_off()
axes.set_xlim(0.8, 1200)
axes.set_ylim(-0.5, len(speed) - 0.45)
axes.set_yticks(rows, [f"{name}\n{p['cells']:,} cells x {p['genes']:,} genes"
                       for name, p in speed.items()], color=INK)
axes.tick_params(axis="y", length=0)
axes.grid(axis="x", color=GRID, linewidth=0.8)
axes.set_axisbelow(True)
axes.set_xlabel("Times faster than R (log scale)", color=MUTED)
figure.legend(loc="upper right", ncols=3, frameon=False, handletextpad=0.2,
              bbox_to_anchor=(0.985, 0.985))
figure.subplots_adjust(left=0.24, right=0.97, top=0.79, bottom=0.2)
figure.text(0.02, 0.97, "How much faster each version is than R", va="top",
            fontsize=14, fontweight="bold")
figure.text(0.02, 0.885, "One tree-guided deconvolution. Go and Rust use every CPU. "
            "Same data, same results.", va="top", color=MUTED)
figure.savefig(RESULTS / "speedup.png", dpi=160, facecolor="white")
