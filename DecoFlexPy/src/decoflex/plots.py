"""Plots of the references, the trees and the deconvolutions. They need matplotlib.

Each function draws in the given axes, or in a new figure, and returns the axes. To save
the figure use axes.figure.savefig("name.pdf").
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import MaxNLocator
from scipy.cluster.hierarchy import dendrogram

from .tree import linkage_of

_INK, _MUTED = "#191919", "#666666"
_BLUE, _ORANGE, _AQUA = "#257de0", "#f47230", "#00b894"
_LIGHT_TO_DARK = LinearSegmentedColormap.from_list(
    "blues", ["#f4f8fd", _BLUE, "#0d3a70"])


def plot_dendrogram(reference, k=None, distance_method="euclidean",
                    hclust_method="average", ax=None):
    """Hierarchical clustering of the cell types of a reference, the one that
    discover_tree() cuts. With k, a line shows where it is cut in k groups."""
    ax = _axes(ax)
    merges = linkage_of(reference, distance_method, hclust_method)
    dendrogram(merges, labels=list(reference.columns), ax=ax, color_threshold=0,
               above_threshold_color=_BLUE, leaf_rotation=90)
    if k is not None:
        heights = np.append(np.sort(merges[:, 2])[::-1], 0)
        ax.axhline(heights[k - 2 : k].mean(), color=_ORANGE, linestyle="--")
        ax.set_title(f"Cut in {k} groups", loc="left")
    ax.set_ylabel("Distance")
    return ax


def plot_correlations(reference, ax=None):
    """Correlations between the profiles of the cell types of a reference."""
    correlation = np.corrcoef(reference.to_numpy(), rowvar=False)
    names = list(reference.columns)
    ax = _axes(ax)
    image = _heatmap(ax, correlation, names, names, vmin=min(0, correlation.min()),
                     vmax=1, text="{:.2f}")
    ax.tick_params(axis="x", rotation=90)
    ax.figure.colorbar(image, ax=ax, label="Correlation", shrink=0.8)
    return ax


def plot_convergence(history, ax=None):
    """Divergence of each iteration, from the history of a Level or the running_info
    of a result of NMMFlex."""
    ax = _axes(ax)
    lines = [("divergence_value_x", "X", _BLUE, "-"),
             ("divergence_value_y", "Y", _ORANGE, "-"),
             ("divergence_value_z", "Z", _AQUA, "-"),
             ("divergence_value", "Total", _INK, "-"),
             ("delta_divergence_value", "Change", _MUTED, "--")]
    lines = [line for line in lines if (history[line[0]] > 0).any()]
    if [name for _, name, _, _ in lines] == ["X", "Total", "Change"]:
        lines = lines[1:]  # the total is only X
    for column, name, color, style in lines:
        shown = history[history[column] > 0]
        ax.plot(shown["iteration"], shown[column], style, color=color, label=name,
                linewidth=2)
    ax.set(xlabel="Iteration", ylabel="Divergence", yscale="log")
    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    ax.legend(frameon=False)
    return ax


def plot_grid_search(table, value="divergence", ax=None):
    """Results of a grid search, from grid_search_table(): a line if only one of the
    weights changes, and a heatmap if both do. value can also be 'delta'."""
    ax = _axes(ax)
    changing = [name for name in ("alpha", "beta") if table[name].nunique() > 1]
    if len(changing) == 2:
        grid = table.pivot(index="beta", columns="alpha", values=value)
        image = _heatmap(ax, grid.to_numpy(), [f"{a:g}" for a in grid.columns],
                         [f"{b:g}" for b in grid.index], text="{:.3g}")
        ax.set(xlabel="alpha", ylabel="beta")
        ax.figure.colorbar(image, ax=ax, label=value.capitalize(), shrink=0.8)
        return ax
    name = changing[0] if changing else "alpha"
    ordered = table.sort_values(name)
    ax.plot(ordered[name], ordered[value], "o-", color=_BLUE, linewidth=2)
    ax.set(xlabel=name, ylabel=value.capitalize(), yscale="log")
    return ax


def _axes(ax):
    if ax is None:
        _, ax = plt.subplots(layout="constrained")
    ax.spines[["top", "right"]].set_visible(False)
    return ax


def _heatmap(ax, values, columns, rows, text, **options):
    image = ax.imshow(values, cmap=_LIGHT_TO_DARK, aspect="equal", **options)
    ax.set_xticks(range(len(columns)), columns)
    ax.set_yticks(range(len(rows)), rows)
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    for (i, j), value in np.ndenumerate(values):
        dark = image.norm(value) > 0.45
        ax.text(j, i, text.format(value), ha="center", va="center", fontsize=8,
                color="white" if dark else _INK)
    return image
