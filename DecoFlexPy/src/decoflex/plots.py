"""Plots of the references, the trees and the deconvolutions. They need matplotlib.

Each function draws in the given axes, or in a new figure, and returns the axes. To save
the figure use axes.figure.savefig("name.pdf"). plot_discovery() draws a complete
figure, and save_convergence() writes files.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from scipy.cluster.hierarchy import dendrogram

from .metrics import models
from .tree import cluster, linkage_of

_INK, _MUTED = "#191919", "#666666"
_BLUE, _ORANGE, _AQUA = "#257de0", "#f47230", "#00b894"
_LIGHT_TO_DARK = LinearSegmentedColormap.from_list(
    "blues", ["#f4f8fd", _BLUE, "#0d3a70"])


def plot_dendrogram(reference, k=None, distance_method="euclidean",
                    hclust_method="average", ax=None):
    """Hierarchical clustering of the cell types of a reference, the one that
    discover_tree() cuts. With k, a line shows where it is cut in k groups, and each
    group is in a box."""
    merges = linkage_of(reference, distance_method, hclust_method)
    return _dendrogram(list(reference.columns), merges, k, _axes(ax))


def plot_correlations(reference, ax=None):
    """Correlations between the profiles of the cell types of a reference. The similar
    ones are together, in the order of the trees at the sides. As in R, these join the
    groups by the largest distance ("complete")."""
    merges = linkage_of(reference, "euclidean", "complete")
    tree = dendrogram(merges, no_plot=True)
    reference = reference.iloc[:, tree["leaves"]]
    correlation = np.corrcoef(reference.to_numpy(), rowvar=False)
    names = list(reference.columns)
    ax = _axes(ax)
    image = _heatmap(ax, correlation, names, names, vmin=min(0, correlation.min()),
                     vmax=1, text="{:.2f}")
    ax.tick_params(axis="x", rotation=90)
    n = len(names)
    scale = 0.15 * n / (merges[-1, 2] or 1)
    for places, heights in zip(tree["icoord"], tree["dcoord"]):
        places = np.array(places) / 10 - 0.5
        heights = n - 0.4 + scale * np.array(heights)
        ax.plot(heights, places, color=_MUTED, linewidth=1)  # at the right
        ax.plot(places, n - 1 - heights, color=_MUTED, linewidth=1)  # on the top
    ax.set(xlim=(-0.5, 1.15 * n - 0.3), ylim=(n - 0.5, -0.15 * n - 0.7))
    ax.figure.colorbar(image, ax=ax, label="Correlation", shrink=0.8)
    return ax


def plot_convergence(history, lines=None, alpha=1, beta=1, zoom=None, ax=None):
    """Divergence of each iteration, from the history of a Level or the running_info
    of a result of NMMFlex.

    lines are the ones to draw, from "X", "Y", "Z", "Total" and "Change". Y and Z are
    multiplied by alpha and beta: with the weights of the model, they are their parts of
    the total. zoom = (from, to) adds a plot below with only these iterations.
    """
    known = {"X": ("divergence_value_x", _BLUE, "-"),
             "Y": ("divergence_value_y", _ORANGE, "-"),
             "Z": ("divergence_value_z", _AQUA, "-"),
             "Total": ("divergence_value", _INK, "-"),
             "Change": ("delta_divergence_value", _MUTED, "--")}
    unknown = [name for name in lines or () if name not in known]
    if unknown:
        raise ValueError(f"These lines do not exist: {unknown}")
    values = {name: history[column] * {"Y": alpha, "Z": beta}.get(name, 1)
              for name, (column, _, _) in known.items() if not lines or name in lines}
    values = {name: v[v > 0] for name, v in values.items() if (v > 0).any()}
    if not lines and list(values) == ["X", "Total", "Change"]:
        del values["X"]  # the total is only X

    def draw(ax, shown):
        for name, v in values.items():
            _, color, style = known[name]
            v = v[shown[v.index]]
            ax.plot(history["iteration"][v.index], v, style, color=color, label=name,
                    linewidth=2)
        ax.set(xlabel="Iteration", ylabel="Divergence", yscale="log")
        ax.xaxis.set_major_locator(MaxNLocator(integer=True))

    ax = _axes(ax)
    if zoom is not None:
        shown = history["iteration"].between(*zoom)
        if not shown.any():
            raise ValueError(f"There are no iterations between {zoom[0]} and {zoom[1]}")
        draw(_axes_below(ax), shown)
        ax.axvspan(*zoom, color=_MUTED, alpha=0.15, linewidth=0)
    draw(ax, history["iteration"].notna())
    ax.legend(frameon=False)
    return ax


def save_convergence(results, folder, scale=False, **options):
    """Write a PDF for each result of the grid search of NMMFlex, with the plot and the
    options of plot_convergence(). With scale, Y and Z are multiplied by the weights of
    each result."""
    for r in models(results):
        if scale:
            options.update(alpha=r.alpha, beta=r.beta)
        ax = plot_convergence(r.running_info, **options)
        ax.set_title(f"alpha = {r.alpha:g}, beta = {r.beta:g}", loc="left")
        name = f"convergence_alpha_{r.alpha:g}_beta_{r.beta:g}.pdf"
        ax.figure.savefig(Path(folder) / name)
        plt.close(ax.figure)


def plot_grid_search(table, value=None, ax=None):
    """Results of a grid search, from grid_search_table(). If only one of the weights
    changes, a line with the divergence and other below with its last change, or only
    the value ("divergence" or "delta"). If both change, a heatmap of the value, that is
    the divergence by default."""
    ax = _axes(ax)
    labels = {"divergence": "Divergence", "delta": "Change"}
    changing = [name for name in ("alpha", "beta") if table[name].nunique() > 1]
    if len(changing) == 2:
        value = value or "divergence"
        grid = table.pivot(index="beta", columns="alpha", values=value)
        image = _heatmap(ax, grid.to_numpy(), [f"{a:g}" for a in grid.columns],
                         [f"{b:g}" for b in grid.index], text="{:.3g}")
        ax.set(xlabel="alpha", ylabel="beta")
        ax.figure.colorbar(image, ax=ax, label=labels.get(value, value), shrink=0.8)
        return ax
    name = changing[0] if changing else "alpha"
    ordered = table.sort_values(name)
    places = {value: ax} if value else {"divergence": ax, "delta": _axes_below(ax)}
    for value, place in places.items():
        place.plot(ordered[name], ordered[value], "o-", color=_BLUE, linewidth=2)
        place.set(xlabel=name, ylabel=labels.get(value, value), yscale="log")
    return ax


def plot_discovery(tree):
    """How discover_tree() found a tree. There is a row for each group that it divided,
    with the clustering of its cell types, their correlations, and the ones of the new
    groups. Returns the figure."""
    nodes, levels = [tree], []
    while nodes:
        node = nodes.pop(0)
        nodes += node.children
        if node.clustering is not None:
            levels.append(node)
    if not levels:
        raise ValueError("This tree was not made by discover_tree()")
    figure, rows = plt.subplots(len(levels), 3, figsize=(15, 4.5 * len(levels)),
                                layout="constrained", squeeze=False)
    for node, axes in zip(levels, rows):
        found = node.clustering
        _dendrogram(node.cell_types, found.merges, len(node.children), _axes(axes[0]))
        plot_correlations(found.reference, axes[1]).set_title("Cell types", loc="left")
        names = [child.name if len(child.cell_types) < 4 else
                 f"{child.cell_types[0]} and {len(child.cell_types) - 1} more"
                 for child in node.children]
        groups = found.groups.set_axis(names, axis=1)
        plot_correlations(groups, axes[2]).set_title("Groups", loc="left")
    return figure


def _dendrogram(names, merges, k, ax):
    leaves = dendrogram(merges, labels=names, ax=ax, color_threshold=0,
                        above_threshold_color=_BLUE, leaf_rotation=90)["leaves"]
    if k is not None:
        heights = np.append(np.sort(merges[:, 2])[::-1], 0)
        cut = heights[k - 2 : k].mean()
        ax.axhline(cut, color=_ORANGE, linestyle="--")
        for group in cluster(range(len(names)), merges, k):
            first = min(leaves.index(leaf) for leaf in group)  # SciPy uses 10 for each
            ax.add_patch(Rectangle((10 * first + 1, 0), 10 * len(group) - 2, cut,
                                   fill=False, edgecolor=_ORANGE))
        ax.set_title(f"Cut in {k} groups", loc="left")
    ax.set_ylabel("Distance")
    return ax


def _axes(ax):
    if ax is None:
        _, ax = plt.subplots(layout="constrained")
    ax.spines[["top", "right"]].set_visible(False)
    return ax


def _axes_below(ax):
    """Divide the place of the axes in two, and return the new ones."""
    places = ax.get_subplotspec().subgridspec(2, 1)
    ax.set_subplotspec(places[0])
    return _axes(ax.figure.add_subplot(places[1]))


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
