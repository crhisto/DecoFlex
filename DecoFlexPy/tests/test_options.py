"""What the answers of R do not cover."""

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
from conftest import TYPES
from NMMFlex.grid_search import grid_search
from scipy.stats import mannwhitneyu

import decoflex
from decoflex import plots

TREE = "((A1,A2,A3),(B1,B2),C1)"


def run(bulk, adata, tree=TREE, **options):
    return decoflex.deconvolve_tree(bulk, adata, tree, "type", "sample",
                                    **{"logfc_threshold": 1, **options})


def test_proportions_sum_to_one(bulk, in_tree):
    result = run(bulk, in_tree)
    np.testing.assert_allclose(result.proportions.sum(), 1)
    assert sorted(result.proportions.index) == TYPES
    assert list(result.proportions.columns) == list(bulk.columns)


@pytest.mark.parametrize("others", [False, True])
def test_empty_sample(others, bulk, in_tree):
    empty = bulk.assign(bulk2=0)
    found = run(empty, in_tree, include_other_branches=others).proportions
    expected = run(bulk, in_tree, include_other_branches=others).proportions
    assert found["bulk2"].isna().all()
    np.testing.assert_allclose(found.drop(columns="bulk2"),
                               expected.drop(columns="bulk2"), atol=1e-4)


def test_parse_tree():
    tree = decoflex.parse_tree(" ((T cell, NK-cell), ((B1,B2),B3) ,C1);")
    assert str(tree) == "((T cell,NK-cell),((B1,B2),B3),C1)"
    assert tree.children[0].cell_types == ["T cell", "NK-cell"]
    assert tree.children[0].children == []
    for bad in ("((A,B),C", "(A,B))", "(A,,B)", "", "(A)(B)"):
        with pytest.raises(ValueError, match="not well written"):
            decoflex.parse_tree(bad)


@pytest.mark.parametrize("tree, message", [
    ("((A1,A2),(B1,X9))", "not in the data"),
    ("((A1,A2),(A1,B1))", "repeated"),
    (decoflex.Node(["A1", "A2", "B1"], [decoflex.Node(["A1", "A2"])]), "children"),
    (decoflex.Node(["A1", "B1"], parameters={"logfc": 1}), "do not exist"),
])
def test_wrong_trees(tree, message, bulk, in_tree):
    with pytest.raises(ValueError, match=message):
        run(bulk, in_tree, tree)


def test_node_parameters_are_inherited(bulk, in_tree):
    markers = ["g1", "g8", "g15", "g22", "g29"]
    tree = decoflex.parse_tree(TREE)
    tree.children[0].parameters = {"markers": markers}
    tree.children[1].parameters = {"minimum_markers": 1, "min_delta_cor_threshold": 1}
    result = run(bulk, in_tree, tree)
    assert result.children["A1+A2+A3"].markers == markers
    assert len(result.children["B1+B2"].markers) == 2


def test_group_that_is_not_divided(bulk, in_tree):
    tree = decoflex.parse_tree(TREE)
    tree.children[1].deconvolute = False
    result = run(bulk, in_tree, tree)
    assert list(result.children) == ["A1+A2+A3"]
    assert set(result.proportions.index) == {"A1+A2+A3", "B1+B2", "C1"}


def test_simulation_with_a_type_out_of_the_tree(adata):
    result, bulk, truth = decoflex.simulate(adata, TREE, "type", "sample",
                                            logfc_threshold=1)
    assert bulk.to_numpy().sum() == adata.X.sum()
    assert "X1" in truth.index and "X1" not in result.proportions.index
    assert result.metrics["rmsd"] < 0.15
    assert set(result.metrics["samples"].index) == {"s1", "s2", "s3"}


def test_wilcoxon_against_scipy(in_tree):
    found = decoflex.find_markers(in_tree, "type", TYPES, logfc_threshold=0.25,
                                  p_val_adj=np.inf)["A2"]
    x = pd.DataFrame(in_tree.X.toarray(), columns=in_tree.var_names)
    inside = (in_tree.obs["type"] == "A2").to_numpy()
    for gene in found.index[:20]:
        p = mannwhitneyu(x.loc[inside, gene], x.loc[~inside, gene],
                         method="asymptotic").pvalue
        assert found.loc[gene, "p_val"] == pytest.approx(p, rel=1e-9)


def test_genes_without_p_value(in_tree):
    # bimod does not have it if all the values that are not zero are the same.
    data = in_tree.copy()
    data.X = data.X.toarray()
    data.X[:, 0] = data.obs["type"] == "A1"
    options = {"logfc_threshold": 0.5, "test": "bimod"}
    found = decoflex.find_markers(data, "type", TYPES, **options)["A1"]
    assert "g1" not in found.index
    found = decoflex.find_markers(data, "type", TYPES, **options,
                                  marker_strategy="convert_inf_to_zero")["A1"]
    assert found.loc["g1", "p_val"] == 0


def test_plots(bulk, in_tree):
    reference = decoflex.build_reference(in_tree, "type", "sample", TYPES)
    axes = plots.plot_dendrogram(reference, k=3)
    assert sorted(t.get_text() for t in axes.get_xticklabels()) == TYPES
    assert sum(box.get_width() + 2 for box in axes.patches) == 10 * len(TYPES)
    assert len(axes.patches) == 3
    axes = plots.plot_correlations(reference)
    names = [t.get_text() for t in axes.get_xticklabels()]
    assert sorted(names) == TYPES
    assert [t.get_text() for t in axes.get_yticklabels()] == names
    correlation = reference[names].corr().to_numpy().ravel()
    assert [t.get_text() for t in axes.texts] == [f"{v:.2f}" for v in correlation]
    assert len(axes.get_lines()) == 2 * (len(TYPES) - 1)  # the trees at the sides
    axes = plots.plot_correlations(pd.DataFrame({"A": [1, 2, 4], "B": [1, 2, 4]}))
    assert np.isfinite([line.get_xydata() for line in axes.get_lines()]).all()
    level = run(bulk, in_tree)
    axes = plots.plot_convergence(level.history)
    assert [line.get_label() for line in axes.get_lines()] == ["Total", "Change"]
    assert len(axes.get_lines()[0].get_xdata()) == len(level.history)


HISTORY = pd.DataFrame({
    "iteration": [1, 2, 3, 4], "divergence_value_x": [9, 7, 6, 5],
    "divergence_value_y": [4, 3, 2, 1], "divergence_value_z": [8, 6, 4, 2],
    "divergence_value": [15, 11.5, 9, 6.5],
    "delta_divergence_value": [14, 3.5, 2.5, 2.5]})


def test_convergence_options():
    def lines(axes):
        return {line.get_label(): list(line.get_ydata()) for line in axes.get_lines()}

    axes = plots.plot_convergence(HISTORY, alpha=0.5, beta=0)
    assert list(lines(axes)) == ["X", "Y", "Total", "Change"]
    assert lines(axes)["Y"] == [2, 1.5, 1, 0.5]
    axes = plots.plot_convergence(HISTORY, lines=["X", "Z"], zoom=(2, 3))
    whole, zoom = axes.figure.axes
    assert lines(whole) == {"X": [9, 7, 6, 5], "Z": [8, 6, 4, 2]}
    assert lines(zoom) == {"X": [7, 6], "Z": [6, 4]}
    with pytest.raises(ValueError, match="do not exist"):
        plots.plot_convergence(HISTORY, lines=["W"])
    with pytest.raises(ValueError, match="between 7 and 9"):
        plots.plot_convergence(HISTORY, zoom=(7, 9))


def test_discovery_plots(in_tree):
    tree = decoflex.discover_tree(in_tree, "type", "sample", logfc_threshold=1)
    figure = plots.plot_discovery(tree)
    assert str(tree) == "(((B2,C1),(B1,A1)),(A2,A3))"
    assert len(figure.axes) == 2 * 5  # three plots, and the colors of two of them
    assert figure.axes[0].get_title("left") == "Cut in 2 groups"
    names = [t.get_text() for t in figure.axes[2].get_xticklabels()]
    assert sorted(names) == ["A2+A3", "B2 and 3 more"]
    with pytest.raises(ValueError, match="discover_tree"):
        plots.plot_discovery(decoflex.parse_tree("(A,B)"))


def test_grid_search_of_nmmflex(bulk, in_tree, tmp_path):
    reference = decoflex.build_reference(in_tree, "type", "sample", TYPES)
    genes = bulk.index.intersection(reference.index)
    x, w = bulk.loc[genes], reference.loc[genes]
    results = grid_search().grid_search_parallelized_alpha_beta(
        x, x, w, k=len(TYPES), alpha_list=[0, 0.5], beta_list=[1], max_iterations=20,
        threads=1)
    table = decoflex.grid_search_table(results)
    assert list(table["alpha"]) == [0, 0.5]
    assert list(table["beta"]) == [1, 1]
    last = [r.get().running_info["divergence_value"].iloc[-1] for r in results]
    assert list(table["divergence"]) == last
    plots.save_convergence(results, tmp_path, scale=True, zoom=(5, 10))
    assert sorted(path.name for path in tmp_path.iterdir()) == [
        "convergence_alpha_0.5_beta_1.pdf", "convergence_alpha_0_beta_1.pdf"]


def test_grid_search():
    def result(alpha, beta):
        return SimpleNamespace(alpha=alpha, beta=beta, divergence_value=1 + alpha,
                               delta_divergence_value=0.1)

    table = decoflex.grid_search_table([result(a, b) for a in (0, 1) for b in (0, 2)])
    assert list(table["divergence"]) == [1, 1, 2, 2]
    axes = plots.plot_grid_search(table)
    assert [t.get_text() for t in axes.texts] == ["1", "2", "1", "2"]
    axes = plots.plot_grid_search(table, "delta")
    assert {t.get_text() for t in axes.texts} == {"0.1"}
    axes = plots.plot_grid_search(table[table["beta"] == 0])
    assert axes.get_xlabel() == "alpha"
    assert [a.get_ylabel() for a in axes.figure.axes] == ["Divergence", "Change"]
    assert list(axes.figure.axes[1].get_lines()[0].get_ydata()) == [0.1, 0.1]
    axes = plots.plot_grid_search(table[table["alpha"] == 1], "divergence")
    assert len(axes.figure.axes) == 1



def test_errors(bulk, in_tree):
    with pytest.raises(ValueError, match="no marker genes"):
        run(bulk, in_tree, logfc_threshold=20)
    with pytest.raises(ValueError, match="reference_type"):
        run(bulk, in_tree, reference_type="mvw")
    with pytest.raises(ValueError, match="ordering_strategy"):
        run(bulk, in_tree, ordering_strategy="p")
    with pytest.raises(ValueError, match="test must be"):
        run(bulk, in_tree, test="roc")
    with pytest.raises(ValueError, match="marker_strategy"):
        run(bulk, in_tree, marker_strategy="keep_default_values")
    with pytest.raises(ValueError, match="cell_sizes"):
        decoflex.build_reference(in_tree, "type", cell_sizes={"A1": 1})
    with pytest.raises(ValueError, match="any gene in common"):
        run(bulk.add_prefix("x", axis=0), in_tree)
    with pytest.raises(ValueError, match="percentile_markers"):
        run(bulk, in_tree, use_min_cor_strategy=False, percentile_markers=2)
