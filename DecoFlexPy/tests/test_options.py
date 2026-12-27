"""What the answers of R do not cover."""

import numpy as np
import pandas as pd
import pytest
from conftest import TYPES
from scipy.stats import mannwhitneyu

import decoflex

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


def test_errors(bulk, in_tree):
    with pytest.raises(ValueError, match="no marker genes"):
        run(bulk, in_tree, logfc_threshold=20)
    with pytest.raises(ValueError, match="reference_type"):
        run(bulk, in_tree, reference_type="mvw")
    with pytest.raises(ValueError, match="ordering_strategy"):
        run(bulk, in_tree, ordering_strategy="p")
    with pytest.raises(ValueError, match="any gene in common"):
        run(bulk.add_prefix("x", axis=0), in_tree)
    with pytest.raises(ValueError, match="percentile_markers"):
        run(bulk, in_tree, use_min_cor_strategy=False, percentile_markers=2)
