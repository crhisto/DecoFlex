"""The answers must be the ones of the R version, see reference_cases/generate.R."""

import numpy as np
import pandas as pd
import pytest
from conftest import FOLDER, TYPES, numbers

import decoflex
from decoflex.tree import cluster, linkage_of

# Names and values of the options that are written in another way in Python.
NAMES = {"use_global_makers": "use_global_markers",
         "percentile_markers.min_corr": "percentile_markers_min_corr",
         "test.use.value": "test"}
CASES = [line.split("\t")[1] for line in (FOLDER / "cases.txt").read_text().splitlines()
         if line.startswith("case\t")]


def value(text):
    if text in ("TRUE", "FALSE"):
        return text == "TRUE"
    try:
        return float(text) if "." in text else int(text)
    except ValueError:
        return text


def options_of(text):
    options = {}
    for option in text.split():
        name, _, content = option.partition("=")
        options[NAMES.get(name, name)] = value(content)
    if "filter_markers" in options:
        options["filter_markers"] = options["filter_markers"].split(",")
    return {"sample": "sample", "logfc_threshold": 1, **options}


@pytest.mark.parametrize("name", CASES)
def test_deconvolution(name, answers, in_tree, bulk):
    case = answers["cases"][name]
    tree = decoflex.parse_tree(case["tree"])
    result = decoflex.deconvolve_tree(
        bulk, in_tree, tree, "type", delta_threshold=1e-12, max_iterations=50000,
        **options_of(case["options"]))

    levels = {}

    def visit(level, node, path):
        levels[path] = level
        for i, child in enumerate(node.children, 1):
            if child.name in level.children:
                visit(level.children[child.name], child, f"{path}.{i}")

    visit(result, tree, "0")
    markers = dict(case["markers"])
    assert set(levels) == set(markers)
    for path, level in levels.items():
        assert level.markers == markers[path].split(), path
        relative = {g: numbers(v) for p, g, v in case["level"] if p == path}
        assert list(level.relative.index) == list(relative)
        np.testing.assert_allclose(level.relative, list(relative.values()), atol=2e-5)
    for path, group, genes in case["group"]:
        assert list(levels[path].markers_by_group[group].index) == genes.split()
    expected = {t: numbers(v) for t, v in case["proportions"]}
    assert len(result.proportions) == len(expected)
    names = {child.name: "+".join(child.cell_types) for child in tree.children}
    found = result.proportions.rename(index=names)
    if name != "just_top":  # R names the groups in another way
        np.testing.assert_allclose(found.loc[list(expected)],
                                   list(expected.values()), atol=2e-5)


@pytest.mark.parametrize("sample", ["sample", "one_sample"])
@pytest.mark.parametrize("kind", ["basis", "basis.mvw"])
def test_reference(sample, kind, answers, in_tree):
    reference = decoflex.build_reference(in_tree, "type", sample, TYPES, kind)
    expected = {g: numbers(v) for s, k, g, v in answers["basis"]
                if (s, k) == (sample, kind)}
    assert list(reference.index) == list(expected)
    np.testing.assert_allclose(reference, list(expected.values()), rtol=1e-9)


def test_own_cell_sizes(answers, in_tree):
    sizes = {name: values for name, values in answers["size"]}
    reference = decoflex.build_reference(
        in_tree, "type", "sample", TYPES,
        cell_sizes=dict(zip(TYPES, numbers(sizes["own_sizes"]))))
    expected = [numbers(v) for s, _, _, v in answers["basis"] if s == "own_sizes"]
    np.testing.assert_allclose(reference, expected, rtol=1e-9)


@pytest.mark.parametrize("test", ["wilcox", "bimod", "t", "negbinom", "poisson", "LR"])
def test_marker_tests(test, answers, in_tree):
    found = decoflex.find_markers(in_tree, "type", TYPES, logfc_threshold=0.25,
                                  p_val_adj=np.inf, test=test)
    for one in ("A1", "C1"):
        expected = {g: numbers(v) for name, t, g, v in answers["test"]
                    if (name, t) == (test, one)}
        assert set(found[one].index) == set(expected)
        table = found[one].loc[list(expected),
                               ["p_val", "log2_fold_change", "p_val_adj"]]
        np.testing.assert_allclose(table, list(expected.values()), rtol=1e-9)


def test_discovery(answers, in_tree):
    for k, tree, correlation in answers["discovery"]:
        found = decoflex.discover_tree(in_tree, "type", "sample", max_k=int(k),
                                       logfc_threshold=1)
        assert str(found) == tree
        assert found.joint_correlation == pytest.approx(float(correlation))


# SciPy does not have ward.D, and calculates centroid and median in another way.
METHODS = {"average": "average", "complete": "complete", "single": "single",
           "mcquitty": "weighted", "ward.D2": "ward"}
DISTANCES = {"euclidean": "euclidean", "maximum": "chebyshev",
             "manhattan": "cityblock", "canberra": "canberra"}


def test_clustering(answers, adata):
    cells = pd.DataFrame(adata.X[:30].toarray().T, columns=adata.obs_names[:30])
    compared = 0
    for distance, method, k, groups in answers["cluster"]:
        if method in METHODS:
            merges = linkage_of(cells, DISTANCES[distance], METHODS[method])
            found = cluster(list(cells.columns), merges, int(k))
            group_of = {cell: i for i, group in enumerate(found, 1) for cell in group}
            assert [group_of[cell] for cell in cells] == list(numbers(groups))
            compared += 1
    assert compared == 40


def test_conditions(answers):
    truth = pd.DataFrame({t: numbers(v) for t, v in answers["mix"]}).T
    found = decoflex.compare_conditions(truth, [0, 1], [2, 3, 4])
    expected = {t: float(v) for t, v in answers["condition"]}
    np.testing.assert_allclose(found.loc[list(expected), "p_val"],
                               list(expected.values()), rtol=1e-9)


def test_pseudo_bulk(answers, adata):
    bulk, truth = decoflex.pseudo_bulk(adata, "type", "sample")
    for gene, values in answers["bulk"]:
        assert list(bulk.loc[gene, ["s1", "s2", "s3"]]) == list(numbers(values))
    for one, values in answers["truth"]:
        np.testing.assert_allclose(truth.loc[one, ["s1", "s2", "s3"]], numbers(values))


def test_metrics(answers):
    truth = pd.DataFrame({t: numbers(v) for t, v in answers["mix"]}).T
    proportions = answers["cases"]["others"]["proportions"]
    estimated = pd.DataFrame({t: numbers(v).round(3) for t, v in proportions}).T
    found = decoflex.evaluate(truth, estimated.loc[TYPES])
    expected = {name: numbers(values) for name, values in answers["metric"]}
    for ours, theirs in (("rmsd", "RMSD"), ("mad", "mAD"), ("pearson", "Pearson")):
        assert found[ours] == pytest.approx(expected[theirs][0])
        np.testing.assert_allclose(found["cell_types"][ours],
                                   expected[f"{theirs}_by_sample"])
