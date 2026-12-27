import os
from collections import defaultdict
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pytest
from scipy.io import mmread

os.environ["MPLBACKEND"] = "Agg"  # the plots are not shown

FOLDER = Path(__file__).parents[2] / "reference_cases"
TYPES = ["A1", "A2", "A3", "B1", "B2", "C1"]


def numbers(text):
    return np.array(text.split(), dtype=float)


@pytest.fixture(scope="session")
def adata():
    """All the cells, with the type X1 that is not in the trees."""
    obs = pd.read_csv(FOLDER / "cells.tsv", sep="\t", index_col="cell")
    obs["one_sample"] = "all"
    genes = (FOLDER / "genes.txt").read_text().split()
    counts = mmread(FOLDER / "counts.mtx").tocsr().T.tocsr().astype(float)
    return anndata.AnnData(counts, obs=obs, var=pd.DataFrame(index=genes))


@pytest.fixture(scope="session")
def in_tree(adata):
    return adata[adata.obs["type"].isin(TYPES)]


@pytest.fixture(scope="session")
def bulk():
    return pd.read_csv(FOLDER / "bulk.tsv", sep="\t", index_col="gene")


@pytest.fixture(scope="session")
def answers():
    """The records of cases.txt by kind, and the ones of each case."""
    records, cases, current = defaultdict(list), {}, None
    for line in (FOLDER / "cases.txt").read_text().splitlines():
        kind, *fields = line.split("\t")
        if kind == "case":
            current = cases[fields[0]] = defaultdict(list)
            current["tree"], current["options"] = fields[1:]
        elif kind in ("group", "markers", "level", "proportions"):
            current[kind].append(fields)
        else:
            records[kind].append(fields)
    records["cases"] = cases
    return records
