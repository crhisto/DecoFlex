"""Time DecoFlexPy: folder, name, repeats and threads (not used)."""

import json
import sys
import time
from pathlib import Path

import anndata
import decoflex
import pandas as pd
from scipy.io import mmread

folder, name, repeats = Path(sys.argv[1]), sys.argv[2], int(sys.argv[3])
obs = pd.read_csv(folder / "cells.tsv", sep="\t", index_col=0)
genes = (folder / "genes.txt").read_text().split()
cells = anndata.AnnData(mmread(folder / "counts.mtx").T.tocsr().astype(float), obs=obs,
                        var=pd.DataFrame(index=genes))
bulk = pd.read_csv(folder / "bulk.tsv", sep="\t", index_col=0)
tree = (folder / "tree.txt").read_text()
options = {"sample": "sample", "logfc_threshold": 0.5}
seconds, results = {}, {}


def measure(step, work):
    seconds[step] = []
    for _ in range(repeats):
        start = time.perf_counter()
        results[step] = work()
        seconds[step].append(time.perf_counter() - start)


measure("tree", lambda: decoflex.deconvolve_tree(bulk, cells, tree, "type", **options))
measure("others", lambda: decoflex.deconvolve_tree(
    bulk, cells, tree, "type", include_other_branches=True, **options))
measure("discover", lambda: decoflex.discover_tree(cells, "type", **options))
for step in ("tree", "others"):
    results[step].proportions.to_csv(folder / f"{name}.{step}.tsv", sep="\t")
(folder / f"{name}.json").write_text(json.dumps({
    "seconds": seconds, "discovered": str(results["discover"]),
    "markers": results["tree"].markers}))
