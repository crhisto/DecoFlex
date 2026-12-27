"""Write cells.h5ad and cells_lzf.h5ad, with the cells of this folder in all the formats of
AnnData, for the tests of the versions that do not use anndata. Needs anndata.

    python h5ad.py
"""

from pathlib import Path

import anndata
import h5py
import pandas as pd
from scipy.io import mmread

FOLDER = Path(__file__).resolve().parent

counts = mmread(FOLDER / "counts.mtx").tocsr().T.tocsr().astype("float32")
cells = pd.read_csv(FOLDER / "cells.tsv", sep="\t", index_col="cell")
cells["in_tree"] = cells["type"].where(cells["type"] != "X1")  # with missing values
cells["number"] = range(len(cells))
genes = pd.DataFrame(index=(FOLDER / "genes.txt").read_text().split())
data = anndata.AnnData(counts, obs=cells, var=genes)
data.raw = data
data.layers["csc"] = counts.tocsc()
data.layers["dense"] = counts.toarray()
data.write_h5ad(FOLDER / "cells.h5ad", compression="gzip")
data.write_h5ad(FOLDER / "cells_lzf.h5ad", compression="lzf")
with h5py.File(FOLDER / "cells_lzf.h5ad", "a") as file:
    # With more than 64 chunks, their index has two levels, as in the large files.
    chunks = file["layers"].create_dataset("chunks", data=counts.toarray(), chunks=(20, 10), compression="lzf")
    chunks.attrs.update(file["layers/dense"].attrs)
