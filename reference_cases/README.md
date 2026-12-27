# Reference cases

A small simulated dataset and the results of DecoFlexR with it. The tests of the Python,
Go and Rust versions compare their results with these.

| File | Content |
|---|---|
| `counts.mtx`, `genes.txt`, `cells.tsv` | Counts of the cells, names of the genes, and cell type and sample of each cell |
| `bulk.tsv` | Bulk data: genes x samples |
| `cases.txt` | Results of R. The format is described in `generate.R` |

After a change in DecoFlexR that is meant to alter its results, run this in this folder,
with DecoFlexR and NMMFlex installed, and update the other versions:

```bash
Rscript generate.R
```
