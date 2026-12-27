"""Compare the speed, the memory and the results of the four versions of DecoFlex.

    python run.py [small medium large]

The data is simulated. Needs DecoFlexPy installed in this Python, R with DecoFlexR,
and Go and Rust. RETICULATE_PYTHON has to be a Python with NMMFlex for R. Results
are written to results/speed.json, and the simulated data to data/.
"""

import json
import os
import platform
import statistics
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

HERE = Path(__file__).resolve().parent
# Cells, genes and cell types. Every group of the tree has three types.
PROBLEMS = {"small": (1000, 3000, 6), "medium": (3000, 6000, 9),
            "large": (8000, 10000, 12)}
STEPS = ("tree", "others", "discover")


def simulate(name):
    """Cells of three samples and ten bulk samples with known proportions."""
    n_cells, n_genes, n_types = PROBLEMS[name]
    folder = HERE / "data" / name
    folder.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(1)
    types = [f"{'ABCDEF'[i // 3]}{i % 3 + 1}" for i in range(n_types)]
    profiles = np.repeat(np.exp(rng.normal(-2.6, 1.2, (n_genes, 1))), n_types, 1)
    for i in range(n_types):
        own = rng.random(n_genes) < 0.02
        profiles[own, i] += rng.gamma(2, 2, own.sum())
        if i % 3 == 0:
            shared = rng.random(n_genes) < 0.02
            profiles[shared, i:i + 3] += rng.gamma(2, 2, (shared.sum(), 1))

    of_cell = np.append(np.arange(n_types), rng.integers(0, n_types, n_cells - n_types))
    rate = rng.gamma(10, 0.1, n_cells)
    blocks = [sparse.csc_matrix(rng.negative_binomial(3, 3 / (3 + profiles[:, c] * r)))
              for c, r in ((of_cell[i:i + 1000], rate[i:i + 1000])
                           for i in range(0, n_cells, 1000))]
    counts = sparse.hstack(blocks).tocoo()
    with open(folder / "counts.mtx", "w") as file:
        file.write("%%MatrixMarket matrix coordinate integer general\n"
                   f"{n_genes} {n_cells} {counts.nnz}\n")
        pd.DataFrame({"i": counts.row + 1, "j": counts.col + 1, "x": counts.data}
                     ).to_csv(file, sep=" ", header=False, index=False)
    genes = [f"g{i}" for i in range(n_genes)]
    (folder / "genes.txt").write_text("\n".join(genes) + "\n")
    pd.DataFrame({"type": np.array(types)[of_cell],
                  "sample": rng.choice(["s1", "s2", "s3"], n_cells)},
                 index=pd.Index([f"c{i}" for i in range(n_cells)], name="cell")
                 ).to_csv(folder / "cells.tsv", sep="\t")

    samples = [f"b{i}" for i in range(10)]
    truth = pd.DataFrame(rng.dirichlet(np.ones(n_types), 10).T, types, samples)
    bulk = rng.poisson(1000 * profiles @ truth.to_numpy())
    pd.DataFrame(bulk, pd.Index(genes, name="gene"), samples).to_csv(
        folder / "bulk.tsv", sep="\t")
    truth.to_csv(folder / "truth.tsv", sep="\t")
    groups = [f"({','.join(types[i:i + 3])})" for i in range(0, n_types, 3)]
    (folder / "tree.txt").write_text(f"({','.join(groups)})\n")
    return folder, counts.nnz / (n_cells * n_genes)


def versions():
    """Each version with its command, which takes: folder, name, repeats, threads."""
    go, rust = HERE / "data" / "bench_go", HERE.parent / "DecoFlexRust"
    subprocess.run(["go", "build", "-o", go, "./cmd/bench"],
                   cwd=HERE.parent / "DecoFlexGo", check=True)
    subprocess.run(["cargo", "build", "--locked", "--release", "--example", "bench"],
                   cwd=rust, check=True)
    target = Path(os.environ.get("CARGO_TARGET_DIR", rust / "target"))
    rust = target / "release" / "examples" / "bench"
    return {"R": (["Rscript", HERE / "bench_r.R"], 0),
            "Python": ([sys.executable, HERE / "bench_python.py"], 0),
            "Go, 1 thread": ([go], 1), "Go": ([go], 0),
            "Rust, 1 thread": ([rust], 1), "Rust": ([rust], 0)}


def run(command, threads, folder, name, repeats):
    """Seconds of each step, and the maximal memory of the process."""
    file = name.replace(", ", "_").replace(" ", "")
    with open(folder / f"{file}.log", "w") as log:
        process = subprocess.Popen(
            [*map(str, command), str(folder), file, str(repeats), str(threads)],
            stdout=log, stderr=log)
        _, status, usage = os.wait4(process.pid, 0)
    if status:
        sys.exit(f"{name} failed, see {folder / file}.log")
    unit = 1 if platform.system() == "Darwin" else 1024
    out = json.loads((folder / f"{file}.json").read_text())
    out["memory_mb"] = round(usage.ru_maxrss * unit / 1e6)
    for step in STEPS[:2]:
        out[f"{step}_proportions"] = pd.read_csv(folder / f"{file}.{step}.tsv",
                                                 sep="\t", index_col=0)
    return out


def main():
    path = HERE / "results" / "speed.json"
    path.parent.mkdir(exist_ok=True)
    results = json.loads(path.read_text()) if path.exists() else {}
    for problem in sys.argv[1:] or PROBLEMS:
        folder, density = simulate(problem)
        truth = pd.read_csv(folder / "truth.tsv", sep="\t", index_col=0)
        n_cells, n_genes, n_types = PROBLEMS[problem]
        table = results[problem] = {"cells": n_cells, "genes": n_genes,
                                    "cell_types": n_types,
                                    "expressed": round(density, 3), "versions": {}}
        reference = None
        for name, (command, threads) in versions().items():
            # R takes minutes on the larger problems.
            repeats = 1 if name == "R" and problem != "small" else 3
            found = run(command, threads, folder, name, repeats)
            reference = reference or found
            row = table["versions"][name] = {
                "seconds": {s: round(statistics.median(found["seconds"][s]), 4)
                            for s in STEPS},
                "memory_mb": found["memory_mb"],
                "same_tree_as_r": found["discovered"] == reference["discovered"],
                "same_markers_as_r": found["markers"] == reference["markers"]}
            for step in STEPS[:2]:
                proportions = found[f"{step}_proportions"].loc[truth.index]
                expected = reference[f"{step}_proportions"].loc[truth.index]
                row[f"{step}_difference_with_r"] = float(
                    np.abs(proportions - expected).to_numpy().max())
                row[f"{step}_error"] = round(
                    float(np.abs(proportions - truth).to_numpy().mean()), 4)
            print(problem, name, json.dumps(row), flush=True)
            path.write_text(json.dumps(results, indent=1) + "\n")


if __name__ == "__main__":
    main()
