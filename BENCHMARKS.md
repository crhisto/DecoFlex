# Benchmarks

How fast the same deconvolution is in R, Python, Go and Rust, how much memory it needs, and
how close the results are. All the data is simulated.

## Conclusions

- **All versions give the same result**: the same markers, the same discovered tree, and
  proportions that differ by less than 0.000000000002 from the ones of R. The choice is only
  about speed and the language you work in.
- **Python** is 6 to 12 times faster than R, on the same NMMFlex.
- **Go** is 38 to 160 times faster than R, and **Rust** 53 to 160 times.
- **R takes seconds where Go and Rust take tenths of a second**: 15 seconds for one
  deconvolution of the large problem, against 2.6 in Python, 0.25 in Go and 0.19 in Rust.
- **Memory**: R and Python need 1.8 and 1.2 GB for the large problem, Go 0.6 GB and Rust
  0.4 GB.
- **`include_other_branches` is worth its time**: it takes 1.8 to 4.4 times longer, and the
  mean error goes down from 0.014 to 0.002 in the large problem.

![Times faster than R for each problem](benchmarks/results/speedup.png)

## Problems

Counts of cells from three samples, and ten bulk samples with known proportions. The tree has
two levels, with three cell types in each group. 14% of the counts are not zero.

| Problem | Cells | Genes | Cell types |
|---|---:|---:|---:|
| small | 1,000 | 3,000 | 6 |
| medium | 3,000 | 6,000 | 9 |
| large | 8,000 | 10,000 | 12 |

## Speed

Seconds, without the time to read the files; lower is better. It is the median of 3 runs,
except the medium and large problems in R, which ran once.

### Deconvolution that follows the tree

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 1.02 | 4.7 | 15 |
| Python | 0.124 | 0.604 | 2.64 |
| Go, 1 thread | 0.037 | 0.218 | 0.907 |
| Go | 0.017 | 0.072 | 0.254 |
| Rust, 1 thread | 0.029 | 0.164 | 0.637 |
| Rust | 0.015 | 0.062 | 0.190 |

### The same, with the other branches in each reference

This is the option `include_other_branches`.

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 2.22 | 11.9 | 46.6 |
| Python | 0.227 | 1.27 | 5.42 |
| Go, 1 thread | 0.075 | 0.527 | 1.94 |
| Go | 0.045 | 0.316 | 0.909 |
| Rust, 1 thread | 0.056 | 0.361 | 1.26 |
| Rust | 0.034 | 0.226 | 0.600 |

### Discovery of the tree

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 0.962 | 5.32 | 20.4 |
| Python | 0.081 | 0.450 | 1.94 |
| Go, 1 thread | 0.018 | 0.106 | 0.424 |
| Go | 0.009 | 0.040 | 0.129 |
| Rust, 1 thread | 0.014 | 0.082 | 0.276 |
| Rust | 0.010 | 0.048 | 0.127 |

Rows without "1 thread" use every CPU. Most of the time of R goes to the choice of the
markers with the least correlation and to the reference. NMMFlex is only a small part.

## Memory

Largest memory of the whole process in MB, with the files and the three steps.

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 760 | 1,032 | 1,806 |
| Python | 278 | 456 | 1,181 |
| Go, 1 thread | 25 | 149 | 567 |
| Go | 22 | 150 | 581 |
| Rust, 1 thread | 21 | 90 | 365 |
| Rust | 19 | 94 | 365 |

## Results

Mean absolute error of the proportions, which is the same in the four versions.

| Deconvolution | small | medium | large |
|---|---:|---:|---:|
| Tree | 0.019 | 0.015 | 0.014 |
| Tree, with the other branches | 0.005 | 0.003 | 0.002 |

The simulated data follows the assumptions of the method, so the errors with real data can
be larger.

## How to run them

Measured on a laptop with an Intel Core i5-1038NG7 (4 cores, 8 threads), with R 4.2.1,
Seurat 4.3.0.1, presto 1.1.0, Python 3.9.16, NumPy 1.24.3, Go 1.27.4, Rust 1.101 and NMMFlex at the commit
`7852dc6`. The numbers are in [`benchmarks/results/speed.json`](benchmarks/results/speed.json).

With the four versions installed (see the README of each one):

```bash
cd benchmarks
export RETICULATE_PYTHON=$(which python)
python run.py small medium large
python plots.py
```

The large problem takes about 4 minutes.
