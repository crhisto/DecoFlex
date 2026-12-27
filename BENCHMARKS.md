# Benchmarks

How fast the same deconvolution is in R, Python, Go and Rust, how much memory it needs, and
how close the results are. All the data is simulated.

## Conclusions

- **All versions give the same result**: the same markers, the same discovered tree, and
  proportions that differ by less than 0.000000000002 from the ones of R. The choice is only
  about speed and the language you work in.
- **Python** is 29 to 49 times faster than R, on the same NMMFlex.
- **Go** is 170 to 670 times faster than R, and **Rust** 250 to 830 times.
- **R takes minutes where the others take seconds**: 77 seconds for one deconvolution of the
  large problem, against 2.7 in Python, 0.22 in Go and 0.17 in Rust.
- **Memory**: R and Python need 2.1 and 1.2 GB for the large problem, Go 0.5 to 0.6 GB and
  Rust 0.4 GB.
- **`include_other_branches` is worth its time**: it takes 1.8 to 3.7 times longer, and the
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
| R | 4.34 | 20.8 | 77.3 |
| Python | 0.123 | 0.625 | 2.66 |
| Go, 1 thread | 0.036 | 0.216 | 0.844 |
| Go | 0.020 | 0.093 | 0.218 |
| Rust, 1 thread | 0.030 | 0.162 | 0.645 |
| Rust | 0.015 | 0.064 | 0.167 |

### The same, with the other branches in each reference

This is the option `include_other_branches`.

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 11.0 | 57.1 | 228 |
| Python | 0.225 | 1.29 | 5.26 |
| Go, 1 thread | 0.072 | 0.511 | 1.83 |
| Go | 0.045 | 0.344 | 0.737 |
| Rust, 1 thread | 0.056 | 0.350 | 1.25 |
| Rust | 0.033 | 0.231 | 0.528 |

### Discovery of the tree

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 3.75 | 21.9 | 85.4 |
| Python | 0.081 | 0.457 | 1.92 |
| Go, 1 thread | 0.017 | 0.102 | 0.395 |
| Go | 0.009 | 0.047 | 0.127 |
| Rust, 1 thread | 0.014 | 0.077 | 0.272 |
| Rust | 0.009 | 0.040 | 0.103 |

Rows without "1 thread" use every CPU. Most of the time of R goes to the marker test, which
Seurat does gene by gene, and to the reference. NMMFlex is only a small part.

## Memory

Largest memory of the whole process in MB, with the files and the three steps.

| Version | small | medium | large |
|---|---:|---:|---:|
| R | 869 | 1,055 | 2,067 |
| Python | 277 | 456 | 1,186 |
| Go, 1 thread | 23 | 150 | 472 |
| Go | 27 | 150 | 607 |
| Rust, 1 thread | 21 | 91 | 365 |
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
Seurat 4.3.0.1, Python 3.9.16, NumPy 1.24.3, Go 1.27.4, Rust 1.101 and NMMFlex at the commit
`7852dc6`. The numbers are in [`benchmarks/results/speed.json`](benchmarks/results/speed.json).

With the four versions installed (see the README of each one):

```bash
cd benchmarks
export RETICULATE_PYTHON=$(which python)
python run.py small medium large
python plots.py
```

The large problem takes about 10 minutes, almost all of it in R.
