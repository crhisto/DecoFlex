use std::collections::HashMap;

use crate::cells::{parallel, Cells};
use crate::table::{appearance, codes, quantile, sorted, Table};
use crate::{error, Result};

/// The way of building the profiles of the cell types.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum ReferenceType {
    /// Divides each gene by its maximal variance between cell types before
    /// building the profiles.
    #[default]
    BasisMvw,
    Basis,
}

/// Mean expression profile (genes x cell types) of each cell type, as in SCDC.
/// Without `cell_types`, it uses all of them.
pub fn build_reference(
    cells: &Cells,
    cell_types: Option<&[String]>,
    kind: ReferenceType,
) -> Result<Table> {
    let all = appearance(&cells.types);
    let types = cell_types.unwrap_or(&all);
    reference_of(cells, &cells.types, types, kind, None, 0)
}

/// Like [`build_reference`] with the given sizes of the cells of each type, instead
/// of the mean of their total expression.
pub fn build_reference_with_sizes(
    cells: &Cells,
    cell_types: Option<&[String]>,
    kind: ReferenceType,
    sizes: &HashMap<String, f64>,
) -> Result<Table> {
    let all = appearance(&cells.types);
    let types = cell_types.unwrap_or(&all);
    let own = types.iter().map(|t| match sizes.get(t) {
        Some(&size) if size > 0.0 => Ok(size),
        _ => error(format!("the size of the cells of {t:?} has to be positive")),
    });
    let own = own.collect::<Result<_>>()?;
    reference_of(cells, &cells.types, types, kind, Some(own), 0)
}

pub(crate) fn reference_of(
    cells: &Cells,
    labels: &[String],
    groups: &[String],
    kind: ReferenceType,
    own_sizes: Option<Vec<f64>>,
    threads: usize,
) -> Result<Table> {
    let group = codes(labels, groups);
    // The cells are added by pairs of group and sample.
    let mut samples: Vec<&str> = Vec::new();
    let mut place = vec![None; labels.len()];
    for (i, g) in group.iter().enumerate() {
        if let Some(g) = g {
            let sample = cells.samples[i].as_str();
            let s = samples.iter().position(|&s| s == sample);
            place[i] = Some((*g, s.unwrap_or(samples.len())));
            if s.is_none() {
                samples.push(sample);
            }
        }
    }
    let (n_groups, n_samples) = (groups.len(), samples.len());
    let n_pairs = n_groups * n_samples;
    let pair: Vec<_> = place
        .iter()
        .map(|p| p.map(|(g, s)| g * n_samples + s))
        .collect();
    let mut n_cells = vec![0.0; n_pairs];
    for &p in pair.iter().flatten() {
        n_cells[p] += 1.0;
    }
    for (g, name) in groups.iter().enumerate() {
        if n_cells[g * n_samples..(g + 1) * n_samples]
            .iter()
            .all(|&n| n == 0.0)
        {
            return error(format!("there are no cells of {name:?}"));
        }
    }

    // For each expressed gene: its sums, and its largest variance by sample.
    let parts = parallel(cells.genes.len(), threads, |range| {
        let (mut genes, mut sums, mut largest) = (Vec::new(), Vec::new(), Vec::new());
        let (mut sum, mut squares) = (vec![0.0; n_pairs], vec![0.0; n_pairs]);
        for gene in range {
            sum.fill(0.0);
            squares.fill(0.0);
            for &(cell, value) in cells.gene(gene) {
                if let Some(p) = pair[cell as usize] {
                    sum[p] += value;
                    squares[p] += value * value;
                }
            }
            if !sum.iter().any(|&s| s > 0.0) {
                continue;
            }
            let from = largest.len();
            largest.resize(from + n_samples, 0.0);
            for p in (0..n_pairs).filter(|&p| n_cells[p] > 1.0) {
                let n = n_cells[p];
                let variance = (squares[p] - sum[p] * sum[p] / n) / (n - 1.0);
                // Constant genes can leave a rounding error instead of zero.
                if variance > 1e-12 * squares[p] {
                    let most: &mut f64 = &mut largest[from + p % n_samples];
                    *most = most.max(variance);
                }
            }
            genes.push(gene);
            sums.extend_from_slice(&sum);
        }
        (genes, sums, largest)
    });
    let (mut genes, mut sums, mut largest) = (Vec::new(), Vec::new(), Vec::new());
    for (g, s, l) in parts {
        genes.extend(g);
        sums.extend(s);
        largest.extend(l);
    }

    let total = |sums: &[f64]| {
        let mut totals = vec![0.0; n_pairs];
        for sum in sums.chunks_exact(n_pairs) {
            for (t, s) in totals.iter_mut().zip(sum) {
                *t += s;
            }
        }
        totals
    };
    let mut totals = total(&sums);
    let size: Vec<f64> = (0..n_groups)
        .map(|g| {
            // Mean of the samples that have the group.
            let pairs = (g * n_samples..(g + 1) * n_samples).filter(|&p| n_cells[p] > 0.0);
            let sizes: Vec<f64> = pairs.map(|p| totals[p] / n_cells[p]).collect();
            sizes.iter().sum::<f64>() / sizes.len() as f64
        })
        .collect();
    let size = own_sizes.unwrap_or(size);

    if kind == ReferenceType::BasisMvw {
        for s in 0..n_samples {
            let variances: Vec<f64> = largest.iter().skip(s).step_by(n_samples).copied().collect();
            for (sum, w) in sums
                .chunks_exact_mut(n_pairs)
                .zip(variance_weights(variances))
            {
                for v in sum.iter_mut().skip(s).step_by(n_samples) {
                    *v /= w;
                }
            }
        }
        totals = total(&sums);
    }

    let names = genes.iter().map(|&g| cells.genes[g].clone()).collect();
    let mut out = Table::new(names, groups.to_vec());
    for (i, sum) in sums.chunks_exact(n_pairs).enumerate() {
        for g in 0..n_groups {
            let (mut mean, mut n) = (0.0, 0.0);
            for p in g * n_samples..(g + 1) * n_samples {
                let proportion = sum[p] / totals[p];
                if !proportion.is_nan() {
                    mean += proportion * size[g];
                    n += 1.0;
                }
            }
            if n == 0.0 {
                return error(format!(
                    "the cells of {:?} do not have enough expression to build the reference",
                    groups[g]
                ));
            }
            out.values[(i, g)] = mean / n;
        }
    }
    Ok(out)
}

/// The square root of the variances of a sample, relative to the median gene and
/// limited to the quantiles 0.15 and 0.85.
fn variance_weights(mut variances: Vec<f64>) -> Vec<f64> {
    if variances.is_empty() {
        return variances;
    }
    let ordered = sorted(&variances);
    let middle = match quantile(&ordered, 0.5) {
        0.0 => 1.0,
        m => m,
    };
    let smallest = ordered.iter().copied().find(|&v| v > 0.0).unwrap_or(0.0);
    let low = quantile(&ordered, 0.15).max(smallest);
    let high = quantile(&ordered, 0.85);
    for v in &mut variances {
        // The order matters: low can be larger than high.
        *v = (v.max(low).min(high) / middle).sqrt();
    }
    variances
}

/// Adds up the annotated cells of each sample. Returns the bulk data (genes x
/// samples) and the true proportions (cell types x samples).
pub fn pseudo_bulk(cells: &Cells) -> (Table, Table) {
    let types = appearance(&cells.types);
    let type_of = codes(&cells.types, &types);
    let mut samples: Vec<String> = Vec::new();
    let mut sample_of = vec![None; type_of.len()];
    for i in (0..type_of.len()).filter(|&i| type_of[i].is_some()) {
        let s = samples.iter().position(|s| *s == cells.samples[i]);
        sample_of[i] = Some(s.unwrap_or(samples.len()));
        if s.is_none() {
            samples.push(cells.samples[i].clone());
        }
    }
    let mut bulk = Table::new(cells.genes.clone(), samples.clone());
    for g in 0..cells.genes.len() {
        for &(cell, value) in cells.gene(g) {
            if let Some(s) = sample_of[cell as usize] {
                bulk.values[(g, s)] += value;
            }
        }
    }
    let mut truth = Table::new(types, samples);
    for (t, s) in type_of.iter().zip(&sample_of) {
        if let (Some(t), Some(s)) = (t, s) {
            truth.values[(*t, *s)] += 1.0;
        }
    }
    truth.make_proportions();
    (bulk, truth)
}
