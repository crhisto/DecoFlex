use crate::{Result, Table};

/// Accuracy of the estimated proportions.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Accuracy {
    /// Root mean square error.
    pub rmsd: f64,
    /// Mean absolute error.
    pub mad: f64,
    pub pearson: f64,
}

/// Accuracy of all the values, of each cell type and of each sample, in the order
/// of the estimated table.
#[derive(Clone, Debug, PartialEq)]
pub struct Metrics {
    pub total: Accuracy,
    /// Residual sum of squares.
    pub rss: f64,
    pub cell_types: Vec<Accuracy>,
    pub samples: Vec<Accuracy>,
}

/// Compares two tables of cell types x samples. The truth can have more rows and
/// columns, and another order.
pub fn evaluate(truth: &Table, estimated: &Table) -> Result<Metrics> {
    let truth = truth.select(Some(&estimated.rows), Some(&estimated.cols))?;
    let total = accuracy(truth.values.data(), estimated.values.data());
    let rows = 0..estimated.rows.len();
    let cols = 0..estimated.cols.len();
    Ok(Metrics {
        total,
        rss: total.rmsd * total.rmsd * truth.values.data().len() as f64,
        cell_types: rows
            .map(|i| accuracy(truth.values.row(i), estimated.values.row(i)))
            .collect(),
        samples: cols
            .map(|j| accuracy(&truth.column(j), &estimated.column(j)))
            .collect(),
    })
}

fn accuracy(truth: &[f64], estimated: &[f64]) -> Accuracy {
    let n = truth.len() as f64;
    let errors = || truth.iter().zip(estimated).map(|(t, e)| t - e);
    Accuracy {
        rmsd: (errors().map(|e| e * e).sum::<f64>() / n).sqrt(),
        mad: errors().map(f64::abs).sum::<f64>() / n,
        pearson: pearson(truth, estimated),
    }
}

pub(crate) fn pearson(a: &[f64], b: &[f64]) -> f64 {
    let n = a.len() as f64;
    let mean_a = a.iter().sum::<f64>() / n;
    let mean_b = b.iter().sum::<f64>() / n;
    let (mut aa, mut bb, mut ab) = (0.0, 0.0, 0.0);
    for (x, y) in a.iter().zip(b) {
        let (x, y) = (x - mean_a, y - mean_b);
        aa += x * x;
        bb += y * y;
        ab += x * y;
    }
    ab / (aa * bb).sqrt()
}
