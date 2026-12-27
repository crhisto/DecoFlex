use std::collections::{HashMap, HashSet};

use nmmflex::Matrix;

use crate::{error, Result};

/// A matrix with names.
#[derive(Clone, Debug)]
pub struct Table {
    pub rows: Vec<String>,
    pub cols: Vec<String>,
    pub values: Matrix,
}

impl Table {
    /// A table of zeros.
    pub fn new(rows: Vec<String>, cols: Vec<String>) -> Self {
        let values = Matrix::new(rows.len(), cols.len());
        Self { rows, cols, values }
    }

    /// The values of the row with that name.
    pub fn row(&self, name: &str) -> Option<&[f64]> {
        let i = self.rows.iter().position(|r| r == name)?;
        Some(self.values.row(i))
    }

    /// The rows and columns with those names, in that order. `None` is all of
    /// them.
    pub fn select(&self, rows: Option<&[String]>, cols: Option<&[String]>) -> Result<Self> {
        let rows = rows.unwrap_or(&self.rows);
        let cols = cols.unwrap_or(&self.cols);
        let from_rows = find(rows, &self.rows)?;
        let from_cols = find(cols, &self.cols)?;
        let mut out = Self::new(rows.to_vec(), cols.to_vec());
        for (i, &r) in from_rows.iter().enumerate() {
            let from = self.values.row(r);
            for (value, &c) in out.values.row_mut(i).iter_mut().zip(&from_cols) {
                *value = from[c];
            }
        }
        Ok(out)
    }

    pub(crate) fn column(&self, j: usize) -> Vec<f64> {
        (0..self.rows.len()).map(|i| self.values[(i, j)]).collect()
    }

    /// Makes the columns sum to 1. The empty ones are shared equally.
    pub(crate) fn make_proportions(&mut self) {
        for j in 0..self.cols.len() {
            let sum: f64 = self.column(j).iter().sum();
            for i in 0..self.rows.len() {
                self.values[(i, j)] = if sum == 0.0 {
                    1.0 / self.rows.len() as f64
                } else {
                    self.values[(i, j)] / sum
                };
            }
        }
    }
}

fn find(names: &[String], all: &[String]) -> Result<Vec<usize>> {
    let position = positions(all);
    let missing = without(names, all);
    if !missing.is_empty() {
        return error(format!("these names are not in the table: {missing:?}"));
    }
    Ok(names.iter().map(|n| position[n.as_str()]).collect())
}

pub(crate) fn positions(names: &[String]) -> HashMap<&str, usize> {
    names
        .iter()
        .enumerate()
        .map(|(i, n)| (n.as_str(), i))
        .collect()
}

/// The position in `groups` of each value.
pub(crate) fn codes(values: &[String], groups: &[String]) -> Vec<Option<usize>> {
    let position = positions(groups);
    let code = |v: &String| position.get(v.as_str()).copied().filter(|_| !v.is_empty());
    values.iter().map(code).collect()
}

/// The distinct values that are not empty, in the order in which they appear.
pub(crate) fn appearance(values: &[String]) -> Vec<String> {
    let mut seen = HashSet::from([""]);
    let first = values.iter().filter(|v| seen.insert(v));
    first.cloned().collect()
}

pub(crate) fn without(values: &[String], removed: &[String]) -> Vec<String> {
    let removed: HashSet<_> = removed.iter().collect();
    let kept = values.iter().filter(|v| !removed.contains(v));
    kept.cloned().collect()
}

pub(crate) fn sorted(values: &[f64]) -> Vec<f64> {
    let mut out = values.to_vec();
    out.sort_unstable_by(f64::total_cmp);
    out
}

/// Interpolates between the sorted values, as R does by default.
pub(crate) fn quantile(values: &[f64], p: f64) -> f64 {
    let at = p * (values.len() - 1) as f64;
    let low = at as usize;
    let high = (low + 1).min(values.len() - 1);
    values[low] + (at - low as f64) * (values[high] - values[low])
}
