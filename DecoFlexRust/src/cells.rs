use std::ops::Range;

use nmmflex::Matrix;

use crate::table::positions;
use crate::{error, Result};

/// The counts of the single cells.
#[derive(Clone, Debug, PartialEq)]
pub struct Cells {
    pub(crate) genes: Vec<String>,
    pub(crate) types: Vec<String>,
    pub(crate) samples: Vec<String>,
    // The counts of gene g that are not zero are the entries start[g]..start[g + 1].
    start: Vec<usize>,
    entries: Vec<(u32, f64)>, // cell and value
}

impl Cells {
    /// From a matrix of genes x cells. An empty type marks a cell without
    /// annotation. Without samples, all the cells are from the same one.
    pub fn new(
        genes: Vec<String>,
        types: Vec<String>,
        samples: Option<Vec<String>>,
        counts: &Matrix,
    ) -> Result<Self> {
        let (n_genes, n_cells) = (counts.rows(), counts.cols());
        if n_genes != genes.len() || n_cells != types.len() {
            return error(format!(
                "the counts are {n_genes} x {n_cells}, but there are {} genes and {} types",
                genes.len(),
                types.len()
            ));
        }
        let entries = (0..n_genes)
            .flat_map(|g| (0..n_cells).map(move |c| (g as u32, c as u32, counts[(g, c)])));
        Self::from_entries(genes, types, samples, entries.collect())
    }

    /// From the entries (gene, cell, value), in any order.
    pub fn from_entries(
        genes: Vec<String>,
        types: Vec<String>,
        samples: Option<Vec<String>>,
        mut entries: Vec<(u32, u32, f64)>,
    ) -> Result<Self> {
        let samples = samples.unwrap_or_else(|| vec![String::new(); types.len()]);
        if samples.len() != types.len() {
            return error(format!(
                "there are {} samples for {} cells",
                samples.len(),
                types.len()
            ));
        }
        if positions(&genes).len() != genes.len() {
            return error("there are repeated gene names".into());
        }
        entries.retain(|e| e.2 != 0.0);
        let mut start = vec![0; genes.len() + 1];
        for &(gene, cell, _) in &entries {
            if gene as usize >= genes.len() || cell as usize >= types.len() {
                return error(format!("the gene {gene} or the cell {cell} does not exist"));
            }
            start[gene as usize + 1] += 1;
        }
        for g in 0..genes.len() {
            start[g + 1] += start[g];
        }
        let mut next = start.clone();
        let mut ordered = vec![(0, 0.0); entries.len()];
        for (gene, cell, value) in entries {
            ordered[next[gene as usize]] = (cell, value);
            next[gene as usize] += 1;
        }
        Ok(Self {
            genes,
            types,
            samples,
            start,
            entries: ordered,
        })
    }

    pub(crate) fn gene(&self, g: usize) -> &[(u32, f64)] {
        &self.entries[self.start[g]..self.start[g + 1]]
    }

    /// Keeps those genes, in that order.
    pub(crate) fn with_genes(&self, genes: &[String]) -> Self {
        let position = positions(&self.genes);
        let (mut start, mut entries) = (vec![0], Vec::new());
        for name in genes {
            entries.extend_from_slice(self.gene(position[name.as_str()]));
            start.push(entries.len());
        }
        Self {
            genes: genes.to_vec(),
            types: self.types.clone(),
            samples: self.samples.clone(),
            start,
            entries,
        }
    }
}

/// Splits 0..n among the threads and returns their results in order. 0 threads
/// is every CPU.
pub(crate) fn parallel<T: Send>(
    n: usize,
    threads: usize,
    work: impl Fn(Range<usize>) -> T + Sync,
) -> Vec<T> {
    let threads = match threads {
        0 => std::thread::available_parallelism().map_or(1, usize::from),
        t => t,
    };
    let size = n.div_ceil(threads).max(1);
    let work = &work;
    std::thread::scope(|scope| {
        let running: Vec<_> = (0..n)
            .step_by(size)
            .map(|from| scope.spawn(move || work(from..(from + size).min(n))))
            .collect();
        let results = running.into_iter().map(|r| r.join());
        results.map(|r| r.expect("a thread failed")).collect()
    })
}
