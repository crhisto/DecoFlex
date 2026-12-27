use std::collections::HashSet;

use crate::cells::{parallel, Cells};
use crate::p_values::{sample_of_r, GeneValues};
use crate::table::{appearance, codes, quantile, sorted, Table};
use crate::{error, Error, Options, Result, Test};

/// R returns 0 for the tails of the normal distribution beyond this value, which
/// decides the order of the genes with the smallest p-values.
const R_TAIL_LIMIT: f64 = 37.5193;

/// A gene with a higher expression in a group than in the rest.
#[derive(Clone, Debug, PartialEq)]
pub struct Marker {
    pub gene: String,
    pub p_value: f64,
    /// Bonferroni, with all the genes of the data.
    pub p_value_adj: f64,
    pub log2_fold_change: f64,
    /// Proportion of the cells of the group that express it.
    pub pct_1: f64,
    /// Proportion of the other cells that express it.
    pub pct_2: f64,
}

/// The markers of a group, in order.
#[derive(Clone, Debug, PartialEq)]
pub struct GroupMarkers {
    pub group: String,
    pub markers: Vec<Marker>,
}

impl GroupMarkers {
    fn remove(&mut self, genes: &HashSet<String>) {
        self.markers.retain(|m| !genes.contains(&m.gene));
    }
}

/// What to do in two special cases, with its name in R.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum MarkerStrategy {
    /// `convert_inf_to_zero`: takes as zero the p-values that can not be calculated.
    ConvertInfToZero,
    /// `threshold_cut`: tests a sample of the cells of the groups that have 70% of
    /// them or more. It is the same sample as in R.
    ThresholdCut,
}

impl std::str::FromStr for MarkerStrategy {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self> {
        Ok(match name {
            "convert_inf_to_zero" => Self::ConvertInfToZero,
            "threshold_cut" => Self::ThresholdCut,
            _ => return error(format!("the marker strategy {name:?} does not exist")),
        })
    }
}

/// Part of the cells that a group must have to be sampled, and that is left of it.
const BIG_GROUP: f64 = 0.7;

/// Compares each cell type with the rest using the tests of Seurat with the same
/// filters: the gene has to be in 10% of the cells of one of the sides.
/// The values are used as they are, without normalization. Without `cell_types`,
/// it uses all of them.
pub fn find_markers(
    cells: &Cells,
    cell_types: Option<&[String]>,
    options: &Options,
) -> Vec<GroupMarkers> {
    let all = appearance(&cells.types);
    markers_of(cells, &cells.types, cell_types.unwrap_or(&all), options)
}

fn markers_of(
    cells: &Cells,
    labels: &[String],
    groups: &[String],
    options: &Options,
) -> Vec<GroupMarkers> {
    let group = codes(labels, groups);
    let n_groups = groups.len();
    let mut size = vec![0.0; n_groups];
    for &g in group.iter().flatten() {
        size[g] += 1.0;
    }
    let total: f64 = size.iter().sum();
    let n_genes = cells.genes.len() as f64;
    let sampled = sample_big_group(&group, &size, total, options);

    let parts = parallel(cells.genes.len(), options.threads, |range| {
        let mut found = vec![Vec::new(); n_groups];
        let (mut sums, mut present) = (vec![0.0; n_groups], vec![0.0; n_groups]);
        let mut values: Vec<(f64, usize)> = Vec::new();
        let mut fewer = Vec::new(); // without the cells left out of the big group
        for gene in range {
            sums.fill(0.0);
            present.fill(0.0);
            values.clear();
            fewer.clear();
            for &(cell, value) in cells.gene(gene) {
                if let Some(g) = group[cell as usize] {
                    values.push((value, g));
                    if sampled.as_ref().is_some_and(|s| !s.left_out[cell as usize]) {
                        fewer.push((value, g));
                    }
                    sums[g] += value;
                    if value > 0.0 {
                        present[g] += 1.0;
                    }
                }
            }
            let sum: f64 = values.iter().map(|v| v.0).sum();
            let expressed: f64 = present.iter().sum();
            let mut ranks = None;
            for g in 0..n_groups {
                let rest = total - size[g];
                if size[g] < 3.0 || rest < 3.0 {
                    continue;
                }
                let log2_fold_change =
                    (sums[g] / size[g] + 1.0).log2() - ((sum - sums[g]) / rest + 1.0).log2();
                let pct_1 = round3(present[g] / size[g]);
                let pct_2 = round3((expressed - present[g]) / rest);
                if pct_1.max(pct_2) < 0.1
                    || log2_fold_change <= 0.0
                    || log2_fold_change < options.logfc_threshold
                {
                    continue;
                }
                let own = sampled.as_ref().filter(|s| s.group == g);
                let used = if own.is_some() {
                    &mut fewer
                } else {
                    &mut values
                };
                let inside = own.map_or(size[g], |s| s.size);
                let p_value = match options.test {
                    Test::Wilcoxon if own.is_some() => {
                        Some(Ranking::new(used, n_groups, inside + rest).p_value(g, inside, rest))
                    }
                    Test::Wilcoxon => {
                        let ranks =
                            ranks.get_or_insert_with(|| Ranking::new(used, n_groups, total));
                        Some(ranks.p_value(g, inside, rest))
                    }
                    test => GeneValues::new(used, g, inside, rest).p_value(test),
                };
                let Some(mut p_value) = p_value else {
                    continue;
                };
                if p_value.is_nan() {
                    if options.marker_strategy != Some(MarkerStrategy::ConvertInfToZero) {
                        continue;
                    }
                    p_value = 0.0;
                }
                let p_value_adj = (p_value * n_genes).min(1.0);
                if p_value_adj < options.p_value_adj {
                    found[g].push(Marker {
                        gene: cells.genes[gene].clone(),
                        p_value,
                        p_value_adj,
                        log2_fold_change,
                        pct_1,
                        pct_2,
                    });
                }
            }
        }
        found
    });

    let mut out: Vec<_> = groups
        .iter()
        .map(|g| GroupMarkers {
            group: g.clone(),
            markers: Vec::new(),
        })
        .collect();
    for part in parts {
        for (group, markers) in out.iter_mut().zip(part) {
            group.markers.extend(markers);
        }
    }
    for group in &mut out {
        group.markers.sort_by(|a, b| {
            let p = a.p_value_adj.total_cmp(&b.p_value_adj);
            let change = b.log2_fold_change.total_cmp(&a.log2_fold_change);
            let both = if options.fold_change_first {
                change.then(p)
            } else {
                p.then(change)
            };
            both.then(a.p_value.total_cmp(&b.p_value))
        });
    }
    out
}

/// A group with most of the cells, of which some are left out.
struct Sampled {
    group: usize,
    size: f64,
    left_out: Vec<bool>,
}

fn sample_big_group(
    group: &[Option<usize>],
    size: &[f64],
    total: f64,
    options: &Options,
) -> Option<Sampled> {
    if options.marker_strategy != Some(MarkerStrategy::ThresholdCut) {
        return None;
    }
    let limit = (total * BIG_GROUP).floor();
    let big = size
        .iter()
        .position(|&n| n / total >= BIG_GROUP && n > limit)?;
    let mut left_out: Vec<_> = group.iter().map(|g| *g == Some(big)).collect();
    let cells: Vec<_> = (0..group.len()).filter(|&i| left_out[i]).collect();
    for i in sample_of_r(cells.len(), limit as usize) {
        left_out[cells[i]] = false;
    }
    Some(Sampled {
        group: big,
        size: limit,
        left_out,
    })
}

fn round3(value: f64) -> f64 {
    (value * 1000.0).round_ties_even() / 1000.0
}

/// What the rank sum test of a gene needs from its values.
struct Ranking {
    sums: Vec<f64>,  // of the ranks of the values that are not zero
    count: Vec<f64>, // of them
    zero: f64,       // rank of the zeros
    tied: f64,
    total: f64,
}

impl Ranking {
    /// The zeros, which are not in `values`, have all the same rank.
    fn new(values: &mut [(f64, usize)], n_groups: usize, total: f64) -> Self {
        values.sort_unstable_by(|a, b| a.0.total_cmp(&b.0));
        let zeros = total - values.len() as f64;
        let mut out = Self {
            sums: vec![0.0; n_groups],
            count: vec![0.0; n_groups],
            zero: 0.0,
            tied: zeros * (zeros + 1.0) * (zeros - 1.0),
            total,
        };
        let (mut before, mut negative) = (0.0, 0.0);
        for same in values.chunk_by(|a, b| a.0 == b.0) {
            let ties = same.len() as f64;
            let positive = same[0].0 > 0.0;
            if !positive {
                negative += ties;
            }
            out.tied += ties * (ties + 1.0) * (ties - 1.0);
            let first = if positive { before + zeros } else { before };
            for &(_, g) in same {
                out.sums[g] += first + (ties + 1.0) / 2.0;
                out.count[g] += 1.0;
            }
            before += ties;
        }
        out.zero = negative + (zeros + 1.0) / 2.0;
        out
    }

    /// Two-sided, with ties and continuity corrections.
    fn p_value(&self, group: usize, size: f64, rest: f64) -> f64 {
        let n = self.total;
        let sum = self.sums[group] + (size - self.count[group]) * self.zero;
        let u = size * rest + size * (size + 1.0) / 2.0 - sum;
        let ties = 1.0 - self.tied / (n * (n + 1.0) * (n - 1.0));
        let sd = (size * rest * (n + 1.0) / 12.0 * ties).sqrt();
        let half = size * rest / 2.0;
        let smallest = tail(-(u + 0.5 - half) / sd).min(tail((u - 0.5 - half) / sd));
        (2.0 * smallest).min(1.0)
    }
}

/// Probability of a normal value over z.
pub(crate) fn tail(z: f64) -> f64 {
    if z >= R_TAIL_LIMIT {
        return 0.0;
    }
    if z < -2.5 {
        return 1.0 - tail(-z);
    }
    let density = (-z * z / 2.0).exp() / (2.0 * std::f64::consts::PI).sqrt();
    if z < 2.5 {
        // Power series of the integral from 0 to z.
        let (mut sum, mut term, mut n) = (z, z, 1.0);
        while term.abs() > 1e-17 * sum.abs() {
            n += 2.0;
            term *= z * z / n;
            sum += term;
        }
        return 0.5 - density * sum;
    }
    // Continued fraction of Laplace.
    let fraction = (1..=200).rev().fold(z, |f, n| z + n as f64 / f);
    density / fraction
}

/// Minimum correlation strategy. It adds one marker of each group at a time, and
/// keeps them up to the last one that lowers the mean correlation between the
/// groups of the reference by `min_delta_cor_threshold` or more. The first
/// `minimum_markers` of each group are always used. With `percentile_min_corr`,
/// it keeps them up to the last one with a correlation inside that percentile.
pub fn select_markers(
    groups: &[GroupMarkers],
    reference: &Table,
    options: &Options,
) -> Result<Vec<String>> {
    let most = groups.iter().map(|g| g.markers.len()).max().unwrap_or(0);
    let (mut genes, mut turns) = (Vec::new(), Vec::new());
    for turn in 0..most {
        for marker in groups.iter().filter_map(|g| g.markers.get(turn)) {
            genes.push(marker.gene.clone());
            turns.push(turn);
        }
    }
    if genes.is_empty() {
        return Ok(genes);
    }
    let mut correlation = joint_correlations(&reference.select(Some(&genes), None)?);
    let minimum = options.minimum_markers;
    let mut optimum = turns.iter().filter(|&&turn| turn < minimum).count();
    let mut smallest = 1.0;
    for i in (0..turns.len()).filter(|&i| turns[i] >= minimum) {
        correlation[i] = correlation[i].abs();
        let gain = smallest - correlation[i];
        if gain > 0.0 && gain >= options.min_delta_cor_threshold {
            smallest = correlation[i];
            optimum = i + 1;
        }
    }
    if let Some(p) = options.percentile_min_corr {
        check_percentile("percentile_min_corr", p)?;
        let mut known = sorted(&correlation);
        known.retain(|v| !v.is_nan());
        let limit = quantile(&known, p);
        let last = correlation.iter().rposition(|&v| v <= limit);
        optimum = last.map_or(optimum, |i| i + 1);
    }
    Ok(appearance(&genes[..optimum]))
}

fn check_percentile(name: &str, value: f64) -> Result<()> {
    if value > 0.0 && value <= 1.0 {
        return Ok(());
    }
    error(format!("{name} must be in (0, 1], not {value}"))
}

/// Mean correlation between the columns for the first 1, 2, ... rows.
fn joint_correlations(table: &Table) -> Vec<f64> {
    let (n, k) = (table.rows.len(), table.cols.len());
    // Removing the mean keeps the precision of the sums.
    let mean: Vec<f64> = (0..k)
        .map(|j| table.column(j).iter().sum::<f64>() / n as f64)
        .collect();
    let (mut sums, mut products) = (vec![0.0; k], vec![0.0; k * k]);
    let mut deviation = vec![0.0; k];
    let mut out = vec![0.0; n];
    for (i, joint) in out.iter_mut().enumerate() {
        let row = table.values.row(i);
        for a in 0..k {
            sums[a] += row[a] - mean[a];
            for b in 0..=a {
                products[a * k + b] += (row[a] - mean[a]) * (row[b] - mean[b]);
            }
        }
        if i == 0 {
            continue;
        }
        let rows = (i + 1) as f64;
        for a in 0..k {
            let square = products[a * k + a];
            let variance = square - sums[a] * sums[a] / rows;
            deviation[a] = if variance <= 1e-12 * square {
                f64::NAN
            } else {
                variance.sqrt()
            };
            for b in 0..a {
                let covariance = products[a * k + b] - sums[a] * sums[b] / rows;
                *joint += covariance / (deviation[a] * deviation[b]);
            }
        }
        *joint *= 2.0 / (k * k - k) as f64;
    }
    out
}

pub(crate) fn joint_correlation(table: &Table) -> f64 {
    joint_correlations(table).last().copied().unwrap_or(0.0)
}

/// The final markers of a level and the ones of each group. `shared` has the ones
/// to remove, and `global` the ones that the level uses instead of its own, if
/// they have all its groups.
pub(crate) fn level_markers(
    cells: &Cells,
    labels: &[String],
    reference: &Table,
    options: &Options,
    shared: &HashSet<String>,
    global: &[GroupMarkers],
) -> Result<(Vec<String>, Vec<GroupMarkers>)> {
    let groups = &reference.cols;
    let mut tables = markers_of(cells, labels, groups, options);
    tables.retain(|t| !t.markers.is_empty());
    if tables.is_empty() {
        return error(format!(
            "there are no marker genes for the groups {groups:?}. Consider a smaller \
             logfc_threshold. The current value is {}",
            options.logfc_threshold
        ));
    }
    let mut removed: HashSet<_> = options.filter_markers.iter().cloned().collect();
    let mut seen = HashSet::new();
    for table in &mut tables {
        table.remove(shared);
        for marker in &table.markers {
            if !seen.insert(marker.gene.clone()) && options.delete_shared_internal_markers {
                removed.insert(marker.gene.clone());
            }
        }
    }
    for table in &mut tables {
        table.remove(&removed);
    }

    let total = if options.all_markers {
        let mut total = Vec::new();
        for table in tables.iter().filter(|t| !t.markers.is_empty()) {
            let mut limit = f64::NEG_INFINITY;
            if let Some(p) = options.percentile_markers {
                check_percentile("percentile_markers", p)?;
                let changes: Vec<_> = table.markers.iter().map(|m| m.log2_fold_change).collect();
                limit = quantile(&sorted(&changes), p);
            }
            let used = table.markers.iter().filter(|m| m.log2_fold_change >= limit);
            total.extend(used.map(|m| m.gene.clone()));
        }
        appearance(&total)
    } else {
        let chosen = groups
            .iter()
            .map(|name| global.iter().find(|g| g.group == *name).cloned());
        if let Some(mut chosen) = chosen.collect::<Option<Vec<_>>>() {
            chosen.iter_mut().for_each(|g| g.remove(shared));
            tables = global.to_vec();
            select_markers(&chosen, reference, options)?
        } else {
            select_markers(&tables, reference, options)?
        }
    };
    if total.is_empty() {
        return error(format!(
            "there are no marker genes left for the groups {groups:?} after removing the \
             shared and the filtered ones"
        ));
    }
    Ok((total, tables))
}

#[cfg(test)]
mod tests {
    use super::tail;

    #[test]
    fn normal_tail() {
        // From pnorm(z, lower.tail = FALSE) in R.
        for (z, want) in [
            (0.0, 0.5),
            (1.0, 0.158655253931457),
            (-1.0, 0.841344746068543),
            (2.4999, 0.00621141837494459),
            (2.5, 0.00620966532577613),
            (-6.0, 0.999999999013412),
            (10.0, 7.61985302416053e-24),
            (37.5, 4.60535300958196e-308),
            (37.52, 0.0),
        ] {
            assert!((tail(z) - want).abs() <= 1e-12 * want, "{z}: {}", tail(z));
        }
    }
}
