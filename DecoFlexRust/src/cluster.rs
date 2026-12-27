use std::str::FromStr;

use crate::metrics::pearson;
use crate::{error, Error, Result, Table};

/// Distance between cell types, with its name in `dist` of R.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum Distance {
    #[default]
    Euclidean,
    Maximum,
    Manhattan,
    Canberra,
}

impl FromStr for Distance {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self> {
        Ok(match name {
            "euclidean" => Self::Euclidean,
            "maximum" => Self::Maximum,
            "manhattan" => Self::Manhattan,
            "canberra" => Self::Canberra,
            _ => return error(format!("the distance {name:?} does not exist")),
        })
    }
}

impl Distance {
    fn between(self, a: &[f64], b: &[f64]) -> f64 {
        let differences = || a.iter().zip(b).map(|(x, y)| (x - y).abs());
        match self {
            Self::Euclidean => differences().map(|d| d * d).sum::<f64>().sqrt(),
            Self::Maximum => differences().fold(0.0, f64::max),
            Self::Manhattan => differences().sum(),
            Self::Canberra => {
                let totals = a.iter().zip(b).map(|(x, y)| x.abs() + y.abs());
                let used = differences().zip(totals).filter(|(_, t)| *t > 0.0);
                used.map(|(d, t)| d / t).sum()
            }
        }
    }
}

/// Way of joining the groups, with its name in `hclust` of R.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub enum LinkageMethod {
    #[default]
    Average,
    Complete,
    Single,
    McQuitty,
    /// `ward.D`
    WardD,
    /// `ward.D2`
    WardD2,
    Centroid,
    Median,
}

impl FromStr for LinkageMethod {
    type Err = Error;

    fn from_str(name: &str) -> Result<Self> {
        Ok(match name {
            "average" => Self::Average,
            "complete" => Self::Complete,
            "single" => Self::Single,
            "mcquitty" => Self::McQuitty,
            "ward.D" => Self::WardD,
            "ward.D2" => Self::WardD2,
            "centroid" => Self::Centroid,
            "median" => Self::Median,
            _ => return error(format!("the linkage method {name:?} does not exist")),
        })
    }
}

impl LinkageMethod {
    /// The formula of Lance and Williams: the distance between a third group and the
    /// union of x and y, from the ones between the three.
    fn join(self, [x, y, xy]: [f64; 3], [size_x, size_y, size]: [f64; 3]) -> f64 {
        let both = size_x + size_y;
        match self {
            Self::Average => (x * size_x + y * size_y) / both,
            Self::Complete => x.max(y),
            Self::Single => x.min(y),
            Self::McQuitty => (x + y) / 2.0,
            Self::WardD | Self::WardD2 => {
                ((size_x + size) * x + (size_y + size) * y - size * xy) / (both + size)
            }
            Self::Centroid => (size_x * x + size_y * y - size_x * size_y * xy / both) / both,
            Self::Median => (x + y) / 2.0 - xy / 4.0,
        }
    }
}

/// Joins the groups of the columns `a` and `b`, the first ones of each group, at a
/// distance. `a` is before `b`, and is the first column of the new group.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Merge {
    pub a: usize,
    pub b: usize,
    pub height: f64,
}

/// Correlations between the columns.
pub fn correlations(table: &Table) -> Table {
    let n = table.cols.len();
    let columns: Vec<_> = (0..n).map(|j| table.column(j)).collect();
    let mut out = Table::new(table.cols.clone(), table.cols.clone());
    for a in 0..n {
        for b in 0..n {
            out.values[(a, b)] = pearson(&columns[a], &columns[b]);
        }
    }
    out
}

/// Hierarchical clustering of the columns of a reference, by the distances between
/// their correlations with all of them. It gives the merges in order.
pub fn linkage(reference: &Table, distance: Distance, method: LinkageMethod) -> Result<Vec<Merge>> {
    let n = reference.cols.len();
    let correlation = correlations(reference).values;
    let squared = method == LinkageMethod::WardD2;
    let between = |a: usize, b: usize| {
        let d = distance.between(correlation.row(a), correlation.row(b));
        if squared {
            d * d
        } else {
            d
        }
    };
    let mut d: Vec<Vec<f64>> = (0..n)
        .map(|a| (0..n).map(|b| between(a, b)).collect())
        .collect();
    let mut size = vec![1.0; n];
    let mut left: Vec<usize> = (0..n).collect();
    let mut merges = Vec::new();
    while left.len() > 1 {
        let (mut x, mut y, mut smallest) = (0, 0, f64::INFINITY);
        for (i, &a) in left.iter().enumerate() {
            for &b in &left[i + 1..] {
                if d[a][b] < smallest {
                    (x, y, smallest) = (a, b, d[a][b]);
                }
            }
        }
        if smallest == f64::INFINITY {
            return error(format!(
                "the correlations between the cell types {:?} can not be calculated",
                reference.cols
            ));
        }
        left.retain(|&i| i != y);
        for &i in left.iter().filter(|&&i| i != x) {
            let value = method.join([d[x][i], d[y][i], smallest], [size[x], size[y], size[i]]);
            d[x][i] = value;
            d[i][x] = value;
        }
        size[x] += size[y];
        let height = if squared { smallest.sqrt() } else { smallest };
        merges.push(Merge { a: x, b: y, height });
    }
    Ok(merges)
}

/// The k groups that are left before the last merges, in the order of their first
/// columns.
pub(crate) fn cut(columns: &[String], merges: &[Merge], k: usize) -> Vec<Vec<String>> {
    let mut groups: Vec<Vec<usize>> = (0..columns.len()).map(|i| vec![i]).collect();
    for merge in &merges[..columns.len() - k] {
        let joined = std::mem::take(&mut groups[merge.b]);
        groups[merge.a].extend(joined);
    }
    groups.retain(|g| !g.is_empty());
    let names = |mut group: Vec<usize>| {
        group.sort_unstable();
        group.into_iter().map(|j| columns[j].clone()).collect()
    };
    groups.into_iter().map(names).collect()
}

#[cfg(test)]
mod tests {
    use super::{cut, linkage};
    use crate::Table;

    /// The answers are of `cutree` in R, see `reference_cases/generate.R`.
    #[test]
    fn answers_of_r() {
        let folder = concat!(env!("CARGO_MANIFEST_DIR"), "/../reference_cases/");
        let read = |name: &str| std::fs::read_to_string(format!("{folder}{name}")).unwrap();
        let names: Vec<_> = (0..30).map(|i| i.to_string()).collect();
        let mut lines = read("counts.mtx");
        lines = lines.split_off(lines.find('\n').unwrap());
        let mut entries = lines
            .lines()
            .filter(|l| !l.is_empty() && !l.starts_with('%'));
        let n_genes = entries.next().unwrap().split(' ').next().unwrap();
        let genes = (0..n_genes.parse().unwrap()).map(|g: usize| g.to_string());
        let mut cells = Table::new(genes.collect(), names.clone());
        for entry in entries {
            let v: Vec<f64> = entry.split(' ').map(|v| v.parse().unwrap()).collect();
            if v[1] <= 30.0 {
                cells.values[(v[0] as usize - 1, v[1] as usize - 1)] = v[2];
            }
        }
        let mut n = 0;
        for line in read("cases.txt").lines() {
            let r: Vec<_> = line.split('\t').collect();
            if r[0] != "cluster" {
                continue;
            }
            n += 1;
            let merges = linkage(&cells, r[1].parse().unwrap(), r[2].parse().unwrap()).unwrap();
            let groups = cut(&names, &merges, r[3].parse().unwrap());
            let group_of = |name| groups.iter().position(|g| g.contains(name)).unwrap() + 1;
            let found: Vec<_> = names.iter().map(|i| group_of(i).to_string()).collect();
            assert_eq!(found.join(" "), r[4], "{} {}", r[1], r[2]);
        }
        assert_eq!(n, 64);
    }
}
