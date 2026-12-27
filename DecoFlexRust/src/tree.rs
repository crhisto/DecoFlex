use std::collections::{HashMap, HashSet};

use crate::cells::Cells;
use crate::markers::{joint_correlation, level_markers};
use crate::metrics::pearson;
use crate::reference::reference_of;
use crate::table::{appearance, without, Table};
use crate::{error, Options, ReferenceType, Result};

/// A group of cell types. Without children, its cell types are separated in one
/// step.
#[derive(Clone, Debug)]
pub struct Node {
    pub name: String,
    pub cell_types: Vec<String>,
    pub children: Vec<Node>,
    /// Whole groups are not separated.
    pub whole: bool,
    /// Changes the marker options of this node and the ones below.
    pub adjust: Option<fn(&mut Options)>,
    /// Between the children, if the tree was discovered.
    pub joint_correlation: Option<f64>,
}

impl Node {
    /// A node named after its cell types.
    pub fn new(cell_types: Vec<String>, children: Vec<Node>) -> Self {
        Self {
            name: cell_types.join("+"),
            cell_types,
            children,
            whole: false,
            adjust: None,
            joint_correlation: None,
        }
    }

    /// Reads a tree written as nested parentheses, like
    /// `((A1,A2),(B1,B2,B3),C)`.
    pub fn parse(text: &str) -> Result<Self> {
        let mut tokens = Vec::new();
        for part in text
            .trim()
            .trim_end_matches(';')
            .split_inclusive(['(', ')', ','])
        {
            let name = part.trim_end_matches(['(', ')', ',']);
            tokens.push(name.trim());
            tokens.push(&part[name.len()..]);
        }
        tokens.retain(|t| !t.is_empty());
        let mut tokens = tokens.into_iter();
        match Self::read(&mut tokens) {
            Some(node) if tokens.next().is_none() => Ok(node),
            _ => error(format!("the tree is not well written: {text}")),
        }
    }

    fn read<'a>(tokens: &mut impl Iterator<Item = &'a str>) -> Option<Self> {
        match tokens.next()? {
            ")" | "," => None,
            "(" => {
                let mut children = Vec::new();
                loop {
                    children.push(Self::read(tokens)?);
                    match tokens.next()? {
                        "," => {}
                        ")" => break,
                        _ => return None,
                    }
                }
                let types = children.iter().flat_map(|c| c.cell_types.clone()).collect();
                if children.iter().all(|c| c.cell_types.len() == 1) {
                    children.clear();
                }
                Some(Self::new(types, children))
            }
            name => Some(Self::new(vec![name.to_string()], Vec::new())),
        }
    }

    pub(crate) fn check(&self, known: &[String]) -> Result<()> {
        let types: HashSet<_> = self.cell_types.iter().collect();
        if types.len() != self.cell_types.len() {
            return error(format!("there are repeated cell types in {self}"));
        }
        let missing = without(&self.cell_types, known);
        if !missing.is_empty() {
            return error(format!(
                "these cell types of the tree are not in the data: {missing:?}"
            ));
        }
        if self.children.is_empty() {
            return Ok(());
        }
        let below: Vec<_> = self.children.iter().flat_map(|c| &c.cell_types).collect();
        if self.children.len() < 2
            || below.len() != types.len()
            || below.into_iter().collect::<HashSet<_>>() != types
        {
            return error(format!(
                "the children of {self} must be two or more groups with all its cell types"
            ));
        }
        self.children.iter().try_for_each(|c| c.check(known))
    }

    /// The name of the child of each cell type.
    pub(crate) fn group_of(&self) -> HashMap<&str, &str> {
        self.children
            .iter()
            .flat_map(|c| c.cell_types.iter().map(|t| (t.as_str(), c.name.as_str())))
            .collect()
    }
}

/// Writes the tree as nested parentheses.
impl std::fmt::Display for Node {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        if let [only] = self.cell_types.as_slice() {
            return f.write_str(only);
        }
        let parts: Vec<_> = if self.children.is_empty() {
            self.cell_types.clone()
        } else {
            self.children.iter().map(Node::to_string).collect()
        };
        write!(f, "({})", parts.join(","))
    }
}

/// Settings of [`discover`]. The defaults are those of the R package.
#[derive(Clone, Debug)]
pub struct DiscoverOptions {
    /// Of the markers that filter the genes.
    pub markers: Options,
    /// Groups with this number of cell types or more are divided.
    pub min_size_leaf: usize,
    /// Maximal number of groups of a level.
    pub max_k: usize,
    /// Maximal number of groups of a level with one cell type.
    pub max_singles: usize,
    /// Do not filter the genes with the markers.
    pub all_genes: bool,
}

impl Default for DiscoverOptions {
    fn default() -> Self {
        Self {
            markers: Options::default(),
            min_size_leaf: 3,
            max_k: 3,
            max_singles: 1,
            all_genes: false,
        }
    }
}

/// Finds the tree by hierarchical clustering of the reference profiles. At each
/// level it tries from 2 to `max_k` groups and keeps the number with the lowest
/// correlation between their profiles. Without `cell_types`, it uses all of them.
pub fn discover(
    cells: &Cells,
    cell_types: Option<&[String]>,
    options: &DiscoverOptions,
) -> Result<Node> {
    let all = appearance(&cells.types);
    let types = cell_types.unwrap_or(&all);
    let threads = options.markers.threads;
    let reference = reference_of(cells, &cells.types, types, ReferenceType::BasisMvw, threads)?;
    if options.all_genes {
        return divide(cells, &reference, options);
    }
    let (markers, _) = level_markers(
        cells,
        &cells.types,
        &reference,
        &options.markers,
        &HashSet::new(),
        &[],
    )?;
    divide(
        &cells.with_genes(&markers),
        &reference.select(Some(&markers), None)?,
        options,
    )
}

fn divide(cells: &Cells, reference: &Table, options: &DiscoverOptions) -> Result<Node> {
    let types = &reference.cols;
    let build = |labels: &[String], groups: &[String]| {
        let threads = options.markers.threads;
        reference_of(cells, labels, groups, ReferenceType::BasisMvw, threads)
    };
    let mut smallest = 1.0;
    let mut best = None;
    for k in 2..=options.max_k.min(types.len() - 1) {
        let groups = cluster(reference, k);
        if groups.iter().filter(|g| g.len() == 1).count() > options.max_singles {
            continue;
        }
        let names: Vec<_> = (0..k).map(|i| i.to_string()).collect();
        let group_of = groups
            .iter()
            .zip(&names)
            .flat_map(|(g, name)| g.iter().map(move |t| (t.as_str(), name.as_str())))
            .collect();
        let labels = relabel(&cells.types, &group_of);
        let value = joint_correlation(&build(&labels, &appearance(&labels))?);
        if value < smallest {
            smallest = value;
            best = Some(groups);
        }
    }
    let Some(best) = best else {
        return error(format!(
            "the cell types {types:?} can not be divided with these options. Try another \
             value of max_singles"
        ));
    };
    let mut children = Vec::new();
    for group in best {
        children.push(if group.len() >= options.min_size_leaf {
            divide(cells, &build(&cells.types, &group)?, options)?
        } else {
            Node::new(group, Vec::new())
        });
    }
    let mut node = Node::new(types.clone(), children);
    node.joint_correlation = Some(smallest);
    Ok(node)
}

/// The group of each type, or nothing.
pub(crate) fn relabel(types: &[String], group_of: &HashMap<&str, &str>) -> Vec<String> {
    let group = |t: &String| group_of.get(t.as_str()).copied().unwrap_or_default();
    types.iter().map(|t| group(t).to_string()).collect()
}

/// Joins the columns in k groups, by average linkage of the distances between
/// their correlations with all of them.
fn cluster(reference: &Table, k: usize) -> Vec<Vec<String>> {
    let n = reference.cols.len();
    let columns: Vec<_> = (0..n).map(|j| reference.column(j)).collect();
    let correlation: Vec<Vec<f64>> = columns
        .iter()
        .map(|a| columns.iter().map(|b| pearson(a, b)).collect())
        .collect();
    let between = |a: &Vec<f64>, b: &Vec<f64>| {
        let squares = a.iter().zip(b).map(|(x, y)| (x - y) * (x - y));
        squares.sum::<f64>().sqrt()
    };
    let mut distance: Vec<Vec<f64>> = correlation
        .iter()
        .map(|a| correlation.iter().map(|b| between(a, b)).collect())
        .collect();
    let mut groups: Vec<Vec<usize>> = (0..n).map(|i| vec![i]).collect();
    while groups.len() > k {
        let n = groups.len();
        let (mut x, mut y) = (0, 1);
        for a in 0..n {
            for b in a + 1..n {
                if distance[a][b] < distance[x][y] {
                    (x, y) = (a, b);
                }
            }
        }
        let (size_x, size_y) = (groups[x].len() as f64, groups[y].len() as f64);
        for i in 0..n {
            let sum = distance[x][i] * size_x + distance[y][i] * size_y;
            distance[x][i] = sum / (size_x + size_y);
            distance[i][x] = distance[x][i];
        }
        let joined = groups.remove(y);
        groups[x].extend(joined);
        groups[x].sort_unstable();
        distance.remove(y);
        for row in &mut distance {
            row.remove(y);
        }
    }
    groups.sort_unstable();
    let name = |j: usize| reference.cols[j].clone();
    groups
        .into_iter()
        .map(|g| g.into_iter().map(name).collect())
        .collect()
}
