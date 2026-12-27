use std::collections::HashSet;

use nmmflex::Step;

use crate::cells::Cells;
use crate::markers::{level_markers, GroupMarkers};
use crate::reference::{pseudo_bulk, reference_of};
use crate::table::{appearance, without, Table};
use crate::tree::{relabel, Node};
use crate::{error, evaluate, MarkerStrategy, Metrics, ReferenceType, Result, Test};

/// Settings of [`deconvolve_tree`]. The defaults are those of the R package.
#[derive(Clone, Debug)]
pub struct Options {
    pub reference: ReferenceType,
    /// Adds the cell types of the other branches to the reference of each level
    /// below the root, since the bulk still has them.
    pub include_other_branches: bool,
    /// Used as they are, instead of finding them.
    pub markers: Option<Vec<String>>,
    /// Genes that are never markers.
    pub filter_markers: Vec<String>,
    pub test: Test,
    /// By default, the genes without a p-value are not markers.
    pub marker_strategy: Option<MarkerStrategy>,
    pub logfc_threshold: f64,
    pub p_value_adj: f64,
    /// Orders the markers by fold change and then by p-value.
    pub fold_change_first: bool,
    /// Markers of each group that are always used, see
    /// [`select_markers`](crate::select_markers).
    pub minimum_markers: usize,
    pub min_delta_cor_threshold: f64,
    pub percentile_min_corr: Option<f64>,
    /// Does not use the minimum correlation strategy, but all the markers or the
    /// `percentile_markers` with the highest fold change.
    pub all_markers: bool,
    pub percentile_markers: Option<f64>,
    /// Does not use below a level the markers that different groups of it share.
    pub delete_shared_level_markers: bool,
    /// Does not use the markers of several groups of a level.
    pub delete_shared_internal_markers: bool,
    /// Makes the last levels choose their markers from the ones found when all the
    /// cell types are compared.
    pub use_global_markers: bool,
    /// Only the first level.
    pub just_top: bool,
    pub max_iterations: usize,
    pub delta_threshold: f64,
    /// 0 uses every CPU; results do not depend on it.
    pub threads: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            reference: ReferenceType::BasisMvw,
            include_other_branches: false,
            markers: None,
            filter_markers: Vec::new(),
            test: Test::default(),
            marker_strategy: None,
            logfc_threshold: 2.0,
            p_value_adj: 0.05,
            fold_change_first: false,
            minimum_markers: 4,
            min_delta_cor_threshold: 0.05,
            percentile_min_corr: None,
            all_markers: false,
            percentile_markers: None,
            delete_shared_level_markers: false,
            delete_shared_internal_markers: false,
            use_global_markers: false,
            just_top: false,
            max_iterations: 10000,
            delta_threshold: 1e-10,
            threads: 0,
        }
    }
}

/// Result of one node of the tree. The tables are of cell types, or groups, x
/// samples.
#[derive(Clone, Debug)]
pub struct Level {
    pub name: String,
    /// Final proportions of the cell types below.
    pub proportions: Table,
    /// Proportions of the groups inside this node.
    pub relative: Table,
    pub markers: Vec<String>,
    /// Candidates of each group.
    pub markers_by_group: Vec<GroupMarkers>,
    /// The nodes with more than one cell type.
    pub children: Vec<Level>,
    /// Of `relative`, if the truth is given.
    pub metrics: Option<Metrics>,
    /// Divergence of each iteration.
    pub history: Vec<Step>,
}

/// Proportions (cell types x samples) of the bulk data (genes x samples), which
/// has to be in the same scale as the reference. Without markers, it uses all the
/// genes in both. A sample without expression in them has NaN proportions.
pub fn deconvolve(
    bulk: &Table,
    reference: &Table,
    markers: Option<&[String]>,
    options: &Options,
) -> Result<Table> {
    Ok(deconvolve_with_history(bulk, reference, markers, options)?.0)
}

fn deconvolve_with_history(
    bulk: &Table,
    reference: &Table,
    markers: Option<&[String]>,
    options: &Options,
) -> Result<(Table, Vec<Step>)> {
    let known: HashSet<_> = reference.rows.iter().collect();
    let chosen: Option<HashSet<_>> = markers.map(|m| m.iter().collect());
    let used = |g: &&String| known.contains(g) && chosen.as_ref().map_or(true, |c| c.contains(g));
    let genes: Vec<_> = bulk.rows.iter().filter(used).cloned().collect();
    if genes.is_empty() {
        return error(
            "the bulk data does not have any gene of the reference or the markers".into(),
        );
    }
    let settings = nmmflex::Options {
        fixed_w: Some(reference.select(Some(&genes), None)?.values),
        max_iterations: options.max_iterations,
        delta_threshold: options.delta_threshold,
        threads: options.threads,
        ..Default::default()
    };
    let x = bulk.select(Some(&genes), None)?.values;
    let result = nmmflex::deconvolve(&x, None, None, reference.cols.len(), &settings)?;
    let proportions = Table {
        rows: reference.cols.clone(),
        cols: bulk.cols.clone(),
        values: result.h,
    };
    Ok((proportions, result.history))
}

/// Separates the groups of each node of the tree with a reference and markers of
/// its own, and multiplies the proportions down the tree. The bulk data (genes x
/// samples) has to be in the same scale as the cells. With the truth (cell types x
/// samples), it evaluates each level.
pub fn deconvolve_tree(
    bulk: &Table,
    cells: &Cells,
    tree: &Node,
    truth: Option<&Table>,
    options: &Options,
) -> Result<Level> {
    tree.check(&appearance(&cells.types))?;
    let mut run = Run {
        bulk,
        cells,
        tree,
        truth,
        global: Vec::new(),
        tree_markers: Vec::new(),
    };
    run.level(tree, options.clone(), &HashSet::new(), None)
}

struct Run<'a> {
    bulk: &'a Table,
    cells: &'a Cells,
    tree: &'a Node,
    truth: Option<&'a Table>,
    global: Vec<GroupMarkers>, // of all the cell types of the tree
    tree_markers: Vec<String>,
}

impl Run<'_> {
    fn level(
        &mut self,
        node: &Node,
        mut options: Options,
        shared: &HashSet<String>,
        parent: Option<&[f64]>,
    ) -> Result<Level> {
        if let Some(adjust) = node.adjust {
            adjust(&mut options);
        }
        let options = &options;
        let cells = self.cells;
        let types = &cells.types;
        let build = |labels: &[String], groups: &[String]| {
            reference_of(
                cells,
                labels,
                groups,
                options.reference,
                None,
                options.threads,
            )
        };
        let (mut labels, mut groups) = (types.clone(), node.cell_types.clone());
        if !node.children.is_empty() {
            labels = relabel(types, &node.group_of());
            // The order of the groups decides which markers are added first.
            groups = appearance(&labels);
        }

        if parent.is_none() && (options.use_global_markers || options.include_other_branches) {
            let all = build(types, &node.cell_types)?;
            (self.tree_markers, self.global) =
                level_markers(cells, types, &all, options, &HashSet::new(), &[])?;
        }
        let mut reference = build(&labels, &groups)?;
        let (markers, markers_by_group) = match &options.markers {
            Some(markers) => (markers.clone(), Vec::new()),
            None => {
                let is_last = node.children.is_empty();
                let global = if options.use_global_markers && is_last {
                    self.global.as_slice()
                } else {
                    &[]
                };
                level_markers(cells, &labels, &reference, options, shared, global)?
            }
        };

        let others = without(&self.tree.cell_types, &node.cell_types);
        let (relative, history) = if options.include_other_branches && !others.is_empty() {
            // Without them, their expression is assigned to the groups of the level.
            for (label, t) in labels.iter_mut().zip(types) {
                if !node.cell_types.contains(t) {
                    label.clone_from(t);
                }
            }
            reference = build(&labels, &[groups.as_slice(), &others].concat())?;
            let used = [markers.as_slice(), &self.tree_markers].concat();
            let (all, history) =
                deconvolve_with_history(self.bulk, &reference, Some(&used), options)?;
            let mut relative = all.select(Some(&groups), None)?;
            relative.make_proportions();
            (relative, history)
        } else {
            deconvolve_with_history(self.bulk, &reference, Some(&markers), options)?
        };
        let mut proportions = relative.clone();
        if let Some(parent) = parent {
            for g in 0..groups.len() {
                for (value, p) in proportions.values.row_mut(g).iter_mut().zip(parent) {
                    *value *= p;
                }
            }
        }
        let metrics = match self.truth {
            Some(truth) => Some(evaluate_level(node, truth, &relative)?),
            None => None,
        };
        let mut level = Level {
            name: node.name.clone(),
            proportions,
            relative,
            markers,
            markers_by_group,
            children: Vec::new(),
            metrics,
            history,
        };

        if options.just_top || node.children.is_empty() {
            return Ok(level);
        }
        let mut shared = shared.clone();
        if options.delete_shared_level_markers {
            shared.extend(self.markers_in_several_groups(node, options)?);
        }
        // The cell types of a discovered group are not in the order of its children.
        let mut complete = Table::new(node.cell_types.clone(), self.bulk.cols.clone());
        let (mut row, mut whole) = (0, false);
        for child in &node.children {
            let own = level.proportions.row(&child.name).unwrap_or_default();
            if child.whole {
                whole = true;
            } else if child.cell_types.len() == 1 {
                complete.rows[row].clone_from(&child.cell_types[0]);
                complete.values.row_mut(row).copy_from_slice(own);
            } else {
                let below = self.level(child, options.clone(), &shared, Some(own))?;
                let found = &below.proportions;
                whole |= found.rows.len() != child.cell_types.len();
                for i in 0..found.rows.len() {
                    complete.rows[row + i].clone_from(&found.rows[i]);
                    let target = complete.values.row_mut(row + i);
                    target.copy_from_slice(found.values.row(i));
                }
                level.children.push(below);
            }
            row += child.cell_types.len();
        }
        if !whole {
            level.proportions = complete;
        }
        Ok(level)
    }

    /// The markers of the cell types of a group that are also markers in another
    /// group.
    fn markers_in_several_groups(&self, node: &Node, options: &Options) -> Result<HashSet<String>> {
        let options = Options {
            all_markers: true,
            delete_shared_internal_markers: true,
            filter_markers: Vec::new(),
            fold_change_first: false,
            ..options.clone()
        };
        let types = &self.cells.types;
        let (mut seen, mut shared) = (HashSet::new(), HashSet::new());
        for child in node.children.iter().filter(|c| c.cell_types.len() > 1) {
            let mut groups = child.cell_types.clone();
            groups.sort_unstable();
            let reference = reference_of(
                self.cells,
                types,
                &groups,
                options.reference,
                None,
                options.threads,
            )?;
            let nothing = HashSet::new();
            let (markers, _) =
                level_markers(self.cells, types, &reference, &options, &nothing, &[])?;
            for gene in markers {
                if !seen.insert(gene.clone()) {
                    shared.insert(gene);
                }
            }
        }
        Ok(shared)
    }
}

/// Compares the groups of the node with the truth inside it.
fn evaluate_level(node: &Node, truth: &Table, relative: &Table) -> Result<Metrics> {
    let types = truth.select(Some(&node.cell_types), Some(&relative.cols))?;
    let group_of = node.group_of();
    let mut inside = Table::new(relative.rows.clone(), relative.cols.clone());
    for (i, t) in node.cell_types.iter().enumerate() {
        let group = group_of.get(t.as_str()).copied().unwrap_or(t);
        if let Some(g) = relative.rows.iter().position(|r| r == group) {
            for (sum, v) in inside.values.row_mut(g).iter_mut().zip(types.values.row(i)) {
                *sum += v;
            }
        }
    }
    inside.make_proportions();
    evaluate(&inside, relative)
}

/// Adds up the cells of each sample and deconvolves the result. The cells of types
/// that are not in the tree are also in the mixture, but not in the reference.
/// Returns also the bulk data and the true proportions.
pub fn simulate(cells: &Cells, tree: &Node, options: &Options) -> Result<(Level, Table, Table)> {
    let (bulk, truth) = pseudo_bulk(cells);
    let level = deconvolve_tree(&bulk, cells, tree, Some(&truth), options)?;
    Ok((level, bulk, truth))
}
