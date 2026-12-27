//! Estimates the proportions of the cell types of bulk samples from
//! single-cell data, following a tree of cell types. It gives the same results
//! as DecoFlexR, and runs on NMMFlex.
//!
//! ```no_run
//! use decoflex::{deconvolve_tree, Cells, Node, Options, Table};
//!
//! let cells = Cells::read("counts.mtx", "genes.txt", "cells.tsv", "celltype", Some("donor"))?;
//! let bulk = Table::read("bulk.tsv")?;
//! let tree = Node::parse("((T,NK),(B,Plasma),Mono)")?;
//! let result = deconvolve_tree(&bulk, &cells, &tree, None, &Options::default())?;
//! println!("{:?}", result.proportions);
//! # Ok::<(), decoflex::Error>(())
//! ```
#![forbid(unsafe_code)]

mod cells;
mod cluster;
mod deconvolution;
#[cfg(feature = "h5ad")]
mod h5ad;
mod markers;
mod metrics;
mod p_values;
#[cfg(feature = "plots")]
pub mod plots;
mod read;
mod reference;
mod table;
mod tree;

pub use cells::Cells;
pub use cluster::{correlations, linkage, Distance, LinkageMethod, Merge};
pub use deconvolution::{deconvolve, deconvolve_tree, simulate, Level, Options};
pub use markers::{find_markers, select_markers, GroupMarkers, Marker, MarkerStrategy};
pub use metrics::{compare_conditions, evaluate, Accuracy, Change, Metrics};
pub use nmmflex;
pub use p_values::Test;
pub use reference::{build_reference, build_reference_with_sizes, pseudo_bulk, ReferenceType};
pub use table::Table;
pub use tree::{discover, Clustering, DiscoverOptions, Node};

/// Input that cannot be used, with the reason.
#[derive(Clone, Debug, PartialEq)]
pub struct Error(String);

pub type Result<T> = std::result::Result<T, Error>;

impl std::fmt::Display for Error {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(f, "decoflex: {}", self.0)
    }
}

impl std::error::Error for Error {}

impl From<nmmflex::Error> for Error {
    fn from(error: nmmflex::Error) -> Self {
        Self(error.to_string())
    }
}

fn error<T>(message: String) -> Result<T> {
    Err(Error(message))
}
