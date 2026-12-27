"""DecoFlex: tree-guided cell type deconvolution, running on NMMFlex."""

from .deconvolution import Level, deconvolve, deconvolve_tree, simulate
from .markers import find_markers, select_markers
from .metrics import compare_conditions, evaluate, grid_search_table
from .reference import build_reference, pseudo_bulk
from .tree import Node, discover_tree, parse_tree

__version__ = "0.1.0"

__all__ = [
    "Level",
    "Node",
    "build_reference",
    "compare_conditions",
    "deconvolve",
    "deconvolve_tree",
    "discover_tree",
    "evaluate",
    "find_markers",
    "grid_search_table",
    "parse_tree",
    "pseudo_bulk",
    "select_markers",
    "simulate",
]
