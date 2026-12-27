"""DecoFlex: tree-guided cell type deconvolution, running on NMMFlex."""

from .deconvolution import Level, deconvolve, deconvolve_tree, simulate
from .markers import find_markers, select_markers
from .metrics import evaluate
from .reference import build_reference, pseudo_bulk
from .tree import Node, discover_tree, parse_tree

__version__ = "0.1.0"

__all__ = [
    "Level",
    "Node",
    "build_reference",
    "deconvolve",
    "deconvolve_tree",
    "discover_tree",
    "evaluate",
    "find_markers",
    "parse_tree",
    "pseudo_bulk",
    "select_markers",
    "simulate",
]
