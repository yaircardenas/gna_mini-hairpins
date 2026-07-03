"""
GNA Mini-Hairpins - Detect and analyze mini-hairpin structures in DNA sequences.

This package provides tools for finding GNA-type hairpin structures in DNA sequences,
with support for:
- Configurable stem sizes and loop sequences
- Wobble base pairs and mismatches
- Thermodynamic stability filtering via ViennaRNA
- Multiple export formats (TSV, BED, GFF3)
- Static and interactive visualizations
- Parallel processing for large datasets

Basic usage:
    from gna_hairpins import run_hairpin_search, SearchConfig
    from pathlib import Path

    config = SearchConfig()
    results_df, sequences = run_hairpin_search(Path("input.fasta"), config)

Command-line usage:
    python -m gna_hairpins input.fasta --stem 4-6 --dg -2.0 -o results
"""

__version__ = "1.0.0"
__author__ = "Yair Cardenas-Conejo"
__email__ = "ycardenasco@secihti.mx"

from .config import (
    SearchConfig,
    StemConfig,
    LoopConfig,
    ThermodynamicsConfig,
    PositionFilterConfig,
    OutputConfig,
    load_config_from_yaml,
    save_config_to_yaml,
)
from .core.search import run_hairpin_search, HairpinResult
from .core.structures import calculate_mfe, FoldingResult
from .core.validators import validate_fasta, validate_sequence

__all__ = [
    # Version info
    "__version__",
    # Configuration
    "SearchConfig",
    "StemConfig",
    "LoopConfig",
    "ThermodynamicsConfig",
    "PositionFilterConfig",
    "OutputConfig",
    "load_config_from_yaml",
    "save_config_to_yaml",
    # Core functionality
    "run_hairpin_search",
    "HairpinResult",
    "calculate_mfe",
    "FoldingResult",
    "validate_fasta",
    "validate_sequence",
]
