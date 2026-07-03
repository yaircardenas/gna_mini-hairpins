"""Command-line interface for gna_hairpins."""

import argparse
import sys
from pathlib import Path
from typing import List, Optional

from . import __version__
from .config import (
    SearchConfig,
    StemConfig,
    LoopConfig,
    ThermodynamicsConfig,
    PositionFilterConfig,
    OutputConfig,
    load_config_from_yaml,
)
from .utils.logging_config import setup_logging, get_logger


def parse_stem_range(stem_str: str) -> tuple:
    """
    Parse stem range string like '3-6' or '4'.

    Returns:
        Tuple of (min_size, max_size)
    """
    stem_str = stem_str.strip()
    try:
        if "-" in stem_str:
            parts = stem_str.split("-")
            if len(parts) != 2:
                raise ValueError("Invalid format")
            start, end = int(parts[0]), int(parts[1])
            if start > end:
                start, end = end, start
            return (start, end)
        else:
            val = int(stem_str)
            return (val, val)
    except (ValueError, TypeError):
        raise argparse.ArgumentTypeError(
            f"Invalid stem range: '{stem_str}'. Use format like '2-10' or '4'"
        )


def parse_loops(loops_str: str) -> List[str]:
    """Parse comma-separated loop sequences."""
    if not loops_str:
        return ["GCA", "GTA", "GAA", "GGA"]
    loops = [s.strip().upper() for s in loops_str.split(",")]
    for loop in loops:
        if not loop or not all(b in "ACGTN" for b in loop):
            raise argparse.ArgumentTypeError(f"Invalid loop sequence: '{loop}'")
    return loops


def parse_formats(formats_str: str) -> List[str]:
    """Parse comma-separated output formats."""
    valid = {"tsv", "bed", "gff3"}
    formats = [f.strip().lower() for f in formats_str.split(",")]
    for fmt in formats:
        if fmt not in valid:
            raise argparse.ArgumentTypeError(
                f"Invalid format: '{fmt}'. Valid formats: {', '.join(valid)}"
            )
    return formats


def create_parser() -> argparse.ArgumentParser:
    """Create the argument parser with all options."""
    parser = argparse.ArgumentParser(
        prog="gna-hairpins",
        description="GNA Hairpin Finder - Detect and analyze mini-hairpin structures in DNA sequences",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  Basic usage:
    gna-hairpins sequences.fasta

  Specify stem range and loops:
    gna-hairpins sequences.fasta --stem 4-6 --loops GCA,GTA

  Strict stability threshold:
    gna-hairpins sequences.fasta --dg -3.0

  Allow wobble pairs and one mismatch:
    gna-hairpins sequences.fasta --wobble --mismatches 1

  Search only first 500nt of each sequence:
    gna-hairpins sequences.fasta --first-n 500

  Parallel processing with 4 workers:
    gna-hairpins sequences.fasta -j 4

  Export multiple formats:
    gna-hairpins sequences.fasta --format tsv,bed,gff3

  Use configuration file:
    gna-hairpins sequences.fasta --config my_config.yaml

  Quiet mode (minimal output):
    gna-hairpins sequences.fasta -q -o results
"""
    )

    # Positional arguments
    parser.add_argument(
        "fasta_file",
        type=Path,
        help="Input FASTA file with sequences to analyze"
    )

    # Stem options
    stem_group = parser.add_argument_group("Stem options")
    stem_group.add_argument(
        "--stem", "-s",
        type=parse_stem_range,
        default=(2, 10),
        metavar="RANGE",
        help="Stem size range (e.g., '3-6' or '4'). Default: 2-10"
    )
    stem_group.add_argument(
        "--wobble", "-w",
        action="store_true",
        help="Allow G-U wobble pairs in stem"
    )
    stem_group.add_argument(
        "--mismatches", "-m",
        type=int,
        default=0,
        metavar="N",
        help="Maximum allowed mismatches in stem. Default: 0"
    )
    stem_group.add_argument(
        "--no-closing-gc",
        action="store_true",
        help="Disable requirement for C/G at the closing base pair position"
    )

    # Loop options
    loop_group = parser.add_argument_group("Loop options")
    loop_group.add_argument(
        "--loops", "-l",
        type=parse_loops,
        default=["GCA", "GTA", "GAA", "GGA"],
        metavar="SEQ",
        help="Comma-separated loop sequences. Default: GCA,GTA,GAA,GGA"
    )

    # Thermodynamics options
    thermo_group = parser.add_argument_group("Thermodynamics options")
    thermo_group.add_argument(
        "--dg", "-d",
        type=float,
        default=-1.0,
        metavar="KCAL",
        help="Maximum delta G threshold (kcal/mol). Default: -1.0"
    )
    thermo_group.add_argument(
        "--temperature", "-t",
        type=float,
        default=37.0,
        metavar="CELSIUS",
        help="Temperature for folding calculations. Default: 37.0"
    )

    # Position filters
    pos_group = parser.add_argument_group("Position filters")
    pos_group.add_argument(
        "--first-n",
        type=int,
        default=None,
        metavar="N",
        help="Only search first N nucleotides of each sequence"
    )
    pos_group.add_argument(
        "--last-n",
        type=int,
        default=None,
        metavar="N",
        help="Only search last N nucleotides of each sequence"
    )
    pos_group.add_argument(
        "--flank",
        type=int,
        default=5,
        metavar="N",
        help="Nucleotides to extract flanking each hairpin. Default: 5"
    )

    # Output options
    output_group = parser.add_argument_group("Output options")
    output_group.add_argument(
        "--outdir", "-o",
        type=Path,
        default=Path("hairpin_results"),
        metavar="DIR",
        help="Output directory. Default: hairpin_results"
    )
    output_group.add_argument(
        "--format", "-f",
        type=parse_formats,
        default=["tsv"],
        metavar="FMT",
        help="Output formats (comma-separated): tsv,bed,gff3. Default: tsv"
    )
    output_group.add_argument(
        "--no-plots",
        action="store_true",
        help="Skip generating plots"
    )
    output_group.add_argument(
        "--interactive",
        action="store_true",
        help="Generate interactive plots (requires plotly)"
    )
    output_group.add_argument(
        "--dpi",
        type=int,
        default=300,
        metavar="N",
        help="DPI for plot images. Default: 300"
    )

    # Processing options
    proc_group = parser.add_argument_group("Processing options")
    proc_group.add_argument(
        "--workers", "-j",
        type=int,
        default=1,
        metavar="N",
        help="Number of parallel workers. Default: 1"
    )
    proc_group.add_argument(
        "--both-strands",
        action="store_true",
        help="Search both forward and reverse complement strands"
    )
    proc_group.add_argument(
        "--config", "-c",
        type=Path,
        default=None,
        metavar="FILE",
        help="Load configuration from YAML file"
    )

    # Logging options
    log_group = parser.add_argument_group("Logging options")
    log_group.add_argument(
        "--verbose", "-v",
        action="store_true",
        help="Enable verbose (debug) output"
    )
    log_group.add_argument(
        "--quiet", "-q",
        action="store_true",
        help="Suppress all output except errors"
    )
    log_group.add_argument(
        "--log-file",
        type=Path,
        default=None,
        metavar="FILE",
        help="Write logs to file"
    )

    # Version
    parser.add_argument(
        "--version", "-V",
        action="version",
        version=f"%(prog)s {__version__}"
    )

    return parser


def _get_explicit_args(parser: argparse.ArgumentParser, argv: List[str]) -> set:
    """
    Determine which CLI arguments were explicitly provided by the user.

    Parses argv to find which optional arguments the user actually typed,
    so we can distinguish them from defaults when merging with YAML config.
    """
    explicit = set()

    # Build a map: option_string -> dest
    option_map = {}
    for action in parser._actions:
        if isinstance(action, (argparse._HelpAction, argparse._VersionAction)):
            continue
        for opt in action.option_strings:
            option_map[opt] = action.dest
        # Positional arguments are always "explicit"
        if not action.option_strings:
            explicit.add(action.dest)

    # Walk through argv to find which options were provided
    i = 0
    while i < len(argv):
        token = argv[i]
        if token in option_map:
            explicit.add(option_map[token])
        elif "=" in token:
            key = token.split("=", 1)[0]
            if key in option_map:
                explicit.add(option_map[key])
        i += 1

    return explicit


def args_to_config(
    args: argparse.Namespace,
    explicit_args: Optional[set] = None,
) -> SearchConfig:
    """
    Convert parsed arguments to SearchConfig.

    When a YAML config is provided, it serves as the base configuration.
    Only CLI arguments that were explicitly provided override the YAML values.
    """
    if args.config:
        config = load_config_from_yaml(args.config)
    else:
        config = SearchConfig()
        # Without YAML, all args are treated as explicit
        explicit_args = None

    def is_explicit(name: str) -> bool:
        """Check if an argument was explicitly provided on the CLI."""
        return explicit_args is None or name in explicit_args

    # Stem config
    if is_explicit("stem"):
        stem_min, stem_max = args.stem
        config.stem.min_size = stem_min
        config.stem.max_size = stem_max
    if is_explicit("wobble"):
        config.stem.allow_wobble = args.wobble
    if is_explicit("mismatches"):
        config.stem.max_mismatches = args.mismatches
    if is_explicit("no_closing_gc"):
        config.stem.require_closing_gc = not args.no_closing_gc

    # Loop config
    if is_explicit("loops"):
        config.loop = LoopConfig(sequences=args.loops)

    # Thermodynamics
    if is_explicit("dg"):
        config.thermodynamics.max_delta_g = args.dg
    if is_explicit("temperature"):
        config.thermodynamics.temperature = args.temperature

    # Position filters
    if is_explicit("first_n"):
        config.position.first_n = args.first_n
    if is_explicit("last_n"):
        config.position.last_n = args.last_n
    if is_explicit("flank"):
        config.position.flank_size = args.flank

    # Output
    if is_explicit("outdir"):
        config.output.directory = args.outdir
    if is_explicit("format"):
        config.output.formats = args.format
    if is_explicit("no_plots"):
        config.output.generate_plots = not args.no_plots
    if is_explicit("interactive"):
        config.output.interactive_plots = args.interactive
    if is_explicit("dpi"):
        config.output.dpi = args.dpi

    # Processing
    if is_explicit("workers"):
        config.workers = args.workers
    if is_explicit("both_strands"):
        config.both_strands = args.both_strands
    if is_explicit("verbose"):
        config.verbose = args.verbose
    if is_explicit("quiet"):
        config.quiet = args.quiet

    return config


def main(argv: Optional[List[str]] = None) -> int:
    """Main entry point for CLI."""
    parser = create_parser()
    raw_argv = argv if argv is not None else sys.argv[1:]
    args = parser.parse_args(raw_argv)

    # Setup logging
    log_file = str(args.log_file) if args.log_file else None
    logger = setup_logging(
        verbose=args.verbose,
        quiet=args.quiet,
        log_file=log_file,
    )

    # Validate input file
    if not args.fasta_file.exists():
        logger.error(f"Input file not found: {args.fasta_file}")
        return 1

    # Determine which args were explicitly provided (for YAML merge)
    explicit_args = _get_explicit_args(parser, raw_argv) if args.config else None

    # Build configuration
    try:
        config = args_to_config(args, explicit_args=explicit_args)
    except ValueError as e:
        logger.error(f"Configuration error: {e}")
        return 1

    # Create output directory
    config.output.directory.mkdir(parents=True, exist_ok=True)

    # Import and run main search
    from .core.search import run_hairpin_search
    from .core.validators import validate_fasta
    from .io.exporters import export_results
    from .visualization import generate_all_plots
    from .visualization.report import generate_html_report

    try:
        # Validate FASTA before searching
        validation = validate_fasta(args.fasta_file)
        if not validation.valid:
            for error in validation.errors:
                logger.error(f"Validation: {error}")
            return 1
        for warning in validation.warnings:
            logger.warning(f"Validation: {warning}")
        logger.info(
            f"Validated {validation.num_sequences} sequences "
            f"({sum(1 for s in validation.sequence_infos if s.valid)} valid)"
        )

        # Run search
        results_df, sequences = run_hairpin_search(args.fasta_file, config)

        if results_df.empty:
            logger.warning("No hairpins found matching criteria")
        else:
            logger.info(f"Found {len(results_df)} hairpins in {results_df['Sequence_Name'].nunique()} sequences")

        # Export results
        export_results(results_df, sequences, config)

        # Generate plots
        if config.output.generate_plots and not results_df.empty:
            generate_all_plots(results_df, config)

        # Generate HTML report
        generate_html_report(
            results_df,
            config,
            input_file=args.fasta_file.name,
            num_sequences=len(sequences),
        )

        logger.info(f"Results saved to: {config.output.directory.absolute()}")
        return 0

    except KeyboardInterrupt:
        logger.info("Interrupted by user")
        return 130
    except Exception as e:
        logger.error(f"Error: {e}")
        if config.verbose:
            import traceback
            traceback.print_exc()
        return 1


if __name__ == "__main__":
    sys.exit(main())
