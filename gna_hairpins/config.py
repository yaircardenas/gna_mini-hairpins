"""Configuration management with dataclasses and YAML support."""

from dataclasses import dataclass, field, asdict
from pathlib import Path
from typing import List, Optional, Union
import logging

logger = logging.getLogger("gna_hairpins.config")


@dataclass
class StemConfig:
    """Configuration for stem parameters."""
    min_size: int = 2
    max_size: int = 10
    allow_wobble: bool = False
    max_mismatches: int = 0
    require_closing_gc: bool = True  # Require C/G at the closing base pair

    def __post_init__(self):
        if self.min_size < 2:
            raise ValueError("Stem size must be at least 2")
        if self.max_size < self.min_size:
            raise ValueError("max_size must be >= min_size")
        if self.max_mismatches < 0:
            raise ValueError("max_mismatches must be non-negative")

    @property
    def sizes(self) -> range:
        """Return range of stem sizes (descending for priority)."""
        return range(self.max_size, self.min_size - 1, -1)


@dataclass
class LoopConfig:
    """Configuration for loop parameters."""
    sequences: List[str] = field(default_factory=lambda: ["GCA", "GTA", "GAA", "GGA"])
    min_length: int = 3
    max_length: int = 3

    # Valid characters: standard bases + IUPAC ambiguity codes
    VALID_BASES = set("ACGTRYSWKMBDHVN")

    def __post_init__(self):
        # Normalize sequences to uppercase
        self.sequences = [s.upper() for s in self.sequences]
        # Validate sequences (allow IUPAC codes for patterns like GNA)
        for seq in self.sequences:
            if not all(b in self.VALID_BASES for b in seq):
                invalid = set(seq) - self.VALID_BASES
                raise ValueError(
                    f"Invalid loop sequence: {seq} "
                    f"(invalid characters: {', '.join(sorted(invalid))})"
                )
        if self.min_length > self.max_length:
            raise ValueError("min_length must be <= max_length")


@dataclass
class ThermodynamicsConfig:
    """Configuration for thermodynamic calculations."""
    max_delta_g: float = -1.0
    temperature: float = 37.0

    def __post_init__(self):
        if self.temperature < 0:
            raise ValueError("Temperature must be positive")


@dataclass
class PositionFilterConfig:
    """Configuration for position-based filtering."""
    first_n: Optional[int] = None  # Only search first N nucleotides
    last_n: Optional[int] = None   # Only search last N nucleotides
    flank_size: int = 5            # Nucleotides to extract around hairpin

    def __post_init__(self):
        if self.first_n is not None and self.first_n <= 0:
            raise ValueError("first_n must be positive")
        if self.last_n is not None and self.last_n <= 0:
            raise ValueError("last_n must be positive")
        if self.flank_size < 0:
            raise ValueError("flank_size must be non-negative")


@dataclass
class OutputConfig:
    """Configuration for output settings."""
    directory: Path = field(default_factory=lambda: Path("hairpin_results"))
    formats: List[str] = field(default_factory=lambda: ["tsv"])
    generate_plots: bool = True
    interactive_plots: bool = False
    dpi: int = 300

    def __post_init__(self):
        self.directory = Path(self.directory)
        # Validate formats
        valid_formats = {"tsv", "bed", "gff3"}
        for fmt in self.formats:
            if fmt.lower() not in valid_formats:
                raise ValueError(f"Invalid format: {fmt}. Valid: {valid_formats}")
        self.formats = [f.lower() for f in self.formats]


@dataclass
class SearchConfig:
    """Complete search configuration."""
    stem: StemConfig = field(default_factory=StemConfig)
    loop: LoopConfig = field(default_factory=LoopConfig)
    thermodynamics: ThermodynamicsConfig = field(default_factory=ThermodynamicsConfig)
    position: PositionFilterConfig = field(default_factory=PositionFilterConfig)
    output: OutputConfig = field(default_factory=OutputConfig)
    workers: int = 1
    both_strands: bool = False  # Search both forward and reverse complement
    verbose: bool = False
    quiet: bool = False

    def __post_init__(self):
        if self.workers < 1:
            raise ValueError("workers must be at least 1")

    def to_dict(self) -> dict:
        """Convert configuration to dictionary."""
        return asdict(self)


def load_config_from_yaml(path: Union[str, Path]) -> SearchConfig:
    """
    Load configuration from a YAML file.

    Args:
        path: Path to YAML configuration file

    Returns:
        SearchConfig instance
    """
    try:
        import yaml
    except ImportError:
        raise ImportError("PyYAML required for YAML config files. Install with: pip install pyyaml")

    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"Config file not found: {path}")

    with open(path, "r", encoding="utf-8") as f:
        data = yaml.safe_load(f)

    if data is None:
        data = {}

    return _dict_to_config(data)


def _dict_to_config(data: dict) -> SearchConfig:
    """Convert dictionary to SearchConfig, handling nested configs."""
    stem_data = data.get("stem", {})
    loop_data = data.get("loop", {})
    thermo_data = data.get("thermodynamics", {})
    position_data = data.get("position", {})
    output_data = data.get("output", {})

    return SearchConfig(
        stem=StemConfig(**stem_data) if stem_data else StemConfig(),
        loop=LoopConfig(**loop_data) if loop_data else LoopConfig(),
        thermodynamics=ThermodynamicsConfig(**thermo_data) if thermo_data else ThermodynamicsConfig(),
        position=PositionFilterConfig(**position_data) if position_data else PositionFilterConfig(),
        output=OutputConfig(**output_data) if output_data else OutputConfig(),
        workers=data.get("workers", 1),
        both_strands=data.get("both_strands", False),
        verbose=data.get("verbose", False),
        quiet=data.get("quiet", False),
    )


def save_config_to_yaml(config: SearchConfig, path: Union[str, Path]) -> None:
    """
    Save configuration to a YAML file.

    Args:
        config: SearchConfig instance
        path: Output path for YAML file
    """
    try:
        import yaml
    except ImportError:
        raise ImportError("PyYAML required for YAML config files. Install with: pip install pyyaml")

    path = Path(path)

    # Convert Path objects to strings for YAML serialization
    data = config.to_dict()
    data["output"]["directory"] = str(data["output"]["directory"])

    with open(path, "w", encoding="utf-8") as f:
        yaml.dump(data, f, default_flow_style=False, sort_keys=False)

    logger.info(f"Configuration saved to: {path}")
