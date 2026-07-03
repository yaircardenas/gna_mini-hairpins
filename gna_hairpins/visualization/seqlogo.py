"""Sequence logo generation using logomaker."""

from pathlib import Path
from typing import Optional, Dict, List
import logging

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

logger = logging.getLogger("gna_hairpins.seqlogo")

# Project color scheme
DEFAULT_COLOR_SCHEME = {
    "A": "#2ca02c",  # Green
    "C": "#1f77b4",  # Blue
    "G": "#ffbf00",  # Yellow/Gold
    "T": "#d62728",  # Red
}


def sequences_to_pwm(sequences: List[str]) -> pd.DataFrame:
    """
    Convert a list of aligned sequences to a position weight matrix.

    Args:
        sequences: List of equal-length sequences

    Returns:
        DataFrame with columns A, C, G, T and rows for each position
    """
    if not sequences:
        return pd.DataFrame(columns=["A", "C", "G", "T"])

    # Validate equal length
    seq_len = len(sequences[0])
    if not all(len(s) == seq_len for s in sequences):
        raise ValueError("All sequences must have equal length")

    nucleotides = ["A", "C", "G", "T"]
    counts = np.zeros((seq_len, 4), dtype=int)

    for seq in sequences:
        for pos, base in enumerate(seq.upper()):
            if base in nucleotides:
                counts[pos, nucleotides.index(base)] += 1

    # Convert to frequencies
    total = counts.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        pwm = counts / np.maximum(total, 1)

    return pd.DataFrame(pwm, columns=nucleotides)


def generate_sequence_logo(
    sequences: List[str],
    output_path: Path,
    title: str = "Sequence Logo",
    color_scheme: Optional[Dict[str, str]] = None,
    center_position: Optional[int] = None,
    dpi: int = 300,
    show_conservation: bool = True,
) -> Optional[Path]:
    """
    Generate a sequence logo from a list of aligned sequences.

    Args:
        sequences: List of equal-length sequences
        output_path: Output file path (PNG or PDF)
        title: Plot title
        color_scheme: Optional custom color scheme
        center_position: If set, label x-axis relative to this position
        dpi: Image resolution
        show_conservation: Whether to show conservation curve

    Returns:
        Path to generated file, or None if failed
    """
    try:
        import logomaker as lm
    except ImportError:
        logger.error("logomaker not installed. Install with: pip install logomaker")
        return None

    if not sequences:
        logger.warning("No sequences provided for logo")
        return None

    if color_scheme is None:
        color_scheme = DEFAULT_COLOR_SCHEME

    try:
        # Build PWM
        pwm_df = sequences_to_pwm(sequences)

        if pwm_df.empty:
            logger.warning("Could not build PWM from sequences")
            return None

        # Create figure
        fig, ax = plt.subplots(figsize=(max(8, len(pwm_df) * 0.2), 4))

        # Create logo
        logo = lm.Logo(
            pwm_df,
            ax=ax,
            shade_below=0.5,
            fade_below=0.5,
            font_name="DejaVu Sans",
            color_scheme=color_scheme,
        )

        # X-axis labels
        if center_position is not None:
            # Label relative to center
            x_labels = [str(i - center_position) for i in range(len(pwm_df))]
            ax.set_xticks(range(len(pwm_df)))
            ax.set_xticklabels(x_labels)
            ax.set_xlabel("Position relative to center")
        else:
            ax.set_xlabel("Position")

        ax.set_ylabel("Frequency")

        # Conservation curve on secondary axis
        if show_conservation:
            conservation = pwm_df.max(axis=1) * 100
            ax2 = ax.twinx()
            ax2.set_ylim(0, 100)
            ax2.set_ylabel("Conservation (%)")
            ax2.plot(
                range(len(pwm_df)),
                conservation,
                marker="o",
                markersize=3,
                linestyle="--",
                alpha=0.7,
                color="#4c72b0",
            )

        if title:
            ax.set_title(title)

        fig.tight_layout()

        # Save
        output_path = Path(output_path)
        fig.savefig(output_path, dpi=dpi, bbox_inches="tight")
        plt.close(fig)

        logger.info(f"Generated sequence logo: {output_path}")
        return output_path

    except Exception as e:
        logger.error(f"Failed to generate sequence logo: {e}")
        return None


def generate_logo_from_dataframe(
    df: pd.DataFrame,
    output_path: Path,
    title: str = "Hairpin Sequence Logo",
    include_flanks: bool = False,
    **kwargs,
) -> Optional[Path]:
    """
    Generate sequence logo from hairpin results DataFrame.

    Args:
        df: Results DataFrame with 'Hairpin' column
        output_path: Output file path
        title: Plot title
        include_flanks: Whether to include flanking sequences
        **kwargs: Additional arguments for generate_sequence_logo

    Returns:
        Path to generated file, or None if failed
    """
    if df.empty:
        logger.warning("Empty DataFrame for logo generation")
        return None

    if include_flanks and "Upstream" in df.columns and "Downstream" in df.columns:
        sequences = [
            f"{row.get('Upstream', '')}{row['Hairpin']}{row.get('Downstream', '')}"
            for _, row in df.iterrows()
        ]
    else:
        sequences = df["Hairpin"].tolist()

    # Filter to same-length sequences (required for logo)
    if sequences:
        target_len = len(sequences[0])
        sequences = [s for s in sequences if len(s) == target_len]

    if not sequences:
        logger.warning("No same-length sequences for logo")
        return None

    return generate_sequence_logo(sequences, output_path, title=title, **kwargs)


def save_pwm_tables(
    sequences: List[str],
    output_prefix: Path,
) -> None:
    """
    Save PWM and counts tables to TSV files.

    Args:
        sequences: List of equal-length sequences
        output_prefix: Prefix for output files (_PWM.tsv, _COUNTS.tsv)
    """
    if not sequences:
        return

    nucleotides = ["A", "C", "G", "T"]
    seq_len = len(sequences[0])

    # Calculate counts
    counts = np.zeros((seq_len, 4), dtype=int)
    for seq in sequences:
        for pos, base in enumerate(seq.upper()):
            if base in nucleotides:
                counts[pos, nucleotides.index(base)] += 1

    # Convert to DataFrames
    counts_df = pd.DataFrame(counts, columns=nucleotides)
    total = counts.sum(axis=1, keepdims=True)
    with np.errstate(divide="ignore", invalid="ignore"):
        pwm = counts / np.maximum(total, 1)
    pwm_df = pd.DataFrame(pwm, columns=nucleotides)

    # Add position column
    counts_df.insert(0, "Position", range(seq_len))
    pwm_df.insert(0, "Position", range(seq_len))

    # Save
    output_prefix = Path(output_prefix)
    counts_df.to_csv(
        output_prefix.with_name(f"{output_prefix.stem}_COUNTS.tsv"),
        sep="\t",
        index=False,
    )
    pwm_df.to_csv(
        output_prefix.with_name(f"{output_prefix.stem}_PWM.tsv"),
        sep="\t",
        index=False,
        float_format="%.4f",
    )

    logger.debug(f"Saved PWM tables: {output_prefix}")
