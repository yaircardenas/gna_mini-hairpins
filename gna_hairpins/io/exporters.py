"""Export results in various formats: TSV, BED, GFF3."""

from pathlib import Path
from typing import List, Optional
import logging

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from ..config import SearchConfig

logger = logging.getLogger("gna_hairpins.exporters")


def export_results(
    df: pd.DataFrame,
    sequences: List[SeqRecord],
    config: SearchConfig,
) -> None:
    """
    Export results in all configured formats.

    Args:
        df: Results DataFrame
        sequences: All input sequences
        config: Search configuration
    """
    out_dir = config.output.directory
    out_dir.mkdir(parents=True, exist_ok=True)

    # Export main results in each format
    for fmt in config.output.formats:
        if fmt == "tsv":
            export_tsv(df, out_dir / "hairpins.tsv")
        elif fmt == "bed":
            export_bed(df, out_dir / "hairpins.bed")
        elif fmt == "gff3":
            export_gff3(df, out_dir / "hairpins.gff3")

    # Always export frequency table
    if not df.empty:
        export_frequency_table(df, out_dir / "hairpin_frequency.tsv")

    # Export sequences without hairpins
    export_failed_sequences(df, sequences, out_dir / "sequences_without_hairpins.fasta")

    logger.info(f"Exported results to {out_dir}")


def export_tsv(
    df: pd.DataFrame,
    output_path: Path,
    columns: Optional[List[str]] = None,
) -> None:
    """
    Export results as tab-separated values.

    Args:
        df: Results DataFrame
        output_path: Output file path
        columns: Optional list of columns to include (None = all)
    """
    if df.empty:
        logger.warning("No data to export to TSV")
        # Write header only
        with open(output_path, "w", encoding="utf-8") as f:
            f.write("# No hairpins found\n")
        return

    export_df = df[columns] if columns else df
    export_df.to_csv(output_path, sep="\t", index=False)
    logger.debug(f"Exported TSV: {output_path}")


def export_bed(
    df: pd.DataFrame,
    output_path: Path,
    track_name: str = "gna_hairpins",
    track_description: str = "GNA Hairpin positions",
) -> None:
    """
    Export results in BED6 format.

    BED format (0-based, half-open):
    - chrom: Sequence name
    - chromStart: Start position (0-based)
    - chromEnd: End position (exclusive)
    - name: Hairpin sequence
    - score: Delta G (scaled to 0-1000)
    - strand: Always '+' for this analysis

    Args:
        df: Results DataFrame
        output_path: Output file path
        track_name: Track name for visualization
        track_description: Track description
    """
    if df.empty:
        logger.warning("No data to export to BED")
        with open(output_path, "w", encoding="utf-8") as f:
            f.write(f"# track name=\"{track_name}\" description=\"{track_description}\"\n")
        return

    with open(output_path, "w", encoding="utf-8") as f:
        # BED track header
        f.write(f"track name=\"{track_name}\" description=\"{track_description}\" useScore=1\n")

        for _, row in df.iterrows():
            chrom = row["Sequence_Name"]
            # BED is 0-based, Start_Position is already 0-based
            start = int(row["Start_Position"])
            # BED end is exclusive, End_Position is inclusive
            end = int(row["End_Position"]) + 1
            name = row["Hairpin"]
            # Scale delta_g to score (0-1000, more negative = higher score)
            delta_g = float(row["Delta_G"])
            # Map -10..0 kcal/mol to 1000..0
            score = max(0, min(1000, int(-delta_g * 100)))
            strand = "+"

            f.write(f"{chrom}\t{start}\t{end}\t{name}\t{score}\t{strand}\n")

    logger.debug(f"Exported BED: {output_path}")


def export_gff3(
    df: pd.DataFrame,
    output_path: Path,
    source: str = "gna_hairpins",
    feature_type: str = "hairpin",
) -> None:
    """
    Export results in GFF3 format.

    GFF3 format (1-based, closed):
    - seqid: Sequence name
    - source: Program name
    - type: Feature type
    - start: Start position (1-based)
    - end: End position (inclusive)
    - score: Delta G
    - strand: Always '+'
    - phase: '.' (not applicable)
    - attributes: Key=value pairs

    Args:
        df: Results DataFrame
        output_path: Output file path
        source: Source program name
        feature_type: GFF3 feature type
    """
    if df.empty:
        logger.warning("No data to export to GFF3")
        with open(output_path, "w", encoding="utf-8") as f:
            f.write("##gff-version 3\n")
        return

    with open(output_path, "w", encoding="utf-8") as f:
        # GFF3 header
        f.write("##gff-version 3\n")

        for idx, row in df.iterrows():
            seqid = row["Sequence_Name"]
            # GFF3 is 1-based, Start_Position is 0-based
            start = int(row["Start_Position"]) + 1
            # GFF3 end is inclusive
            end = int(row["End_Position"]) + 1
            score = f"{row['Delta_G']:.2f}"
            strand = "+"
            phase = "."

            # Build attributes
            attrs = []
            attrs.append(f"ID=hairpin_{idx}")
            attrs.append(f"Name={row['Hairpin']}")
            attrs.append(f"sequence={row['Hairpin']}")
            attrs.append(f"structure={row['Structure']}")
            attrs.append(f"loop={row['Loop']}")
            attrs.append(f"stem_size={row['Stem_Size']}")
            attrs.append(f"gc_content={row['GC_Content']:.1f}")

            if "Upstream" in row and row["Upstream"]:
                attrs.append(f"upstream={row['Upstream']}")
            if "Downstream" in row and row["Downstream"]:
                attrs.append(f"downstream={row['Downstream']}")

            attributes = ";".join(attrs)

            f.write(f"{seqid}\t{source}\t{feature_type}\t{start}\t{end}\t{score}\t{strand}\t{phase}\t{attributes}\n")

    logger.debug(f"Exported GFF3: {output_path}")


def export_frequency_table(
    df: pd.DataFrame,
    output_path: Path,
) -> None:
    """
    Export hairpin frequency table.

    Args:
        df: Results DataFrame
        output_path: Output file path
    """
    if df.empty:
        return

    freq = df["Hairpin"].value_counts().reset_index()
    freq.columns = ["Hairpin", "Frequency"]

    # Add average delta_g per hairpin
    avg_dg = df.groupby("Hairpin")["Delta_G"].mean()
    freq["Avg_Delta_G"] = freq["Hairpin"].map(avg_dg).round(2)

    freq.to_csv(output_path, sep="\t", index=False)
    logger.debug(f"Exported frequency table: {output_path}")


def export_failed_sequences(
    df: pd.DataFrame,
    sequences: List[SeqRecord],
    output_path: Path,
) -> None:
    """
    Export sequences that have no hairpins.

    Args:
        df: Results DataFrame
        sequences: All input sequences
        output_path: Output FASTA file path
    """
    if df.empty:
        found_ids = set()
    else:
        found_ids = set(df["Sequence_Name"].unique())

    failed = [seq for seq in sequences if seq.id not in found_ids]

    if failed:
        with open(output_path, "w", encoding="utf-8") as f:
            SeqIO.write(failed, f, "fasta")
        logger.debug(f"Exported {len(failed)} sequences without hairpins")
    else:
        # Create empty file
        output_path.touch()
        logger.debug("All sequences have hairpins")


def export_alignment_for_logo(
    df: pd.DataFrame,
    output_path: Path,
    include_flanks: bool = True,
) -> None:
    """
    Export hairpin sequences in FASTA format for sequence logo generation.

    Args:
        df: Results DataFrame
        output_path: Output FASTA file path
        include_flanks: Whether to include flanking regions
    """
    if df.empty:
        return

    with open(output_path, "w", encoding="utf-8") as f:
        for idx, row in df.iterrows():
            if include_flanks:
                seq = f"{row.get('Upstream', '')}{row['Hairpin']}{row.get('Downstream', '')}"
            else:
                seq = row["Hairpin"]

            header = f">{row['Sequence_Name']}_{row['Start_Position']}"
            f.write(f"{header}\n{seq}\n")

    logger.debug(f"Exported {len(df)} sequences for logo: {output_path}")
