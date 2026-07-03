"""Efficient FASTA streaming with validation and filtering."""

from dataclasses import dataclass
from pathlib import Path
from typing import Iterator, Optional, List, Callable
import logging

logger = logging.getLogger("gna_hairpins.fasta")


@dataclass
class FastaRecord:
    """A simple FASTA record."""
    id: str
    description: str
    sequence: str

    @property
    def length(self) -> int:
        return len(self.sequence)


def stream_fasta(
    fasta_path: Path,
    uppercase: bool = True,
    skip_invalid: bool = True,
    min_length: Optional[int] = None,
    max_length: Optional[int] = None,
    id_filter: Optional[Callable[[str], bool]] = None,
) -> Iterator[FastaRecord]:
    """
    Stream FASTA records from a file without loading all into memory.

    This is a pure Python implementation that doesn't require BioPython.
    For BioPython integration, use BioPython's SeqIO directly.

    Args:
        fasta_path: Path to FASTA file
        uppercase: Convert sequences to uppercase
        skip_invalid: Skip records with invalid characters
        min_length: Minimum sequence length (None = no minimum)
        max_length: Maximum sequence length (None = no maximum)
        id_filter: Optional function to filter by ID

    Yields:
        FastaRecord objects
    """
    fasta_path = Path(fasta_path)
    valid_chars = set("ACGTNRYSWKMBDHV")

    current_id = None
    current_desc = ""
    current_seq_parts: List[str] = []

    def emit_record():
        """Process and yield the current record if valid."""
        if current_id is None:
            return None

        sequence = "".join(current_seq_parts)
        if uppercase:
            sequence = sequence.upper()

        # Length filters
        if min_length and len(sequence) < min_length:
            logger.debug(f"Skipping {current_id}: too short ({len(sequence)} < {min_length})")
            return None
        if max_length and len(sequence) > max_length:
            logger.debug(f"Skipping {current_id}: too long ({len(sequence)} > {max_length})")
            return None

        # ID filter
        if id_filter and not id_filter(current_id):
            logger.debug(f"Skipping {current_id}: filtered by ID")
            return None

        # Validate characters
        if skip_invalid:
            invalid = set(sequence.upper()) - valid_chars
            if invalid:
                logger.warning(f"Skipping {current_id}: invalid characters {invalid}")
                return None

        return FastaRecord(
            id=current_id,
            description=current_desc,
            sequence=sequence,
        )

    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.rstrip("\n\r")

            if not line:
                continue

            if line.startswith(">"):
                # Emit previous record
                record = emit_record()
                if record is not None:
                    yield record

                # Parse header
                header = line[1:].strip()
                parts = header.split(None, 1)
                current_id = parts[0] if parts else ""
                current_desc = parts[1] if len(parts) > 1 else ""
                current_seq_parts = []

            else:
                # Sequence line
                current_seq_parts.append(line.strip())

        # Emit last record
        record = emit_record()
        if record is not None:
            yield record


def count_sequences(fasta_path: Path) -> int:
    """
    Count sequences in a FASTA file without loading into memory.

    Args:
        fasta_path: Path to FASTA file

    Returns:
        Number of sequences
    """
    count = 0
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                count += 1
    return count


def get_sequence_ids(fasta_path: Path) -> List[str]:
    """
    Get all sequence IDs from a FASTA file.

    Args:
        fasta_path: Path to FASTA file

    Returns:
        List of sequence IDs
    """
    ids = []
    with open(fasta_path, "r", encoding="utf-8") as f:
        for line in f:
            if line.startswith(">"):
                header = line[1:].strip()
                seq_id = header.split(None, 1)[0] if header else ""
                ids.append(seq_id)
    return ids


def extract_region(
    sequence: str,
    first_n: Optional[int] = None,
    last_n: Optional[int] = None,
) -> str:
    """
    Extract a region from a sequence.

    Args:
        sequence: Full sequence
        first_n: Take first N nucleotides
        last_n: Take last N nucleotides

    Returns:
        Extracted region
    """
    if first_n is not None and last_n is not None:
        # Return both ends (may overlap)
        first_part = sequence[:first_n]
        last_part = sequence[-last_n:] if last_n <= len(sequence) else sequence
        if first_n + last_n >= len(sequence):
            return sequence
        return first_part + last_part
    elif first_n is not None:
        return sequence[:first_n]
    elif last_n is not None:
        return sequence[-last_n:] if last_n <= len(sequence) else sequence
    return sequence
