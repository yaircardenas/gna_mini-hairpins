"""FASTA and sequence validation utilities."""

from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional, Tuple, Iterator, Set
import logging

logger = logging.getLogger("gna_hairpins.validators")

# Valid nucleotides
STANDARD_NUCLEOTIDES = set("ACGT")
EXTENDED_NUCLEOTIDES = set("ACGTNRYSWKMBDHV")  # IUPAC codes


@dataclass
class SequenceInfo:
    """Information about a validated sequence."""
    id: str
    length: int
    has_ambiguous: bool
    ambiguous_positions: List[int]
    gc_content: float
    valid: bool
    error_message: Optional[str] = None


@dataclass
class FastaValidationResult:
    """Result of FASTA file validation."""
    valid: bool
    num_sequences: int
    sequence_infos: List[SequenceInfo]
    errors: List[str]
    warnings: List[str]


def validate_sequence(
    sequence: str,
    seq_id: str = "unknown",
    allow_ambiguous: bool = True,
    min_length: int = 10,
    max_length: Optional[int] = None,
) -> SequenceInfo:
    """
    Validate a single DNA sequence.

    Args:
        sequence: DNA sequence string
        seq_id: Sequence identifier
        allow_ambiguous: Whether to allow IUPAC ambiguity codes
        min_length: Minimum allowed sequence length
        max_length: Maximum allowed sequence length (None = no limit)

    Returns:
        SequenceInfo with validation results
    """
    sequence = sequence.upper()
    length = len(sequence)

    # Check length
    if length < min_length:
        return SequenceInfo(
            id=seq_id,
            length=length,
            has_ambiguous=False,
            ambiguous_positions=[],
            gc_content=0.0,
            valid=False,
            error_message=f"Sequence too short ({length} < {min_length})",
        )

    if max_length and length > max_length:
        return SequenceInfo(
            id=seq_id,
            length=length,
            has_ambiguous=False,
            ambiguous_positions=[],
            gc_content=0.0,
            valid=False,
            error_message=f"Sequence too long ({length} > {max_length})",
        )

    # Check for invalid characters
    valid_chars = EXTENDED_NUCLEOTIDES if allow_ambiguous else STANDARD_NUCLEOTIDES
    ambiguous_positions = []
    invalid_chars = set()

    for i, char in enumerate(sequence):
        if char not in valid_chars:
            invalid_chars.add(char)
        elif char not in STANDARD_NUCLEOTIDES:
            ambiguous_positions.append(i)

    if invalid_chars:
        return SequenceInfo(
            id=seq_id,
            length=length,
            has_ambiguous=bool(ambiguous_positions),
            ambiguous_positions=ambiguous_positions,
            gc_content=0.0,
            valid=False,
            error_message=f"Invalid characters: {', '.join(sorted(invalid_chars))}",
        )

    # Calculate GC content (excluding ambiguous bases)
    gc_count = sequence.count("G") + sequence.count("C")
    at_count = sequence.count("A") + sequence.count("T")
    total = gc_count + at_count
    gc_content = (gc_count / total * 100) if total > 0 else 0.0

    return SequenceInfo(
        id=seq_id,
        length=length,
        has_ambiguous=bool(ambiguous_positions),
        ambiguous_positions=ambiguous_positions,
        gc_content=gc_content,
        valid=True,
    )


def validate_fasta(
    fasta_path: Path,
    allow_ambiguous: bool = True,
    min_length: int = 10,
    max_length: Optional[int] = None,
) -> FastaValidationResult:
    """
    Validate a FASTA file.

    Args:
        fasta_path: Path to FASTA file
        allow_ambiguous: Whether to allow IUPAC ambiguity codes
        min_length: Minimum sequence length
        max_length: Maximum sequence length

    Returns:
        FastaValidationResult with validation details
    """
    errors = []
    warnings = []
    sequence_infos = []

    if not fasta_path.exists():
        return FastaValidationResult(
            valid=False,
            num_sequences=0,
            sequence_infos=[],
            errors=[f"File not found: {fasta_path}"],
            warnings=[],
        )

    try:
        from Bio import SeqIO

        seen_ids: Set[str] = set()
        num_sequences = 0

        for record in SeqIO.parse(str(fasta_path), "fasta"):
            num_sequences += 1
            seq_id = record.id
            sequence = str(record.seq).upper()

            # Check for duplicate IDs
            if seq_id in seen_ids:
                warnings.append(f"Duplicate sequence ID: {seq_id}")
            seen_ids.add(seq_id)

            # Validate sequence
            info = validate_sequence(
                sequence,
                seq_id=seq_id,
                allow_ambiguous=allow_ambiguous,
                min_length=min_length,
                max_length=max_length,
            )
            sequence_infos.append(info)

            if not info.valid:
                errors.append(f"{seq_id}: {info.error_message}")
            elif info.has_ambiguous:
                warnings.append(
                    f"{seq_id}: Contains {len(info.ambiguous_positions)} ambiguous bases"
                )

        if num_sequences == 0:
            errors.append("No sequences found in file")

        return FastaValidationResult(
            valid=len(errors) == 0,
            num_sequences=num_sequences,
            sequence_infos=sequence_infos,
            errors=errors,
            warnings=warnings,
        )

    except Exception as e:
        return FastaValidationResult(
            valid=False,
            num_sequences=0,
            sequence_infos=[],
            errors=[f"Error reading FASTA: {e}"],
            warnings=[],
        )


def resolve_ambiguous_base(base: str) -> List[str]:
    """
    Resolve an IUPAC ambiguity code to possible bases.

    Args:
        base: Single character (possibly ambiguous)

    Returns:
        List of possible standard bases (A, C, G, T)
    """
    ambiguity_map = {
        "A": ["A"],
        "C": ["C"],
        "G": ["G"],
        "T": ["T"],
        "R": ["A", "G"],
        "Y": ["C", "T"],
        "S": ["G", "C"],
        "W": ["A", "T"],
        "K": ["G", "T"],
        "M": ["A", "C"],
        "B": ["C", "G", "T"],
        "D": ["A", "G", "T"],
        "H": ["A", "C", "T"],
        "V": ["A", "C", "G"],
        "N": ["A", "C", "G", "T"],
    }
    return ambiguity_map.get(base.upper(), ["N"])


def mask_ambiguous_regions(
    sequence: str,
    mask_char: str = "N",
) -> str:
    """
    Replace ambiguous bases with a mask character.

    Args:
        sequence: DNA sequence
        mask_char: Character to use for masking

    Returns:
        Sequence with ambiguous bases masked
    """
    result = []
    for char in sequence.upper():
        if char in STANDARD_NUCLEOTIDES:
            result.append(char)
        else:
            result.append(mask_char)
    return "".join(result)


def get_search_regions(
    sequence: str,
    first_n: Optional[int] = None,
    last_n: Optional[int] = None,
) -> List[Tuple[str, int]]:
    """
    Extract regions of sequence to search based on position filters.

    Returns a list of (region_string, offset) tuples so both ends can be
    searched independently when first_n and last_n are both specified.

    Args:
        sequence: Full sequence
        first_n: If set, search first N nucleotides
        last_n: If set, search last N nucleotides

    Returns:
        List of (search_region, offset) tuples
    """
    seq_len = len(sequence)

    if first_n is not None and last_n is not None:
        first_end = min(first_n, seq_len)
        last_start = max(0, seq_len - last_n)
        if first_end >= last_start:
            # Regions overlap or cover everything, use whole sequence
            return [(sequence, 0)]
        else:
            # Return both regions
            return [
                (sequence[:first_end], 0),
                (sequence[last_start:], last_start),
            ]

    if first_n is not None:
        end = min(first_n, seq_len)
        return [(sequence[:end], 0)]

    if last_n is not None:
        start = max(0, seq_len - last_n)
        return [(sequence[start:], start)]

    return [(sequence, 0)]


def get_search_region(
    sequence: str,
    first_n: Optional[int] = None,
    last_n: Optional[int] = None,
) -> Tuple[str, int]:
    """
    Extract the region of sequence to search based on position filters.

    For backward compatibility. Returns only the first region.
    Use get_search_regions() for multi-region support.

    Args:
        sequence: Full sequence
        first_n: If set, only return first N nucleotides
        last_n: If set, only return last N nucleotides

    Returns:
        Tuple of (search_region, offset) where offset is the position
        of the first base of search_region in the original sequence
    """
    regions = get_search_regions(sequence, first_n, last_n)
    return regions[0]
