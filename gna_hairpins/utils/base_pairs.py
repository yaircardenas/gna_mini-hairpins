"""Base pair utilities: complements, wobble pairs, and mismatch counting."""

from typing import Tuple

# Standard Watson-Crick complements
COMPLEMENT_MAP = {
    "A": "T",
    "T": "A",
    "G": "C",
    "C": "G",
    "N": "N",
}

# Wobble pairs (non-Watson-Crick but thermodynamically stable)
# G-U (G-T in DNA) is the primary wobble pair
WOBBLE_PAIRS = frozenset([
    ("G", "T"),
    ("T", "G"),
    ("G", "U"),
    ("U", "G"),
])

# IUPAC ambiguity codes
AMBIGUITY_CODES = {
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


def reverse_complement(sequence: str) -> str:
    """
    Return the reverse complement of a DNA sequence.

    Args:
        sequence: DNA sequence string (uppercase)

    Returns:
        Reverse complement string
    """
    complement = []
    for base in sequence:
        complement.append(COMPLEMENT_MAP.get(base.upper(), "N"))
    return "".join(reversed(complement))


def is_watson_crick_pair(base1: str, base2: str) -> bool:
    """
    Check if two bases form a Watson-Crick pair.

    Args:
        base1: First base (A, T, G, C)
        base2: Second base (A, T, G, C)

    Returns:
        True if they form a Watson-Crick pair
    """
    b1, b2 = base1.upper(), base2.upper()
    return COMPLEMENT_MAP.get(b1) == b2


def is_wobble_pair(base1: str, base2: str) -> bool:
    """
    Check if two bases form a wobble pair (G-U/G-T).

    Args:
        base1: First base
        base2: Second base

    Returns:
        True if they form a wobble pair
    """
    return (base1.upper(), base2.upper()) in WOBBLE_PAIRS


def is_valid_pair(base1: str, base2: str, allow_wobble: bool = False) -> bool:
    """
    Check if two bases can form a valid base pair.

    Args:
        base1: First base
        base2: Second base
        allow_wobble: Whether to allow G-U wobble pairs

    Returns:
        True if they form a valid pair
    """
    if is_watson_crick_pair(base1, base2):
        return True
    if allow_wobble and is_wobble_pair(base1, base2):
        return True
    return False


def count_mismatches(
    stem: str,
    stem_complement: str,
    allow_wobble: bool = False
) -> Tuple[int, int]:
    """
    Count mismatches between a stem and its complement (reversed).

    The stem_complement should be in 5'->3' direction (not reversed).
    This function will reverse it for comparison.

    Args:
        stem: 5' stem sequence
        stem_complement: 3' stem sequence (5'->3' direction)
        allow_wobble: Whether to count wobble pairs as matches

    Returns:
        Tuple of (mismatch_count, wobble_count)
    """
    if len(stem) != len(stem_complement):
        raise ValueError("Stem and complement must have equal length")

    mismatches = 0
    wobbles = 0

    # Reverse the complement for 5'->3' / 3'->5' pairing
    rev_complement = stem_complement[::-1]

    for b1, b2 in zip(stem, rev_complement):
        if is_watson_crick_pair(b1, b2):
            continue
        elif is_wobble_pair(b1, b2):
            wobbles += 1
            if not allow_wobble:
                mismatches += 1
        else:
            mismatches += 1

    return mismatches, wobbles


def expand_ambiguous(sequence: str) -> list:
    """
    Expand a sequence with IUPAC ambiguity codes into all possible sequences.

    Warning: Can produce exponentially many sequences for highly ambiguous input.

    Args:
        sequence: DNA sequence with possible ambiguity codes

    Returns:
        List of all possible unambiguous sequences
    """
    if not sequence:
        return [""]

    first = sequence[0].upper()
    rest_expanded = expand_ambiguous(sequence[1:])

    if first in AMBIGUITY_CODES:
        possibilities = AMBIGUITY_CODES[first]
    elif first in "ACGT":
        possibilities = [first]
    else:
        possibilities = ["N"]

    result = []
    for base in possibilities:
        for suffix in rest_expanded:
            result.append(base + suffix)

    return result


def is_ambiguous(sequence: str) -> bool:
    """
    Check if a sequence contains IUPAC ambiguity codes.

    Args:
        sequence: DNA sequence

    Returns:
        True if sequence contains ambiguous bases
    """
    standard = set("ACGTN")
    return any(base.upper() not in standard for base in sequence)
