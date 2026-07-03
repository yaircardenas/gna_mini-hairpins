"""ViennaRNA wrapper with caching for thermodynamic calculations."""

from dataclasses import dataclass
from functools import lru_cache
from typing import Optional, Tuple
import logging

logger = logging.getLogger("gna_hairpins.structures")

# Try to import ViennaRNA
try:
    import RNA
    VIENNARNA_AVAILABLE = True
except ImportError:
    VIENNARNA_AVAILABLE = False
    logger.warning(
        "ViennaRNA (RNA module) not available. "
        "Thermodynamic calculations will use estimates."
    )


@dataclass(frozen=True)
class FoldingResult:
    """Result of RNA/DNA folding calculation."""
    sequence: str
    structure: str
    delta_g: float
    temperature: float = 37.0

    def is_hairpin(self) -> bool:
        """Check if structure forms a hairpin (has paired and unpaired regions)."""
        return "(" in self.structure and "." in self.structure

    def stem_length(self) -> int:
        """Calculate the length of the stem (paired region)."""
        return self.structure.count("(")

    def loop_length(self) -> int:
        """Calculate the length of the loop (unpaired central region)."""
        # Find central unpaired region
        first_close = self.structure.find(")")
        if first_close == -1:
            return len(self.structure)
        # Count dots before first closing paren
        last_open = self.structure.rfind("(", 0, first_close)
        if last_open == -1:
            return 0
        return first_close - last_open - 1


@lru_cache(maxsize=10000)
def calculate_mfe(
    sequence: str,
    temperature: float = 37.0,
) -> FoldingResult:
    """
    Calculate minimum free energy structure for a sequence.

    Uses ViennaRNA if available, otherwise estimates based on base pairs.

    Args:
        sequence: DNA/RNA sequence (will be treated as RNA internally)
        temperature: Temperature in Celsius

    Returns:
        FoldingResult with structure and delta_g
    """
    sequence = sequence.upper()

    if VIENNARNA_AVAILABLE:
        return _calculate_mfe_vienna(sequence, temperature)
    else:
        return _estimate_mfe(sequence, temperature)


def _calculate_mfe_vienna(
    sequence: str,
    temperature: float,
) -> FoldingResult:
    """Calculate MFE using ViennaRNA library."""
    # ViennaRNA uses RNA, so convert T to U if needed
    # Actually, ViennaRNA handles DNA with dna_parameters
    # For simplicity, we'll use default RNA parameters

    # Set temperature
    RNA.cvar.temperature = temperature

    # Create fold compound
    fc = RNA.fold_compound(sequence)

    # Calculate MFE
    structure, delta_g = fc.mfe()

    return FoldingResult(
        sequence=sequence,
        structure=structure,
        delta_g=delta_g,
        temperature=temperature,
    )


def _estimate_mfe(
    sequence: str,
    temperature: float,
) -> FoldingResult:
    """
    Estimate MFE without ViennaRNA (fallback).

    Uses a simplified nearest-neighbor model for DNA hairpins:
    - Stacking energies for base pair steps (SantaLucia 1998)
    - Loop initiation penalty
    - Temperature correction

    More accurate than the previous GC-fraction estimate, but still
    approximate. Install ViennaRNA for publication-quality results.
    """
    logger.debug(f"Using estimated MFE for {sequence[:20]}...")

    length = len(sequence)

    if length < 7:  # Minimum hairpin (2bp stem + 3nt loop)
        return FoldingResult(
            sequence=sequence,
            structure="." * length,
            delta_g=0.0,
            temperature=temperature,
        )

    # Nearest-neighbor stacking energies (kcal/mol) at 37°C for DNA
    # From SantaLucia (1998) unified parameters
    # Key: 5'XY3'/3'X'Y'5' as "XY"
    STACKING_DG = {
        "AA": -1.0, "AT": -0.88, "AG": -1.28, "AC": -1.44,
        "TA": -0.58, "TT": -1.0,  "TG": -1.45, "TC": -1.30,
        "GA": -1.30, "GT": -1.44, "GG": -1.84, "GC": -2.17,
        "CA": -1.45, "CT": -1.28, "CG": -2.24, "CC": -1.84,
    }

    # Loop initiation penalty (kcal/mol) by loop size
    LOOP_PENALTY = {
        3: 5.4,
        4: 4.9,
        5: 5.0,
        6: 5.2,
        7: 5.5,
        8: 5.7,
    }

    # Assume hairpin: stem_size bp stem + central loop
    # Try to detect loop size from sequence structure
    stem_size = (length - 3) // 2
    loop_size = length - 2 * stem_size

    if stem_size < 2:
        return FoldingResult(
            sequence=sequence,
            structure="." * length,
            delta_g=0.0,
            temperature=temperature,
        )

    # Calculate stacking energy for the stem
    stem_5 = sequence[:stem_size]
    stem_3 = sequence[stem_size + loop_size:][::-1]  # Reverse the 3' stem

    from ..utils.base_pairs import COMPLEMENT_MAP

    dg_stack = 0.0
    valid_pairs = 0
    for i in range(stem_size - 1):
        b1 = stem_5[i]
        b2 = stem_5[i + 1]
        dinuc = b1 + b2
        if dinuc in STACKING_DG:
            # Check if both positions actually form valid pairs
            comp1 = COMPLEMENT_MAP.get(b1, "")
            comp2 = COMPLEMENT_MAP.get(b2, "")
            if i < len(stem_3) and i + 1 < len(stem_3):
                if stem_3[i] == comp1 and stem_3[i + 1] == comp2:
                    dg_stack += STACKING_DG[dinuc]
                    valid_pairs += 1

    if valid_pairs == 0:
        # No valid base pairs found
        return FoldingResult(
            sequence=sequence,
            structure="." * length,
            delta_g=0.0,
            temperature=temperature,
        )

    # Loop penalty
    loop_pen = LOOP_PENALTY.get(loop_size, 5.4 + 1.75 * 1.987e-3 * (temperature + 273.15) *
                                 (2.303 * (loop_size / 3.0 if loop_size > 3 else 0)))

    # Temperature correction (simplified)
    # dG(T) ≈ dG(37) * (T + 273.15) / 310.15
    temp_factor = (temperature + 273.15) / 310.15

    estimated_dg = (dg_stack + loop_pen) * temp_factor
    # The loop penalty makes dG positive; the net dG for a stable hairpin
    # should be negative. Re-calculate properly:
    # dG_total = dG_stacking (negative) + dG_loop_initiation (positive)
    estimated_dg = dg_stack * temp_factor + loop_pen

    # For mini-hairpins like GNA type, the loop penalty is typically
    # compensated by extra stability. Apply a correction for triloops.
    if loop_size == 3:
        # Known stable triloops get a bonus (GNA, GNRA-like)
        loop_seq = sequence[stem_size:stem_size + loop_size]
        if loop_seq[0] == "G" and loop_seq[2] == "A":
            estimated_dg -= 4.5  # GNA triloop bonus for the fallback model

    # Generate structure string
    structure = "(" * stem_size + "." * loop_size + ")" * stem_size

    return FoldingResult(
        sequence=sequence,
        structure=structure[:length],
        delta_g=round(estimated_dg, 2),
        temperature=temperature,
    )


def clear_cache() -> None:
    """Clear the MFE calculation cache."""
    calculate_mfe.cache_clear()
    logger.debug("MFE cache cleared")


def get_cache_info() -> dict:
    """Get cache statistics."""
    info = calculate_mfe.cache_info()
    return {
        "hits": info.hits,
        "misses": info.misses,
        "maxsize": info.maxsize,
        "currsize": info.currsize,
    }


def validate_structure(structure: str, sequence: str) -> bool:
    """
    Validate that a structure is compatible with a sequence.

    Args:
        structure: Dot-bracket structure
        sequence: Nucleotide sequence

    Returns:
        True if structure is valid for sequence
    """
    if len(structure) != len(sequence):
        return False

    # Check balanced parentheses
    depth = 0
    for char in structure:
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth < 0:
                return False
        elif char != ".":
            return False

    return depth == 0
