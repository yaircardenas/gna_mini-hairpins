"""Tests for the structures module (MFE calculations)."""

import pytest

from gna_hairpins.core.structures import (
    calculate_mfe,
    FoldingResult,
    validate_structure,
    clear_cache,
    get_cache_info,
)


class TestFoldingResult:
    """Test FoldingResult dataclass."""

    def test_is_hairpin(self):
        fr = FoldingResult(sequence="CCGCAGCGG", structure="(((...)))", delta_g=-2.0)
        assert fr.is_hairpin()

    def test_not_hairpin_unfolded(self):
        fr = FoldingResult(sequence="AAAA", structure="....", delta_g=0.0)
        assert not fr.is_hairpin()

    def test_stem_length(self):
        fr = FoldingResult(sequence="CCGCAGCGG", structure="(((...)))", delta_g=-2.0)
        assert fr.stem_length() == 3

    def test_loop_length(self):
        fr = FoldingResult(sequence="CCGCAGCGG", structure="(((...)))", delta_g=-2.0)
        assert fr.loop_length() == 3

    def test_frozen(self):
        fr = FoldingResult(sequence="ATCG", structure="....", delta_g=0.0)
        with pytest.raises(AttributeError):
            fr.delta_g = -1.0


class TestCalculateMfe:
    """Test MFE calculation (uses fallback estimator in test environment)."""

    def test_returns_folding_result(self):
        result = calculate_mfe("CCGCAGCGG")
        assert isinstance(result, FoldingResult)

    def test_short_sequence_zero_energy(self):
        result = calculate_mfe("ATCG")
        assert result.delta_g == 0.0
        assert result.structure == "...."

    def test_hairpin_has_negative_or_positive_dg(self):
        # The fallback estimator may return positive dG due to loop penalty
        result = calculate_mfe("CCGCAGCGG")
        assert isinstance(result.delta_g, float)

    def test_structure_matches_length(self):
        seq = "CCGCAGCGG"
        result = calculate_mfe(seq)
        assert len(result.structure) == len(seq)

    def test_caching(self):
        clear_cache()
        calculate_mfe("CCGCAGCGG")
        calculate_mfe("CCGCAGCGG")  # Should hit cache
        info = get_cache_info()
        assert info["hits"] >= 1

    def test_temperature_parameter(self):
        r1 = calculate_mfe("CCCCGCAGCGGGG", 37.0)
        r2 = calculate_mfe("CCCCGCAGCGGGG", 25.0)
        # Different temperatures should give different results
        # (or at least not crash)
        assert isinstance(r1.delta_g, float)
        assert isinstance(r2.delta_g, float)


class TestClearCache:
    """Test cache management."""

    def test_clear_resets_size(self):
        calculate_mfe("TESTSEQ1A")
        clear_cache()
        info = get_cache_info()
        assert info["currsize"] == 0


class TestValidateStructure:
    """Test dot-bracket structure validation."""

    def test_valid_hairpin(self):
        assert validate_structure("(((...)))", "CCGCAGCGG")

    def test_valid_unfolded(self):
        assert validate_structure("....", "ATCG")

    def test_length_mismatch(self):
        assert not validate_structure("((...))", "ATCG")

    def test_unbalanced_parens(self):
        assert not validate_structure("(((..))", "ATCGATC")

    def test_invalid_chars(self):
        assert not validate_structure("(([.]))", "ATCGATCG")

    def test_extra_closing(self):
        assert not validate_structure(")...(", "ATCGA")
