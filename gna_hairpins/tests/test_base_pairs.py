"""Tests for the base_pairs utility module."""

import pytest

from gna_hairpins.utils.base_pairs import (
    reverse_complement,
    is_watson_crick_pair,
    is_wobble_pair,
    is_valid_pair,
    count_mismatches,
    expand_ambiguous,
    is_ambiguous,
    COMPLEMENT_MAP,
)


class TestReverseComplement:
    """Test reverse complement calculation."""

    def test_basic(self):
        assert reverse_complement("ATCG") == "CGAT"

    def test_palindrome(self):
        assert reverse_complement("AATT") == "AATT"

    def test_single_base(self):
        assert reverse_complement("A") == "T"
        assert reverse_complement("G") == "C"

    def test_empty(self):
        assert reverse_complement("") == ""

    def test_lowercase(self):
        assert reverse_complement("atcg") == "CGAT"

    def test_unknown_base(self):
        # Unknown bases become N
        assert reverse_complement("AXG") == "CNT"

    def test_all_same(self):
        assert reverse_complement("AAAA") == "TTTT"
        assert reverse_complement("CCCC") == "GGGG"


class TestIsWatsonCrickPair:
    """Test Watson-Crick base pair detection."""

    def test_valid_pairs(self):
        assert is_watson_crick_pair("A", "T")
        assert is_watson_crick_pair("T", "A")
        assert is_watson_crick_pair("G", "C")
        assert is_watson_crick_pair("C", "G")

    def test_invalid_pairs(self):
        assert not is_watson_crick_pair("A", "A")
        assert not is_watson_crick_pair("G", "G")
        assert not is_watson_crick_pair("A", "C")
        assert not is_watson_crick_pair("G", "T")

    def test_case_insensitive(self):
        assert is_watson_crick_pair("a", "T")
        assert is_watson_crick_pair("g", "c")


class TestIsWobblePair:
    """Test wobble pair detection."""

    def test_gt_wobble(self):
        assert is_wobble_pair("G", "T")
        assert is_wobble_pair("T", "G")

    def test_gu_wobble(self):
        assert is_wobble_pair("G", "U")
        assert is_wobble_pair("U", "G")

    def test_not_wobble(self):
        assert not is_wobble_pair("A", "T")
        assert not is_wobble_pair("A", "C")
        assert not is_wobble_pair("C", "T")


class TestIsValidPair:
    """Test combined base pair validation."""

    def test_watson_crick_always_valid(self):
        assert is_valid_pair("A", "T")
        assert is_valid_pair("A", "T", allow_wobble=True)

    def test_wobble_only_when_allowed(self):
        assert not is_valid_pair("G", "T", allow_wobble=False)
        assert is_valid_pair("G", "T", allow_wobble=True)

    def test_mismatch_never_valid(self):
        assert not is_valid_pair("A", "A")
        assert not is_valid_pair("A", "A", allow_wobble=True)


class TestCountMismatches:
    """Test mismatch counting between stems."""

    def test_perfect_match(self):
        # stem=ATCG, complement=CGAT (5'->3'), reversed=TAGC
        # Actually count_mismatches reverses the complement internally
        mm, wb = count_mismatches("ATCG", "CGAT")
        assert mm == 0
        assert wb == 0

    def test_one_mismatch(self):
        # stem=ATCG, complement=CGAA -> reversed=AAGC
        # pos0: A vs A (not WC), pos1: T vs A (not WC), etc.
        # Let me think about this more carefully
        # stem    5' A T C G 3'
        # comp    5' C G A A 3' -> reversed: A A G C
        # pairs:     A-A T-A C-G G-C
        # A-A: mismatch, T-A: WC, C-G: WC, G-C: WC
        mm, wb = count_mismatches("ATCG", "CGAA")
        assert mm == 1
        assert wb == 0

    def test_wobble_pair(self):
        # stem=GTCG, complement=CGAT -> reversed: TAGC
        # G-T: wobble, T-A: WC, C-G: WC, G-C: WC
        mm, wb = count_mismatches("GTCG", "CGAT", allow_wobble=True)
        assert wb == 1
        assert mm == 0  # wobble counted as match when allowed

    def test_wobble_as_mismatch(self):
        mm, wb = count_mismatches("GTCG", "CGAT", allow_wobble=False)
        assert wb == 1
        assert mm == 1  # wobble counted as mismatch

    def test_unequal_length_raises(self):
        with pytest.raises(ValueError):
            count_mismatches("ATCG", "CGA")


class TestExpandAmbiguous:
    """Test IUPAC code expansion."""

    def test_standard_bases(self):
        result = expand_ambiguous("ACGT")
        assert result == ["ACGT"]

    def test_single_n(self):
        result = expand_ambiguous("N")
        assert set(result) == {"A", "C", "G", "T"}

    def test_gna_pattern(self):
        result = expand_ambiguous("GNA")
        assert set(result) == {"GAA", "GCA", "GGA", "GTA"}

    def test_r_code(self):
        result = expand_ambiguous("R")
        assert set(result) == {"A", "G"}

    def test_empty(self):
        assert expand_ambiguous("") == [""]

    def test_multiple_ambiguous(self):
        result = expand_ambiguous("RY")
        assert set(result) == {"AC", "AT", "GC", "GT"}


class TestIsAmbiguous:
    """Test ambiguity detection."""

    def test_standard_not_ambiguous(self):
        assert not is_ambiguous("ACGT")
        assert not is_ambiguous("ACGTN")  # N is in standard set

    def test_iupac_is_ambiguous(self):
        assert is_ambiguous("ACGTR")
        assert is_ambiguous("AYG")

    def test_empty(self):
        assert not is_ambiguous("")
