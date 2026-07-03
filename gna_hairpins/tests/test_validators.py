"""Tests for the validators module."""

import pytest
from pathlib import Path

from gna_hairpins.core.validators import (
    validate_sequence,
    validate_fasta,
    resolve_ambiguous_base,
    mask_ambiguous_regions,
    get_search_region,
    SequenceInfo,
)


class TestValidateSequence:
    """Test sequence validation."""

    def test_valid_sequence(self):
        result = validate_sequence("ATCGATCGATCG", "test", min_length=5)
        assert result.valid
        assert result.length == 12
        assert not result.has_ambiguous

    def test_sequence_with_ambiguous(self):
        result = validate_sequence("ATCNGATCGATCG", "test", allow_ambiguous=True, min_length=5)
        assert result.valid
        assert result.has_ambiguous
        assert 3 in result.ambiguous_positions

    def test_sequence_reject_ambiguous(self):
        result = validate_sequence("ATCXGATCGATCG", "test", allow_ambiguous=False, min_length=5)
        assert not result.valid
        assert "Invalid characters" in result.error_message

    def test_sequence_too_short(self):
        result = validate_sequence("ATCG", "test", min_length=10)
        assert not result.valid
        assert "too short" in result.error_message

    def test_sequence_too_long(self):
        result = validate_sequence("ATCGATCGATCG", "test", max_length=5)
        assert not result.valid
        assert "too long" in result.error_message

    def test_gc_content_calculation(self):
        result = validate_sequence("GCGCGCGCGC", "test", min_length=5)  # 100% GC
        assert result.valid
        assert result.gc_content == 100.0

        result = validate_sequence("ATATATATAT", "test", min_length=5)  # 0% GC
        assert result.gc_content == 0.0

        result = validate_sequence("ATGCGATCGA", "test", min_length=5)  # 50% GC (5 GC, 5 AT)
        assert result.gc_content == 50.0


class TestValidateFasta:
    """Test FASTA file validation."""

    def test_validate_valid_fasta(self, sample_fasta_file):
        result = validate_fasta(sample_fasta_file)
        assert result.valid
        assert len(result.errors) == 0
        assert result.num_sequences > 0

    def test_validate_missing_file(self, tmp_path):
        result = validate_fasta(tmp_path / "nonexistent.fas")
        assert not result.valid
        assert "not found" in result.errors[0].lower()

    def test_validate_empty_file(self, tmp_path):
        empty = tmp_path / "empty.fas"
        empty.write_text("")
        result = validate_fasta(empty)
        assert not result.valid
        assert any("no sequences" in e.lower() for e in result.errors)


class TestResolveAmbiguousBase:
    """Test IUPAC ambiguity code resolution."""

    def test_standard_bases(self):
        assert resolve_ambiguous_base("A") == ["A"]
        assert resolve_ambiguous_base("C") == ["C"]
        assert resolve_ambiguous_base("G") == ["G"]
        assert resolve_ambiguous_base("T") == ["T"]

    def test_ambiguous_r(self):
        result = resolve_ambiguous_base("R")
        assert set(result) == {"A", "G"}

    def test_ambiguous_y(self):
        result = resolve_ambiguous_base("Y")
        assert set(result) == {"C", "T"}

    def test_ambiguous_n(self):
        result = resolve_ambiguous_base("N")
        assert set(result) == {"A", "C", "G", "T"}

    def test_lowercase(self):
        assert resolve_ambiguous_base("a") == ["A"]
        assert resolve_ambiguous_base("r") == ["A", "G"]


class TestMaskAmbiguousRegions:
    """Test masking of ambiguous bases."""

    def test_no_ambiguous(self):
        assert mask_ambiguous_regions("ATCG") == "ATCG"

    def test_with_n(self):
        assert mask_ambiguous_regions("ATNCG") == "ATNCG"  # N stays as N

    def test_with_ambiguous(self):
        assert mask_ambiguous_regions("ATRCG") == "ATNCG"

    def test_custom_mask(self):
        assert mask_ambiguous_regions("ATRCG", mask_char="X") == "ATXCG"

    def test_lowercase_input(self):
        assert mask_ambiguous_regions("atcg") == "ATCG"


class TestGetSearchRegion:
    """Test position-based sequence extraction."""

    def test_full_sequence(self):
        seq = "ABCDEFGHIJ"
        region, offset = get_search_region(seq)
        assert region == seq
        assert offset == 0

    def test_first_n(self):
        seq = "ABCDEFGHIJ"
        region, offset = get_search_region(seq, first_n=5)
        assert region == "ABCDE"
        assert offset == 0

    def test_last_n(self):
        seq = "ABCDEFGHIJ"
        region, offset = get_search_region(seq, last_n=5)
        assert region == "FGHIJ"
        assert offset == 5

    def test_first_n_exceeds_length(self):
        seq = "ABC"
        region, offset = get_search_region(seq, first_n=10)
        assert region == "ABC"
        assert offset == 0

    def test_last_n_exceeds_length(self):
        seq = "ABC"
        region, offset = get_search_region(seq, last_n=10)
        assert region == "ABC"
        assert offset == 0
