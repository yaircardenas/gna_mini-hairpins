"""Tests for the FASTA streaming module."""

import pytest
from pathlib import Path

from gna_hairpins.io.fasta import (
    stream_fasta,
    count_sequences,
    get_sequence_ids,
    extract_region,
    FastaRecord,
)


@pytest.fixture
def fasta_file(tmp_path):
    """Create a test FASTA file."""
    content = """>Seq1 First sequence
ATCGATCGATCG
>Seq2 Second sequence
GCGCGCGCGCGC
>Seq3 Third sequence
AAAAAAAAAA
"""
    path = tmp_path / "test.fasta"
    path.write_text(content)
    return path


@pytest.fixture
def multiline_fasta(tmp_path):
    """FASTA with multiline sequences."""
    content = """>MultiLine
ATCGATCG
GCGCGCGC
TTTTAAAA
"""
    path = tmp_path / "multiline.fasta"
    path.write_text(content)
    return path


class TestStreamFasta:
    """Test streaming FASTA reader."""

    def test_reads_all_records(self, fasta_file):
        records = list(stream_fasta(fasta_file))
        assert len(records) == 3

    def test_record_fields(self, fasta_file):
        records = list(stream_fasta(fasta_file))
        assert records[0].id == "Seq1"
        assert records[0].description == "First sequence"
        assert records[0].sequence == "ATCGATCGATCG"

    def test_uppercase(self, tmp_path):
        path = tmp_path / "lower.fasta"
        path.write_text(">Seq1\natcgatcg\n")
        records = list(stream_fasta(path, uppercase=True))
        assert records[0].sequence == "ATCGATCG"

    def test_min_length_filter(self, fasta_file):
        records = list(stream_fasta(fasta_file, min_length=11))
        assert len(records) == 2  # Seq3 has only 10

    def test_max_length_filter(self, fasta_file):
        records = list(stream_fasta(fasta_file, max_length=10))
        assert len(records) == 1  # Only Seq3

    def test_id_filter(self, fasta_file):
        records = list(stream_fasta(fasta_file, id_filter=lambda x: x == "Seq2"))
        assert len(records) == 1
        assert records[0].id == "Seq2"

    def test_multiline_sequence(self, multiline_fasta):
        records = list(stream_fasta(multiline_fasta))
        assert len(records) == 1
        assert records[0].sequence == "ATCGATCGGCGCGCGCTTTTAAAA"

    def test_empty_file(self, tmp_path):
        path = tmp_path / "empty.fasta"
        path.write_text("")
        records = list(stream_fasta(path))
        assert len(records) == 0

    def test_record_length_property(self, fasta_file):
        records = list(stream_fasta(fasta_file))
        assert records[0].length == 12


class TestCountSequences:
    """Test sequence counting."""

    def test_count(self, fasta_file):
        assert count_sequences(fasta_file) == 3

    def test_empty_file(self, tmp_path):
        path = tmp_path / "empty.fasta"
        path.write_text("")
        assert count_sequences(path) == 0


class TestGetSequenceIds:
    """Test ID extraction."""

    def test_get_ids(self, fasta_file):
        ids = get_sequence_ids(fasta_file)
        assert ids == ["Seq1", "Seq2", "Seq3"]


class TestExtractRegion:
    """Test region extraction."""

    def test_full_sequence(self):
        assert extract_region("ABCDEFGHIJ") == "ABCDEFGHIJ"

    def test_first_n(self):
        assert extract_region("ABCDEFGHIJ", first_n=5) == "ABCDE"

    def test_last_n(self):
        assert extract_region("ABCDEFGHIJ", last_n=3) == "HIJ"

    def test_both_non_overlapping(self):
        result = extract_region("ABCDEFGHIJ", first_n=3, last_n=3)
        assert result == "ABCHIJ"

    def test_both_overlapping(self):
        result = extract_region("ABCDE", first_n=3, last_n=3)
        assert result == "ABCDE"
