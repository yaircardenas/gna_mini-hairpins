"""Tests for the core search module."""

import pytest
from pathlib import Path

from gna_hairpins.core.search import (
    find_hairpins_in_sequence,
    run_hairpin_search,
    calculate_gc_content,
    calculate_tm_wallace,
)
from gna_hairpins.config import SearchConfig, StemConfig, LoopConfig, ThermodynamicsConfig
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq


class TestCalculations:
    """Test helper calculation functions."""

    def test_gc_content_100_percent(self):
        assert calculate_gc_content("GCGCGC") == 100.0

    def test_gc_content_0_percent(self):
        assert calculate_gc_content("ATATAT") == 0.0

    def test_gc_content_50_percent(self):
        assert calculate_gc_content("ATGC") == 50.0

    def test_gc_content_empty(self):
        assert calculate_gc_content("") == 0.0

    def test_tm_wallace_short_seq(self):
        # Tm = 2(A+T) + 4(G+C)
        # ATGC: 2*2 + 4*2 = 12
        assert calculate_tm_wallace("ATGC") == 12

    def test_tm_wallace_gc_rich(self):
        # GCGCGC: 2*0 + 4*6 = 24
        assert calculate_tm_wallace("GCGCGC") == 24


class TestFindHairpinsInSequence:
    """Test hairpin finding in individual sequences."""

    def test_find_simple_hairpin(self):
        """Test finding a hairpin: GC + GCA + GC -> GCGCAGC.

        GC is the stem (2bp), GCA is the loop.
        reverse_complement("GC") = "GC", so stem matches.
        """
        seq = SeqRecord(Seq("AAAGCGCAGCTTTT"), id="test")
        config = SearchConfig(
            stem=StemConfig(min_size=2, max_size=4),
            loop=LoopConfig(sequences=["GCA"]),
            thermodynamics=ThermodynamicsConfig(max_delta_g=0.0),
        )

        results = find_hairpins_in_sequence(seq, config)

        assert len(results) >= 1
        hairpins = [r.hairpin for r in results]
        assert any("GCA" in h for h in hairpins)

    def test_no_hairpin_in_poly_a(self):
        """Test that no hairpins are found in poly-A sequence."""
        seq = SeqRecord(Seq("AAAAAAAAAAAAAAAA"), id="test")
        config = SearchConfig()

        results = find_hairpins_in_sequence(seq, config)

        assert len(results) == 0

    def test_respects_max_delta_g(self):
        """Test that delta G threshold is respected."""
        seq = SeqRecord(Seq("AAAGCGCAGCTTTT"), id="test")
        config = SearchConfig(
            thermodynamics=ThermodynamicsConfig(max_delta_g=-100.0),  # Impossible threshold
        )

        results = find_hairpins_in_sequence(seq, config)

        assert len(results) == 0

    def test_finds_multiple_loops(self):
        """Test finding hairpins with different loop sequences."""
        # GC+GCA+GC and GC+GTA+GC
        seq = SeqRecord(Seq("GCGCAGCTTTTTTGCGTAGC"), id="test")
        config = SearchConfig(
            stem=StemConfig(min_size=2, max_size=3),
            loop=LoopConfig(sequences=["GCA", "GTA"]),
            thermodynamics=ThermodynamicsConfig(max_delta_g=0.0),
        )

        results = find_hairpins_in_sequence(seq, config)

        loops_found = {r.loop_concrete for r in results}
        assert len(loops_found) >= 1

    def test_overlap_resolution(self):
        """Test that overlapping hairpins are resolved."""
        seq = SeqRecord(Seq("GCGCAGCTTT"), id="test")
        config = SearchConfig(
            stem=StemConfig(min_size=2, max_size=3),
            thermodynamics=ThermodynamicsConfig(max_delta_g=0.0),
        )

        results = find_hairpins_in_sequence(seq, config)

        # Check no overlapping positions
        positions = set()
        for r in results:
            for pos in range(r.start_position, r.end_position + 1):
                assert pos not in positions, f"Position {pos} is in multiple results"
                positions.add(pos)


class TestRunHairpinSearch:
    """Test the main search function."""

    def test_run_search_returns_dataframe(self, sample_fasta_file):
        """Test that search returns a DataFrame."""
        config = SearchConfig()
        config.thermodynamics.max_delta_g = 0.0

        df, sequences = run_hairpin_search(sample_fasta_file, config)

        assert hasattr(df, "columns")
        assert isinstance(sequences, list)

    def test_run_search_required_columns(self, sample_fasta_file):
        """Test that result DataFrame has required columns."""
        config = SearchConfig()
        config.thermodynamics.max_delta_g = 0.0

        df, _ = run_hairpin_search(sample_fasta_file, config)

        required_columns = [
            "Sequence_Name",
            "Hairpin",
            "Start_Position",
            "End_Position",
            "Delta_G",
            "Structure",
            "Loop",
            "Loop_Concrete",
            "Strand",
        ]

        if not df.empty:
            for col in required_columns:
                assert col in df.columns, f"Missing column: {col}"

    def test_run_search_empty_file(self, tmp_path):
        """Test search on empty FASTA file."""
        empty_file = tmp_path / "empty.fas"
        empty_file.write_text("")

        config = SearchConfig()
        df, sequences = run_hairpin_search(empty_file, config)

        assert df.empty
        assert len(sequences) == 0


class TestStemParameters:
    """Test stem-related parameters."""

    def test_min_stem_size(self):
        """Test that minimum stem size is respected."""
        # GCGCAGC has stem=2, so min_size=3 should exclude it
        seq = SeqRecord(Seq("GCGCAGC"), id="test")
        config = SearchConfig(
            stem=StemConfig(min_size=3, max_size=4),
            thermodynamics=ThermodynamicsConfig(max_delta_g=0.0),
        )

        results = find_hairpins_in_sequence(seq, config)

        for r in results:
            assert r.stem_size >= 3

    def test_max_stem_size(self):
        """Test that maximum stem size is respected."""
        # Longer stem hairpin
        seq = SeqRecord(Seq("CGCGCAGCGCG"), id="test")
        config = SearchConfig(
            stem=StemConfig(min_size=2, max_size=2),
            thermodynamics=ThermodynamicsConfig(max_delta_g=0.0),
        )

        results = find_hairpins_in_sequence(seq, config)

        for r in results:
            assert r.stem_size <= 2
