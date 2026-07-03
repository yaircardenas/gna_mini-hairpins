"""Pytest fixtures for gna_hairpins tests."""

import pytest
from pathlib import Path
import tempfile
import os

from gna_hairpins.config import SearchConfig, StemConfig, LoopConfig


@pytest.fixture
def sample_fasta_content():
    """Sample FASTA content with known hairpins.

    Hairpin structure: 5' stem + loop + 3' stem (reverse complement of 5' stem)
    e.g., GC + GCA + GC -> GCGCAGC (stem=GC, revcomp(GC)=GC)
    """
    return """>TestSeq1 Test sequence with GCA hairpin
ATCGATCGGCGCAGCTCGATCGATCG
>TestSeq2 Another test sequence with GCA and GTA hairpins
AAAAGCGCAGCTTTTGCGTAGCTTTTT
>TestSeq3 No hairpin sequence
ATATATATATATATATATATATAT
>TestSeq4 Multiple GCA hairpins
AAGCGCAGCTTAAAGCGCAGCTTTTTT
"""


@pytest.fixture
def sample_fasta_file(sample_fasta_content, tmp_path):
    """Create a temporary FASTA file with sample content."""
    fasta_path = tmp_path / "test_sequences.fas"
    fasta_path.write_text(sample_fasta_content)
    return fasta_path


@pytest.fixture
def minimal_fasta_file(tmp_path):
    """Create a minimal FASTA file for quick tests."""
    content = """>Seq1
CCGCAGCGG
"""
    fasta_path = tmp_path / "minimal.fas"
    fasta_path.write_text(content)
    return fasta_path


@pytest.fixture
def default_config():
    """Default search configuration."""
    return SearchConfig()


@pytest.fixture
def strict_config():
    """Strict search configuration with tighter parameters."""
    return SearchConfig(
        stem=StemConfig(min_size=4, max_size=6, allow_wobble=False, max_mismatches=0),
        loop=LoopConfig(sequences=["GCA", "GTA"]),
    )


@pytest.fixture
def output_dir(tmp_path):
    """Temporary output directory."""
    out_dir = tmp_path / "output"
    out_dir.mkdir()
    return out_dir


@pytest.fixture
def fixtures_dir():
    """Path to test fixtures directory."""
    return Path(__file__).parent / "fixtures"
