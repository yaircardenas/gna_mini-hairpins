"""Tests for the exporters module."""

import pytest
from pathlib import Path
import pandas as pd

from gna_hairpins.io.exporters import (
    export_tsv,
    export_bed,
    export_gff3,
    export_frequency_table,
)


@pytest.fixture
def sample_results_df():
    """Create a sample results DataFrame."""
    return pd.DataFrame({
        "Sequence_Name": ["Seq1", "Seq1", "Seq2"],
        "Hairpin": ["CCGCAGCGG", "CCGTAGCGG", "CCGCAGCGG"],
        "Start_Position": [10, 50, 20],
        "End_Position": [18, 58, 28],
        "Genome_Length": [100, 100, 150],
        "Relative_Pos": [0.1, 0.5, 0.133],
        "Delta_G": [-2.5, -3.0, -2.5],
        "Structure": ["(((...)))", "(((...)))", "(((...)))"],
        "Loop": ["GNA", "GNA", "GNA"],
        "Loop_Concrete": ["GCA", "GTA", "GCA"],
        "Stem_Size": [3, 3, 3],
        "GC_Content": [77.8, 66.7, 77.8],
        "Tm": [32, 28, 32],
        "Upstream": ["AAAAA", "TTTTT", "GGGGG"],
        "Downstream": ["CCCCC", "AAAAA", "TTTTT"],
        "Mismatches": [0, 0, 0],
        "Wobble_Pairs": [0, 0, 0],
        "Strand": ["+", "+", "+"],
    })


class TestExportTsv:
    """Test TSV export."""

    def test_export_tsv_creates_file(self, sample_results_df, tmp_path):
        output = tmp_path / "test.tsv"
        export_tsv(sample_results_df, output)
        assert output.exists()

    def test_export_tsv_content(self, sample_results_df, tmp_path):
        output = tmp_path / "test.tsv"
        export_tsv(sample_results_df, output)

        # Read back and verify
        df = pd.read_csv(output, sep="\t")
        assert len(df) == 3
        assert "Sequence_Name" in df.columns
        assert "Hairpin" in df.columns

    def test_export_tsv_empty_df(self, tmp_path):
        output = tmp_path / "empty.tsv"
        export_tsv(pd.DataFrame(), output)
        assert output.exists()

    def test_export_tsv_subset_columns(self, sample_results_df, tmp_path):
        output = tmp_path / "subset.tsv"
        export_tsv(sample_results_df, output, columns=["Sequence_Name", "Hairpin"])

        df = pd.read_csv(output, sep="\t")
        assert list(df.columns) == ["Sequence_Name", "Hairpin"]


class TestExportBed:
    """Test BED format export."""

    def test_export_bed_creates_file(self, sample_results_df, tmp_path):
        output = tmp_path / "test.bed"
        export_bed(sample_results_df, output)
        assert output.exists()

    def test_export_bed_format(self, sample_results_df, tmp_path):
        output = tmp_path / "test.bed"
        export_bed(sample_results_df, output)

        lines = output.read_text().strip().split("\n")

        # First line is track header
        assert lines[0].startswith("track")

        # Data lines should have 6 tab-separated fields
        for line in lines[1:]:
            fields = line.split("\t")
            assert len(fields) == 6

    def test_export_bed_coordinates(self, sample_results_df, tmp_path):
        output = tmp_path / "test.bed"
        export_bed(sample_results_df, output)

        lines = output.read_text().strip().split("\n")[1:]  # Skip header
        first_line = lines[0].split("\t")

        # BED is 0-based, end exclusive
        # Our Start_Position=10, End_Position=18
        # BED should be: start=10, end=19
        assert first_line[1] == "10"  # start
        assert first_line[2] == "19"  # end (exclusive)

    def test_export_bed_empty_df(self, tmp_path):
        output = tmp_path / "empty.bed"
        export_bed(pd.DataFrame(), output)
        assert output.exists()


class TestExportGff3:
    """Test GFF3 format export."""

    def test_export_gff3_creates_file(self, sample_results_df, tmp_path):
        output = tmp_path / "test.gff3"
        export_gff3(sample_results_df, output)
        assert output.exists()

    def test_export_gff3_header(self, sample_results_df, tmp_path):
        output = tmp_path / "test.gff3"
        export_gff3(sample_results_df, output)

        content = output.read_text()
        assert content.startswith("##gff-version 3")

    def test_export_gff3_coordinates(self, sample_results_df, tmp_path):
        output = tmp_path / "test.gff3"
        export_gff3(sample_results_df, output)

        lines = output.read_text().strip().split("\n")[1:]  # Skip header
        first_line = lines[0].split("\t")

        # GFF3 is 1-based, end inclusive
        # Our Start_Position=10, End_Position=18 (0-based)
        # GFF3 should be: start=11, end=19
        assert first_line[3] == "11"  # start (1-based)
        assert first_line[4] == "19"  # end (inclusive)

    def test_export_gff3_attributes(self, sample_results_df, tmp_path):
        output = tmp_path / "test.gff3"
        export_gff3(sample_results_df, output)

        lines = output.read_text().strip().split("\n")[1:]
        first_line = lines[0].split("\t")
        attributes = first_line[8]

        assert "ID=hairpin_" in attributes
        assert "sequence=CCGCAGCGG" in attributes
        assert "loop=GNA" in attributes


class TestExportFrequencyTable:
    """Test frequency table export."""

    def test_export_frequency(self, sample_results_df, tmp_path):
        output = tmp_path / "freq.tsv"
        export_frequency_table(sample_results_df, output)

        df = pd.read_csv(output, sep="\t")
        assert "Hairpin" in df.columns
        assert "Frequency" in df.columns

        # CCGCAGCGG appears twice
        ccgcagcgg = df[df["Hairpin"] == "CCGCAGCGG"]
        assert ccgcagcgg["Frequency"].values[0] == 2

    def test_export_frequency_avg_delta_g(self, sample_results_df, tmp_path):
        output = tmp_path / "freq.tsv"
        export_frequency_table(sample_results_df, output)

        df = pd.read_csv(output, sep="\t")
        assert "Avg_Delta_G" in df.columns
