"""Tests for the CLI module."""

import pytest

from gna_hairpins.cli import (
    parse_stem_range,
    parse_loops,
    parse_formats,
    create_parser,
    args_to_config,
    _get_explicit_args,
)
from gna_hairpins.config import SearchConfig, save_config_to_yaml, StemConfig
import argparse


class TestParseStemRange:
    """Test stem range parsing."""

    def test_range(self):
        assert parse_stem_range("3-6") == (3, 6)

    def test_single_value(self):
        assert parse_stem_range("4") == (4, 4)

    def test_reversed_range(self):
        assert parse_stem_range("6-3") == (3, 6)

    def test_whitespace(self):
        assert parse_stem_range(" 4-6 ") == (4, 6)

    def test_invalid(self):
        with pytest.raises(argparse.ArgumentTypeError):
            parse_stem_range("abc")

    def test_too_many_dashes(self):
        with pytest.raises(argparse.ArgumentTypeError):
            parse_stem_range("1-2-3")


class TestParseLoops:
    """Test loop sequence parsing."""

    def test_single_loop(self):
        assert parse_loops("GCA") == ["GCA"]

    def test_multiple_loops(self):
        assert parse_loops("GCA,GTA,GAA") == ["GCA", "GTA", "GAA"]

    def test_iupac_loops(self):
        assert parse_loops("GNA") == ["GNA"]

    def test_whitespace(self):
        assert parse_loops("GCA , GTA") == ["GCA", "GTA"]

    def test_uppercase(self):
        assert parse_loops("gca,gta") == ["GCA", "GTA"]

    def test_empty_returns_defaults(self):
        result = parse_loops("")
        assert "GCA" in result

    def test_invalid_chars(self):
        with pytest.raises(argparse.ArgumentTypeError):
            parse_loops("G1A")


class TestParseFormats:
    """Test format parsing."""

    def test_single_format(self):
        assert parse_formats("tsv") == ["tsv"]

    def test_multiple_formats(self):
        assert parse_formats("tsv,bed,gff3") == ["tsv", "bed", "gff3"]

    def test_invalid_format(self):
        with pytest.raises(argparse.ArgumentTypeError):
            parse_formats("csv")


class TestGetExplicitArgs:
    """Test detection of explicitly-provided CLI args."""

    def test_no_args(self):
        parser = create_parser()
        explicit = _get_explicit_args(parser, ["input.fasta"])
        assert "fasta_file" in explicit
        assert "stem" not in explicit
        assert "wobble" not in explicit

    def test_stem_explicit(self):
        parser = create_parser()
        explicit = _get_explicit_args(parser, ["input.fasta", "--stem", "3-6"])
        assert "stem" in explicit

    def test_wobble_flag(self):
        parser = create_parser()
        explicit = _get_explicit_args(parser, ["input.fasta", "--wobble"])
        assert "wobble" in explicit

    def test_short_flag(self):
        parser = create_parser()
        explicit = _get_explicit_args(parser, ["input.fasta", "-w"])
        assert "wobble" in explicit


class TestArgsToConfig:
    """Test argument-to-config conversion."""

    def test_basic_conversion(self):
        parser = create_parser()
        args = parser.parse_args(["input.fasta"])
        config = args_to_config(args)
        assert isinstance(config, SearchConfig)

    def test_yaml_base_with_cli_override(self, tmp_path):
        # Create a YAML config with custom stem
        yaml_config = SearchConfig(
            stem=StemConfig(min_size=5, max_size=8),
        )
        yaml_path = tmp_path / "config.yaml"
        save_config_to_yaml(yaml_config, yaml_path)

        parser = create_parser()
        # Only override wobble, not stem
        args = parser.parse_args(["input.fasta", "--config", str(yaml_path), "--wobble"])
        explicit = _get_explicit_args(parser, ["input.fasta", "--config", str(yaml_path), "--wobble"])

        config = args_to_config(args, explicit_args=explicit)

        # Stem should come from YAML
        assert config.stem.min_size == 5
        assert config.stem.max_size == 8
        # Wobble should be overridden by CLI
        assert config.stem.allow_wobble is True

    def test_both_strands_flag(self):
        parser = create_parser()
        args = parser.parse_args(["input.fasta", "--both-strands"])
        config = args_to_config(args)
        assert config.both_strands is True

    def test_no_closing_gc_flag(self):
        parser = create_parser()
        args = parser.parse_args(["input.fasta", "--no-closing-gc"])
        config = args_to_config(args)
        assert config.stem.require_closing_gc is False
