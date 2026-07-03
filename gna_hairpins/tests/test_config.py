"""Tests for the configuration module."""

import pytest
from pathlib import Path

from gna_hairpins.config import (
    StemConfig,
    LoopConfig,
    ThermodynamicsConfig,
    PositionFilterConfig,
    OutputConfig,
    SearchConfig,
    load_config_from_yaml,
    save_config_to_yaml,
    _dict_to_config,
)


class TestStemConfig:
    """Test StemConfig validation."""

    def test_default_values(self):
        sc = StemConfig()
        assert sc.min_size == 2
        assert sc.max_size == 10

    def test_min_size_too_small(self):
        with pytest.raises(ValueError, match="at least 2"):
            StemConfig(min_size=1)

    def test_max_less_than_min(self):
        with pytest.raises(ValueError, match="max_size must be >= min_size"):
            StemConfig(min_size=5, max_size=3)

    def test_negative_mismatches(self):
        with pytest.raises(ValueError, match="non-negative"):
            StemConfig(max_mismatches=-1)

    def test_sizes_property(self):
        sc = StemConfig(min_size=3, max_size=5)
        assert list(sc.sizes) == [5, 4, 3]

    def test_require_closing_gc_default(self):
        sc = StemConfig()
        assert sc.require_closing_gc is True


class TestLoopConfig:
    """Test LoopConfig validation."""

    def test_default_gna_loops(self):
        lc = LoopConfig()
        assert "GCA" in lc.sequences
        assert "GTA" in lc.sequences

    def test_accepts_iupac_n(self):
        lc = LoopConfig(sequences=["GNA"])
        assert lc.sequences == ["GNA"]

    def test_accepts_all_iupac(self):
        lc = LoopConfig(sequences=["RYA"])
        assert lc.sequences == ["RYA"]

    def test_rejects_invalid_chars(self):
        with pytest.raises(ValueError, match="Invalid loop sequence"):
            LoopConfig(sequences=["G1A"])

    def test_uppercase_normalization(self):
        lc = LoopConfig(sequences=["gna", "gca"])
        assert lc.sequences == ["GNA", "GCA"]

    def test_min_max_length_validation(self):
        with pytest.raises(ValueError, match="min_length must be <= max_length"):
            LoopConfig(min_length=5, max_length=3)


class TestThermodynamicsConfig:
    """Test ThermodynamicsConfig validation."""

    def test_negative_temperature(self):
        with pytest.raises(ValueError, match="positive"):
            ThermodynamicsConfig(temperature=-10)

    def test_default_values(self):
        tc = ThermodynamicsConfig()
        assert tc.max_delta_g == -1.0
        assert tc.temperature == 37.0


class TestPositionFilterConfig:
    """Test PositionFilterConfig validation."""

    def test_negative_first_n(self):
        with pytest.raises(ValueError, match="positive"):
            PositionFilterConfig(first_n=-1)

    def test_zero_first_n(self):
        with pytest.raises(ValueError, match="positive"):
            PositionFilterConfig(first_n=0)

    def test_negative_flank(self):
        with pytest.raises(ValueError, match="non-negative"):
            PositionFilterConfig(flank_size=-1)


class TestOutputConfig:
    """Test OutputConfig validation."""

    def test_invalid_format(self):
        with pytest.raises(ValueError, match="Invalid format"):
            OutputConfig(formats=["csv"])

    def test_format_normalization(self):
        oc = OutputConfig(formats=["TSV", "BED"])
        assert oc.formats == ["tsv", "bed"]


class TestSearchConfig:
    """Test SearchConfig."""

    def test_default_construction(self):
        sc = SearchConfig()
        assert sc.workers == 1
        assert sc.both_strands is False

    def test_invalid_workers(self):
        with pytest.raises(ValueError, match="at least 1"):
            SearchConfig(workers=0)

    def test_to_dict(self):
        sc = SearchConfig()
        d = sc.to_dict()
        assert "stem" in d
        assert "loop" in d
        assert "thermodynamics" in d


class TestYamlConfig:
    """Test YAML config loading and saving."""

    def test_save_and_load(self, tmp_path):
        config = SearchConfig(
            stem=StemConfig(min_size=3, max_size=6),
            loop=LoopConfig(sequences=["GNA"]),
        )
        yaml_path = tmp_path / "config.yaml"
        save_config_to_yaml(config, yaml_path)

        loaded = load_config_from_yaml(yaml_path)
        assert loaded.stem.min_size == 3
        assert loaded.stem.max_size == 6
        assert loaded.loop.sequences == ["GNA"]

    def test_load_nonexistent(self, tmp_path):
        with pytest.raises(FileNotFoundError):
            load_config_from_yaml(tmp_path / "missing.yaml")

    def test_load_empty_yaml(self, tmp_path):
        yaml_path = tmp_path / "empty.yaml"
        yaml_path.write_text("")
        config = load_config_from_yaml(yaml_path)
        # Should use all defaults
        assert config.stem.min_size == 2

    def test_dict_to_config_partial(self):
        data = {"stem": {"min_size": 4}}
        config = _dict_to_config(data)
        assert config.stem.min_size == 4
        assert config.stem.max_size == 10  # default

    def test_dict_to_config_both_strands(self):
        data = {"both_strands": True}
        config = _dict_to_config(data)
        assert config.both_strands is True
