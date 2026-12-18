# GNA Mini-Hairpins

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.21178862.svg)](https://doi.org/10.5281/zenodo.21178862)

GNA Mini-Hairpins is a Python package and command-line tool for detecting and
analyzing GNA-type mini-hairpin structures in DNA sequences from FASTA files.
It supports configurable stem lengths, loop patterns, thermodynamic filtering,
multiple output formats, plots, an HTML report, and parallel processing.

## Features

- Search DNA sequences for mini-hairpins with configurable stem and loop rules.
- Use exact loop sequences such as `GCA,GTA,GAA,GGA` or IUPAC patterns such as
  `GNA`.
- Filter candidates by minimum free energy (`Delta_G`) and folding temperature.
- Optionally allow G-T wobble pairs, mismatches, and searches on both strands.
- Restrict searches to the first or last `N` nucleotides of each sequence.
- Export results as `tsv`, `bed`, and `gff3`.
- Generate summary plots and a self-contained `report.html`.

## Installation

GNA Mini-Hairpins requires Python 3.8 or newer.

```bash
git clone https://github.com/yaircardenas/gna_mini-hairpins.git
cd gna_mini-hairpins
python -m pip install .
```

For development and tests:

```bash
python -m pip install -e ".[dev]"
pytest
```

For interactive Plotly visualizations:

```bash
python -m pip install -e ".[interactive]"
```

The package can use the ViennaRNA Python module (`RNA`) when it is available.
If ViennaRNA is not installed, GNA Mini-Hairpins falls back to an internal estimated
MFE calculation. For publication-quality thermodynamic analyses, install and
document the ViennaRNA version used in your environment.

## Quick Start

Run the default search on a FASTA file:

```bash
gna-hairpins sequences.fasta
```

Save results to a custom directory:

```bash
gna-hairpins sequences.fasta -o results
```

Search for stems of 4 to 6 bp and specific triloops:

```bash
gna-hairpins sequences.fasta --stem 4-6 --loops GCA,GTA
```

Use a stricter stability threshold:

```bash
gna-hairpins sequences.fasta --dg -3.0
```

Allow wobble pairs and one mismatch:

```bash
gna-hairpins sequences.fasta --wobble --mismatches 1
```

Export multiple annotation formats:

```bash
gna-hairpins sequences.fasta --format tsv,bed,gff3
```

Use parallel processing:

```bash
gna-hairpins sequences.fasta --workers 4
```

## Configuration File

You can run analyses from a YAML configuration file. Start from
`config_example.yaml`:

```bash
cp config_example.yaml my_config.yaml
gna-hairpins sequences.fasta --config my_config.yaml
```

Command-line arguments provided explicitly override values loaded from the YAML
file. For example:

```bash
gna-hairpins sequences.fasta --config my_config.yaml --wobble
```

Common configuration fields include:

```yaml
stem:
  min_size: 2
  max_size: 10
  allow_wobble: false
  max_mismatches: 0
  require_closing_gc: true

loop:
  sequences:
    - GNA
  min_length: 3
  max_length: 3

thermodynamics:
  max_delta_g: -1.0
  temperature: 37.0

position:
  first_n: null
  last_n: null
  flank_size: 5

output:
  directory: hairpin_results
  formats:
    - tsv
    - bed
    - gff3
  generate_plots: true
  interactive_plots: false
  dpi: 300

workers: 1
both_strands: false
```

## Output Files

By default, results are written to `hairpin_results/`. Depending on the selected
options, the output directory can contain:

- `hairpins.tsv`: complete tab-separated result table.
- `hairpins.bed`: BED6 annotations for genome browsers.
- `hairpins.gff3`: GFF3 feature annotations.
- `hairpin_frequency.tsv`: frequency and average `Delta_G` by hairpin sequence.
- `sequences_without_hairpins.fasta`: input sequences with no detected hairpins.
- `report.html`: summary report with configuration, statistics, tables, and
  embedded plots.
- Plot files such as `hairpin_seqlogo.png`, `hairpin_density.png`,
  `hairpin_histogram.png`, and stability/GC-content summaries.

The main result table includes fields such as sequence name, hairpin sequence,
start and end positions, `Delta_G`, dot-bracket structure, loop sequence, stem
size, strand, flanking sequence, GC content, and melting-temperature estimate.

## Python API

```python
from pathlib import Path

from gna_hairpins import SearchConfig, run_hairpin_search

config = SearchConfig()
config.stem.min_size = 4
config.stem.max_size = 6
config.thermodynamics.max_delta_g = -2.0

results_df, sequences = run_hairpin_search(Path("sequences.fasta"), config)
print(results_df.head())
```

## Repository Structure

```text
.
|-- gna_hairpins/           # Python package
|   |-- cli.py              # Command-line interface
|   |-- config.py           # Dataclass-based configuration and YAML loading
|   |-- core/               # Hairpin search, structure, and validation logic
|   |-- io/                 # FASTA readers and result exporters
|   |-- utils/              # Base-pair logic, logging, and parallel helpers
|   |-- visualization/      # Static plots, sequence logos, and HTML reports
|   `-- tests/              # Pytest test suite and fixtures
|-- config_example.yaml     # Example analysis configuration
|-- pyproject.toml          # Package metadata
|-- requirements.txt        # Runtime dependencies
|-- CITATION.cff            # Citation metadata for GitHub and Zenodo
`-- LICENSE                 # MIT license
```

## Testing

Run the test suite with:

```bash
pytest
```

The tests cover CLI parsing, configuration loading, FASTA validation, hairpin
search behavior, structure utilities, exporters, and new feature options.

## Paper analysis code

The directory [`paper_analysis/`](paper_analysis) contains the downstream analysis code for:

> García-Rodríguez DA, Mendoza-Magaña DA, Velazquez-Cruz B, Centeno-Leija S, Rodríguez-Mejía JL,
> Liñán-Rico A, Serrano-Posada H, Cárdenas-Conejo Y. *A GNA-loop mini-hairpin cis-element
> conserved across begomoviruses contributes to efficient viral DNA accumulation and infectivity in
> tomato yellow leaf curl virus.*

It covers the codon-level conservation tests of the Rep ORF, the densitometry of the PAGE and
nuclease assays, and the statistics of the infectivity assay and the absolute qPCR quantification.
The input files are published with the paper and are not bundled with the code; see
[`paper_analysis/README.md`](paper_analysis/README.md) for where each one comes from, the format
each script expects, and the command and expected result of each analysis.

Note that these analyses require more packages than the `gna_hairpins` tool itself.

## Citation

If you use GNA Mini-Hairpins in a publication, please cite the archived Zenodo
release and the associated article or repository:

```bibtex
@software{cardenas_conejo_gna_mini_hairpins_2026,
  title        = {GNA Mini-Hairpins: detection and analysis of GNA-type mini-hairpin structures in DNA sequences},
  author       = {Cardenas-Conejo, Yair},
  year         = {2026},
  version      = {1.0.0},
  publisher    = {Zenodo},
  doi          = {10.5281/zenodo.21178863},
  url          = {https://github.com/yaircardenas/gna_mini-hairpins}
}
```

Zenodo archive: https://doi.org/10.5281/zenodo.21178863

## Zenodo Release Checklist

Before archiving the repository in Zenodo:

1. Confirm the author name, email, and repository URLs in `pyproject.toml`.
2. Confirm the citation metadata in `CITATION.cff`.
3. Create a GitHub release tag matching the package version, for example
   `v1.0.0`.
4. Enable the GitHub-Zenodo integration and archive the release.
5. Update this README with the final DOI badge or citation DOI.

## License

This project is distributed under the MIT license. See `LICENSE`.
