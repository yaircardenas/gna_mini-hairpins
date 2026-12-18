# Analysis code for the begomovirus CPS mini-hairpin study

Code for the computational and statistical analyses of:

> García-Rodríguez DA†, Mendoza-Magaña DA†, Velazquez-Cruz B, Centeno-Leija S,
> Rodríguez-Mejía JL, Liñán-Rico A, Serrano-Posada H, Cárdenas-Conejo Y.
> *A GNA-loop mini-hairpin cis-element conserved across begomoviruses contributes to
> efficient viral DNA accumulation and infectivity in tomato yellow leaf curl virus.*
> †These authors contributed equally.

The genome-wide scanner used to discover the element is the `gna_hairpins` package in the root of
this repository. This directory holds the downstream analyses: codon-level conservation tests, gel
densitometry and the in planta statistics.

Each script is standalone and takes its input files as arguments. **The input files are not
bundled here**; every one of them is published with the paper, and the section *Obtaining the input
files* below says exactly where each comes from and what format each script expects, so that any
analysis can be reproduced from the published record. All commands are run from inside
`paper_analysis/`.

## Requirements

Python 3.10 or newer. These analyses need more packages than the `gna_hairpins` tool itself.

```
pip install numpy pandas scipy statsmodels biopython matplotlib scikit-posthocs lifelines
```

`scikit-posthocs` (Dunn's test) and `lifelines` (log-rank test) are optional; without them
`infectivity_statistics.py` runs every other test and reports which ones it skipped.

## Contents

```
scripts/
  cps_codon_analysis.py      Supplementary Table S6A-B and the values in Figure 3B, C
  infectivity_statistics.py  Supplementary Table S8 and the tests of Figures 7 and 8
  gel_densitometry.py        Supplementary Table S7A-B and the values in Figures 5 and 6
```

## Obtaining the input files

### Nucleotide and protein sequences

All sequences are public GenBank records. Their accessions are listed in Supplementary Table S1 of
the paper; download the 463 DNA-A components and extract the 458 Rep (AC1/C1) proteins.

`cps_codon_analysis.py` reads two FASTA files and parses the accession from each header, taking the
text before the first underscore and dropping the version suffix, so headers must begin with the
accession followed by an underscore:

```
>FJ589571.1_Bhendi_yellow_vein_Bhubhaneswar          (genomes)
>FJ589571.1_Bhendi_yellow_vein_Bhubhaneswar_REP      (proteins)
```

Each genome must be linearised at the Rep cleavage site within the origin of replication, as stated
in the Methods. A Rep protein is matched to its own genome, so the two files must use the same
accessions.

### In planta severity scores and qPCR

Both tables are published in full as Supplementary Table S8. Export them to CSV as follows.

`per_plant.csv`, from sheet `1_Per-plant_data`, one row per plant, 30 rows:

```
Plant,Treatment,Severity_7dpi,Severity_14dpi,Severity_21dpi,Severity_28dpi
<plant id>,<pBI121 | TYLCV-WT | TYLCV-Mut>,<0-4>,<0-4>,<0-4>,<0-4>
```

`qPCR_per_sample.csv`, from sheet `6_qPCR_per-sample`, one row per sample, 47 rows. The script
requires the columns `dpi`, `group` and `copies`; the treatment column of the sheet is the `group`
column here, and the empty-vector group must be named so that it starts with `pbi`, since the
script uses it as the assay blank:

```
dpi,group,copies
<14 | 28>,<pBI121 | TYLCV-WT | TYLCV-Mut>,<copies per reaction>
```

Copy numbers can also be recomputed from the mean Cq of each sample with the standard curve of its
time point, Cq = −3.460 × log₁₀(copies) + 41.492 at 14 dpi and
Cq = −3.580 × log₁₀(copies) + 42.615 at 28 dpi.

### Gel images

The gels are Figures 5 and 6 of the paper. `mobility` mode expects one single-gel panel per call,
so each panel must be cropped from the published figure first; the per-panel search windows are
listed in Supplementary Table S7A.

## Reproducing the published numbers

### Codon-level analysis (Figure 3, Table S6)

```
python scripts/cps_codon_analysis.py --genomes <DNA-A>.fas --reps <REPs>.fas --outdir out
```

The reference record (TYLCV-IL, GenBank JQ303121) is used for codon numbering and is fetched from
NCBI; pass `--reference-gb JQ303121.gb` to work offline. The script aborts if the CPS-to-codon map
cannot be verified by reconstructing the canonical CPS from the Rep coding strand, so a silent
mis-threading cannot pass unnoticed.

Expected: 458 Rep ORFs located, 357 codon columns with n ≥ 50, mean third-position entropy
1.254 bits outside the CPS versus 0.251 bits at the four CPS wobble sites (5.0-fold;
Mann-Whitney p = 6.6 × 10⁻⁴ one-sided; empirical p = 5 × 10⁻⁵ from 20,000 resamplings). The CPS
maps to Rep codons 205-209 (peptide SAARP), whose reference codons are TCC, GCT, GCG and CGG, all
four-fold degenerate.

### In planta assay and qPCR (Figures 7 and 8, Table S8)

```
python scripts/infectivity_statistics.py --plants per_plant.csv --qpcr qPCR_per_sample.csv --outdir out
```

Expected: AUDPC by the trapezoidal rule; Kruskal-Wallis H = 24.699 (p = 4.33 × 10⁻⁶); Dunn with
Holm 2.01 × 10⁻⁶, 0.0245 and 0.0245; Mann-Whitney U = 96 (p = 6.27 × 10⁻⁴); log-rank χ² = 4.923
(p = 0.0265) with median onset 7 versus 21 dpi; Fisher adjusted p ≥ 0.229; limit of blank
1.7 × 10⁵ and 1.2 × 10⁵ copies per reaction; Welch p = 0.0037 and 0.0045 at 14 and 28 dpi.

The script also prints the Holm-adjusted Welch p-values (0.0074 for both) in case the two time
points are treated as one family of tests; the paper reports each time point separately, as its
Methods state.

### Gel densitometry (Figures 5 and 6, Table S7)

```
python scripts/gel_densitometry.py mobility --image <panel>.png --lanes 6 --control-lane 3 \
       --window 270 435 --label "TPE, native" --out mobility_5A.csv
python scripts/gel_densitometry.py nuclease --image <panel>.png --lanes 12 --group-size 3 \
       --names ssCPSw-11 ssCPSm-11 ssYoshizawa88-11 ssRandom11 --out nuclease.csv
```

Relative mobilities reproduce to within 0.01 of the published values; the exact pixel distances
depend on the fitted lane grid. Quantification was performed on 8-bit images and is
semi-quantitative: band positions are robust, integrated intensities are relative only.

## Citation

If you use this code, please cite both the paper and the archived release of this repository. Cite
the **concept DOI 10.5281/zenodo.21178862**, which always resolves to the latest version; the
version DOI 10.5281/zenodo.21178863 is frozen at v1.0.0, which predates these analyses.
Machine-readable metadata is in `CITATION.cff` in the repository root.

## Licence

MIT, as for the rest of the repository; see `LICENSE` in the root.
