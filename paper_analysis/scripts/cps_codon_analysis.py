#!/usr/bin/env python3
"""Codon-level analyses of the Rep codons that overlap the CPS (Figure 3; Supplementary Table S6A-B).

Steps, in the order described in Methods:
  1. read the DNA-A genomes and the Rep protein set;
  2. locate each Rep coding sequence inside its own genome (both strands, circularised, three frames);
  3. align every Rep translation to the Rep of the reference genome and thread codons onto the
     reference numbering;
  4. derive the CPS position -> (reference codon, base within codon) map from the reference and
     verify it by reconstructing the canonical CPS from the Rep coding strand;
  5. per CPS position, the percentage of sequences carrying the canonical base (Table S6A);
  6. per reference codon column with at least MIN_N sequences, the Shannon entropy of the third
     position (Table S6B), then Mann-Whitney U of the four CPS wobble sites against the rest and an
     empirical p from 20,000 random four-site resamplings.

Usage
-----
python cps_codon_analysis.py --genomes Begomovirus_DNA-A_names_FIMO.fas --reps REPs.fas \
       [--reference-gb JQ303121.gb] [--outdir out]

Requires numpy, pandas, scipy and biopython. If --reference-gb is omitted the reference record is
fetched from NCBI, which needs network access.
"""
import argparse, collections, os, re, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
from Bio import Align
from Bio.Align import substitution_matrices

REFERENCE_ACC = 'JQ303121'        # TYLCV-IL, used for codon numbering
REP_CDS = (1584, 2657)            # complement(1584..2657) in the reference record
CPS_START = 2032                  # first nucleotide of the CPS on the virion-sense strand
CPS = 'GGCCGCGCAGCGG'
WOBBLE_POSITIONS = (3, 6, 9, 12)  # CPS positions that fall on third codon positions
MIN_N = 50                        # minimum sequences for a codon column to be analysed
N_RESAMPLES = 20000

COMP = str.maketrans('ACGTN', 'TGCAN')
_B = 'TCAG'
_A = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
CODE = {a + b + c: _A[i] for i, (a, b, c) in
        enumerate((x, y, z) for x in _B for y in _B for z in _B)}

rc = lambda s: s.translate(COMP)[::-1]
translate = lambda s: ''.join(CODE.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3))


def read_fasta(path):
    seqs, head = {}, None
    with open(path, encoding='utf-8', errors='replace') as fh:
        for line in fh:
            if line.startswith('>'):
                head = line[1:].strip(); seqs[head] = []
            elif head:
                seqs[head].append(line.strip())
    return {k: ''.join(v).upper() for k, v in seqs.items()}


def accession(header):
    m = re.match(r'([A-Z]{1,2}_?\d{5,8})', header.replace('|', ' ').split('_')[0].split('.')[0])
    return m.group(1) if m else None


def reference_genome(path=None):
    if path and os.path.exists(path):
        record = open(path, encoding='utf-8').read()
    else:
        import urllib.request
        url = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id='
               f'{REFERENCE_ACC}&rettype=gb&retmode=text')
        record = urllib.request.urlopen(url, timeout=60).read().decode()
    return ''.join(re.findall(r'^\s*\d+\s+([acgtn ]+)$', record, re.M)).replace(' ', '').upper()


def find_cds(genome, protein, probe=None):
    """Coding nucleotides for `protein` in `genome`, searching both strands of the circularised
    sequence in all three frames. With `probe` set, anchor on the first `probe` residues only,
    which recovers records carrying ambiguity codes. Returns None when not found."""
    query = protein if probe is None else protein[:probe]
    for strand in (genome, rc(genome)):
        doubled = strand + strand
        for frame in range(3):
            hit = translate(doubled[frame:]).find(query)
            if hit >= 0:
                start = frame + 3 * hit
                return doubled[start:start + 3 * len(protein)]
    return None


def cps_codon_map():
    """CPS position (1-based) -> (reference codon number, base index within that codon)."""
    mapping = {}
    for pos in range(1, len(CPS) + 1):
        index = REP_CDS[1] - (CPS_START + pos - 1)   # 0-based along the Rep coding strand
        mapping[pos] = (index // 3 + 1, index % 3)
    return mapping


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--genomes', required=True)
    ap.add_argument('--reps', required=True)
    ap.add_argument('--reference-gb', default=None)
    ap.add_argument('--outdir', default='.')
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    genomes = {accession(h): s for h, s in read_fasta(args.genomes).items()}
    reps = read_fasta(args.reps)
    reference = reference_genome(args.reference_gb)
    ref_nt = rc(reference[REP_CDS[0] - 1:REP_CDS[1]])
    ref_aa = translate(ref_nt).rstrip('*')
    mapping = cps_codon_map()

    rebuilt = ''.join(ref_nt[3 * (mapping[p][0] - 1) + mapping[p][1]].translate(COMP)
                      for p in range(1, len(CPS) + 1))
    if rebuilt != CPS:
        sys.exit(f'CPS-to-codon map failed: rebuilt {rebuilt}, expected {CPS}')

    aligner = Align.PairwiseAligner(mode='global')
    aligner.substitution_matrix = substitution_matrices.load('BLOSUM62')
    aligner.open_gap_score, aligner.extend_gap_score = -11, -1

    columns, missing, tolerant = collections.defaultdict(list), [], []
    for header, protein in reps.items():
        acc = accession(header)
        genome = genomes.get(acc)
        if genome is None:
            missing.append((acc, 'genome absent from the DNA-A set')); continue
        coding = find_cds(genome, protein)
        if coding is None:
            coding = find_cds(genome, protein, probe=25)
            if coding is None:
                missing.append((acc, 'protein not found in its genome')); continue
            tolerant.append(acc)
        ref_blocks, query_blocks = aligner.align(ref_aa, protein)[0].aligned
        for (r0, r1), (q0, q1) in zip(ref_blocks, query_blocks):
            for offset in range(r1 - r0):
                codon = coding[3 * (q0 + offset):3 * (q0 + offset) + 3]
                if len(codon) == 3 and set(codon) <= set('ACGT'):
                    columns[r0 + offset + 1].append(codon)

    identity = []
    for pos in range(1, len(CPS) + 1):
        codon_number, base_index = mapping[pos]
        observed = columns[codon_number]
        canonical = CPS[pos - 1]
        hits = sum(1 for c in observed if c[base_index].translate(COMP) == canonical)
        identity.append(dict(
            cps_position=pos, canonical_base=canonical, rep_codon=codon_number,
            base_within_codon=base_index + 1,
            codon_position_class='3rd (wobble)' if pos in WOBBLE_POSITIONS else '1st/2nd',
            pct_canonical=round(100 * hits / len(observed), 2), n_sequences=len(observed)))
    identity = pd.DataFrame(identity)

    cps_codons = {mapping[p][0] for p in WOBBLE_POSITIONS}
    rows = []
    for codon_number, observed in sorted(columns.items()):
        if len(observed) < MIN_N:
            continue
        counts = collections.Counter(c[2] for c in observed)
        total = sum(counts.values())
        entropy = -sum((n / total) * np.log2(n / total) for n in counts.values())
        rows.append(dict(rep_codon=codon_number,
                         reference_codon=ref_nt[3 * (codon_number - 1):3 * codon_number],
                         reference_aa=ref_aa[codon_number - 1], n_sequences=total,
                         third_position_entropy_bits=entropy,
                         overlaps_cps=codon_number in cps_codons))
    entropy_table = pd.DataFrame(rows)
    cps_sites = entropy_table.loc[entropy_table.overlaps_cps, 'third_position_entropy_bits'].values
    other_sites = entropy_table.loc[~entropy_table.overlaps_cps, 'third_position_entropy_bits'].values
    _, p_mw = mannwhitneyu(cps_sites, other_sites, alternative='less')
    rng = np.random.default_rng(11)
    draws = np.array([rng.choice(other_sites, len(cps_sites), replace=False).mean()
                      for _ in range(N_RESAMPLES)])
    p_emp = (draws <= cps_sites.mean()).sum() / N_RESAMPLES

    identity.to_csv(os.path.join(args.outdir, 'TableS6A_cps_position_identity.csv'), index=False)
    entropy_table.to_csv(os.path.join(args.outdir, 'TableS6B_codon_entropy.csv'), index=False)
    summary = pd.DataFrame([
        dict(item='Rep ORFs analysed', value=len(reps) - len(missing)),
        dict(item='Rep ORFs not located',
             value='; '.join(f'{a} ({why})' for a, why in missing) or 'none'),
        dict(item='Recovered with the tolerant search', value='; '.join(tolerant) or 'none'),
        dict(item=f'Codon columns with n >= {MIN_N}', value=len(entropy_table)),
        dict(item='Third positions outside the CPS', value=len(other_sites)),
        dict(item='Mean entropy outside the CPS (bits)', value=round(float(other_sites.mean()), 3)),
        dict(item='Mean entropy at the CPS wobble sites (bits)', value=round(float(cps_sites.mean()), 3)),
        dict(item='Fold reduction', value=round(float(other_sites.mean() / cps_sites.mean()), 1)),
        dict(item='Mann-Whitney U p (one-sided)', value=f'{p_mw:.2g}'),
        dict(item=f'Empirical p ({N_RESAMPLES} resamplings)', value=f'{p_emp:.2g}'),
    ])
    summary.to_csv(os.path.join(args.outdir, 'TableS6_summary.csv'), index=False)
    print(summary.to_string(index=False))


if __name__ == '__main__':
    main()
