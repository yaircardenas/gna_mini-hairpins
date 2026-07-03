"""Core hairpin search algorithm."""

from dataclasses import dataclass, asdict
from pathlib import Path
from typing import List, Dict, Tuple, Optional, Iterator
import logging

import pandas as pd
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

from ..config import SearchConfig
from ..utils.base_pairs import reverse_complement, count_mismatches, is_valid_pair, expand_ambiguous
from ..utils.parallel import parallel_process
from .structures import calculate_mfe, FoldingResult
from .validators import get_search_regions

logger = logging.getLogger("gna_hairpins.search")


def _expand_loop_patterns(loop_sequences: List[str]) -> Dict[str, str]:
    """
    Expand loop sequences with IUPAC codes into concrete sequences.

    Returns:
        Dict mapping each concrete sequence to its original pattern.
        e.g., {"GCA": "GNA", "GAA": "GNA", "GGA": "GNA", "GTA": "GNA"}
    """
    expanded = {}
    for pattern in loop_sequences:
        if any(b not in "ACGT" for b in pattern.upper()):
            for concrete in expand_ambiguous(pattern):
                expanded[concrete] = pattern
        else:
            expanded[pattern] = pattern
    return expanded


@dataclass
class HairpinResult:
    """Result for a single hairpin found."""
    sequence_name: str
    hairpin: str
    start_position: int
    end_position: int
    genome_length: int
    relative_position: float
    delta_g: float
    structure: str
    loop_sequence: str      # Original pattern (e.g., "GNA")
    loop_concrete: str      # Actual matched sequence (e.g., "GCA")
    stem_size: int
    gc_content: float
    tm: float
    upstream: str
    downstream: str
    mismatches: int
    wobble_pairs: int
    strand: str = "+"       # "+" for forward, "-" for reverse complement

    def to_dict(self) -> dict:
        """Convert to dictionary for DataFrame."""
        return {
            "Sequence_Name": self.sequence_name,
            "Hairpin": self.hairpin,
            "Start_Position": self.start_position,
            "End_Position": self.end_position,
            "Genome_Length": self.genome_length,
            "Relative_Pos": self.relative_position,
            "Delta_G": self.delta_g,
            "Structure": self.structure,
            "Loop": self.loop_sequence,
            "Loop_Concrete": self.loop_concrete,
            "Stem_Size": self.stem_size,
            "GC_Content": self.gc_content,
            "Tm": self.tm,
            "Upstream": self.upstream,
            "Downstream": self.downstream,
            "Mismatches": self.mismatches,
            "Wobble_Pairs": self.wobble_pairs,
            "Strand": self.strand,
        }


def calculate_gc_content(sequence: str) -> float:
    """Calculate GC content as percentage."""
    if not sequence:
        return 0.0
    gc = sequence.count("G") + sequence.count("C")
    return (gc / len(sequence)) * 100


def calculate_tm_wallace(sequence: str) -> float:
    """
    Calculate melting temperature using Wallace rule.

    Tm = 2(A+T) + 4(G+C) for sequences < 14 bp
    """
    sequence = sequence.upper()
    at = sequence.count("A") + sequence.count("T")
    gc = sequence.count("G") + sequence.count("C")
    return 2 * at + 4 * gc


def _search_region(
    search_seq: str,
    offset: int,
    full_seq: str,
    seq_id: str,
    seq_len: int,
    loops: List[str],
    loop_map: Dict[str, str],
    stem_sizes: List[int],
    max_dg: float,
    allow_wobble: bool,
    max_mismatches: int,
    require_closing_gc: bool,
    flank_size: int,
    temperature: float,
    strand: str = "+",
) -> List[HairpinResult]:
    """Search a single region for hairpins."""
    candidates = []

    for loop in loops:
        loop_len = len(loop)
        search_start = 0

        while True:
            idx = search_seq.find(loop, search_start)
            if idx == -1:
                break

            loop_start = idx
            loop_end = idx + loop_len

            # Optional closing pair constraint (CG at closing base pair)
            closing_ok = True
            if require_closing_gc:
                if loop_start < 1 or loop_end >= len(search_seq):
                    closing_ok = False
                elif not (search_seq[loop_start - 1] in "CG" and
                          search_seq[loop_end] in "CG"):
                    closing_ok = False

            if closing_ok:
                for stem_size in stem_sizes:
                    stem_start = loop_start - stem_size
                    stem_c_end = loop_end + stem_size

                    if stem_start < 0 or stem_c_end > len(search_seq):
                        continue

                    stem = search_seq[stem_start:loop_start]
                    stem_c = search_seq[loop_end:stem_c_end]

                    expected_complement = reverse_complement(stem_c)

                    if stem == expected_complement:
                        mm_count, wobble_count = 0, 0
                    elif max_mismatches > 0 or allow_wobble:
                        mm_count, wobble_count = count_mismatches(
                            stem, stem_c, allow_wobble=allow_wobble
                        )
                        if mm_count > max_mismatches:
                            continue
                    else:
                        continue

                    hairpin_seq = search_seq[stem_start:stem_c_end]
                    folding = calculate_mfe(hairpin_seq, temperature)

                    if folding.delta_g <= max_dg:
                        abs_start = stem_start + offset
                        abs_end = stem_c_end - 1 + offset

                        flank_up_start = max(0, abs_start - flank_size)
                        flank_up = full_seq[flank_up_start:abs_start]
                        flank_down_end = min(seq_len, abs_end + 1 + flank_size)
                        flank_down = full_seq[abs_end + 1:flank_down_end]

                        rel_pos = abs_start / seq_len if seq_len > 0 else 0.0

                        candidates.append(HairpinResult(
                            sequence_name=seq_id,
                            hairpin=hairpin_seq,
                            start_position=abs_start,
                            end_position=abs_end,
                            genome_length=seq_len,
                            relative_position=rel_pos,
                            delta_g=folding.delta_g,
                            structure=folding.structure,
                            loop_sequence=loop_map.get(loop, loop),
                            loop_concrete=loop,
                            stem_size=stem_size,
                            gc_content=calculate_gc_content(hairpin_seq),
                            tm=calculate_tm_wallace(hairpin_seq),
                            upstream=flank_up,
                            downstream=flank_down,
                            mismatches=mm_count,
                            wobble_pairs=wobble_count,
                            strand=strand,
                        ))

            search_start = idx + 1

    return candidates


def find_hairpins_in_sequence(
    seq_record: SeqRecord,
    config: SearchConfig,
) -> List[HairpinResult]:
    """
    Find all hairpins in a single sequence.

    Args:
        seq_record: BioPython sequence record
        config: Search configuration

    Returns:
        List of HairpinResult objects
    """
    seq_id = seq_record.id
    full_seq = str(seq_record.seq).upper()
    seq_len = len(full_seq)

    # Apply position filters (may return multiple regions)
    regions = get_search_regions(
        full_seq,
        first_n=config.position.first_n,
        last_n=config.position.last_n,
    )

    candidates = []
    loop_map = _expand_loop_patterns(config.loop.sequences)
    loops = list(loop_map.keys())
    stem_sizes = list(config.stem.sizes)
    max_dg = config.thermodynamics.max_delta_g
    allow_wobble = config.stem.allow_wobble
    max_mismatches = config.stem.max_mismatches
    require_closing_gc = config.stem.require_closing_gc
    flank_size = config.position.flank_size
    temperature = config.thermodynamics.temperature

    # Common kwargs for _search_region
    search_kwargs = dict(
        full_seq=full_seq,
        seq_id=seq_id,
        seq_len=seq_len,
        loops=loops,
        loop_map=loop_map,
        stem_sizes=stem_sizes,
        max_dg=max_dg,
        allow_wobble=allow_wobble,
        max_mismatches=max_mismatches,
        require_closing_gc=require_closing_gc,
        flank_size=flank_size,
        temperature=temperature,
    )

    # Search forward strand
    for search_seq, offset in regions:
        candidates.extend(_search_region(
            search_seq=search_seq, offset=offset, strand="+", **search_kwargs
        ))

    # Optionally search reverse complement strand
    if config.both_strands:
        rc_seq = reverse_complement(full_seq)
        rc_regions = get_search_regions(
            rc_seq,
            first_n=config.position.first_n,
            last_n=config.position.last_n,
        )
        for search_seq, offset in rc_regions:
            rc_candidates = _search_region(
                search_seq=search_seq, offset=offset,
                strand="-", **search_kwargs
            )
            # Convert coordinates back to forward strand
            for cand in rc_candidates:
                fwd_start = seq_len - 1 - cand.end_position
                fwd_end = seq_len - 1 - cand.start_position
                cand.start_position = fwd_start
                cand.end_position = fwd_end
                cand.relative_position = fwd_start / seq_len if seq_len > 0 else 0.0
            candidates.extend(rc_candidates)

    # Resolve overlaps: keep best (lowest delta_g) for each position
    if not candidates:
        return []

    # Sort by delta_g (most stable first)
    candidates.sort(key=lambda x: x.delta_g)

    # Linear sweep to remove overlaps (per strand)
    occupied_fwd = set()
    occupied_rev = set()
    results = []

    for cand in candidates:
        occupied = occupied_rev if cand.strand == "-" else occupied_fwd
        cand_range = range(cand.start_position, cand.end_position + 1)
        if not any(p in occupied for p in cand_range):
            results.append(cand)
            occupied.update(cand_range)

    return results


def _process_sequence_wrapper(args: Tuple[SeqRecord, SearchConfig]) -> List[HairpinResult]:
    """Wrapper for parallel processing."""
    seq_record, config = args
    try:
        return find_hairpins_in_sequence(seq_record, config)
    except Exception as e:
        logger.error(f"Error processing {seq_record.id}: {e}")
        return []


def run_hairpin_search(
    fasta_path: Path,
    config: SearchConfig,
) -> Tuple[pd.DataFrame, List[SeqRecord]]:
    """
    Run hairpin search on all sequences in a FASTA file.

    Args:
        fasta_path: Path to input FASTA file
        config: Search configuration

    Returns:
        Tuple of (results DataFrame, list of sequence records)
    """
    logger.info(f"Processing {fasta_path}")
    logger.debug(f"Configuration: stem={config.stem.min_size}-{config.stem.max_size}, "
                 f"loops={config.loop.sequences}, max_dg={config.thermodynamics.max_delta_g}")

    # Load sequences
    sequences = list(SeqIO.parse(str(fasta_path), "fasta"))
    logger.info(f"Loaded {len(sequences)} sequences")

    if not sequences:
        return pd.DataFrame(), []

    # Process sequences
    all_results = []

    if config.workers > 1:
        # Parallel processing
        args_list = [(seq, config) for seq in sequences]
        results_lists = parallel_process(
            _process_sequence_wrapper,
            args_list,
            workers=config.workers,
            desc="Searching hairpins",
            show_progress=not config.quiet,
        )
        for result_list in results_lists:
            all_results.extend(result_list)
    else:
        # Sequential processing
        try:
            from tqdm import tqdm
            iterator: Iterator = tqdm(sequences, desc="Searching hairpins", disable=config.quiet)
        except ImportError:
            iterator = sequences

        for seq_record in iterator:
            results = find_hairpins_in_sequence(seq_record, config)
            all_results.extend(results)

    # Convert to DataFrame
    if all_results:
        df = pd.DataFrame([r.to_dict() for r in all_results])
        logger.info(f"Found {len(df)} hairpins")
    else:
        df = pd.DataFrame()
        logger.info("No hairpins found")

    return df, sequences


def get_sequences_without_hairpins(
    df: pd.DataFrame,
    sequences: List[SeqRecord],
) -> List[SeqRecord]:
    """
    Get list of sequences that have no hairpins.

    Args:
        df: Results DataFrame
        sequences: All input sequences

    Returns:
        List of SeqRecord objects without hairpins
    """
    if df.empty:
        return sequences

    found_ids = set(df["Sequence_Name"].unique())
    return [seq for seq in sequences if seq.id not in found_ids]
