import argparse
import gzip
import os
import subprocess
import sys
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
import parasail
import pprint
import logging
import pandas as pd
from ete3 import Tree
import math
import re
import pickle

MATRIX = "/projects/project-aschleiter/src/master_scripts/substitution_matrix.txt"

# Set up logging
logger = logging.getLogger(__name__)

# Cache of parsed chain files: {chain_file_path: {chain_id (int): (header, blocks)}}
_chain_cache = {}


def setup_logger(logfile_path: str, verbose: bool = False):
    """If set to DEBUG, the sequences of the semi-global alignment are printed out. Writes lots of lines..."""
    log_level = logging.DEBUG if verbose else logging.INFO

    # Ensure existing handlers don't duplicate logs
    for handler in logging.root.handlers[:]:
        logging.root.removeHandler(handler)

    logging.basicConfig(
        filename=logfile_path,
        level=log_level,
        format='%(asctime)s - %(levelname)s - %(message)s'
    )


def create_reference_loci_region_dict(reference_insertion_loci, eve_candidates):
    """
    Create dictionary mapping insertion sequences in reference species (as identified from the outgroup perspective) to EVE candidates in that species.

    Args:
        reference_insertion_loci (list): coordinates of insertion sequences in reference species (as identified from the outgroup perspective)
        eve_candidates (list): coordinates of EVE candidates in reference species

    Returns: Dictionary, keys are insertion sequence coordinates, values are EVE candidate coordinates

    """
    # Build BED string in memory
    bed_lines = []
    for locus in reference_insertion_loci:
        chrom, start, end, strand = locus.split(",")[:4]
        bed_lines.append(f"{chrom}\t{start}\t{end}\n")
    bed_input = "".join(bed_lines)

    # start sort process
    sort_proc = subprocess.Popen(
        ["sort", "-k1,1", "-k2,2n"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        text=True
    )
    logger.info(f"Starting bedtools intersect for {reference_insertion_loci}")
    # start bedtools intersect, reading from sort’s stdout
    intersect_proc = subprocess.Popen(
        ["bedtools", "intersect", "-a", "stdin", "-b", eve_candidates, "-wa", "-wb"],
        stdin=sort_proc.stdout,
        stdout=subprocess.PIPE,
        text=True
    )

    # important: close sort’s stdout in parent so bedtools sees EOF
    sort_proc.stdout.close()

    # feed loci into sort (not into bedtools!)
    sort_proc.communicate(input=bed_input)

    # now collect intersect output
    intersect_output, _ = intersect_proc.communicate()

    if intersect_proc.returncode != 0:
        raise RuntimeError("bedtools intersect failed")

    # now intersect_output is a string with the results
    reference_loci_region_dict = {}
    for line in intersect_output.strip().split("\n"):
        fields = line.split("\t")
        locus_chrom, locus_start, locus_end, region_chrom, region_start, region_end, *region_info = fields
        key = f"{locus_chrom}:{locus_start}-{locus_end}"
        value = f"{region_chrom}\t{region_start}\t{region_end}"
        if key not in reference_loci_region_dict:
            reference_loci_region_dict[key] = [value]
        else:
            reference_loci_region_dict[key].append(value)

    # if a locus has multiple viral regions, take start coordinate of first region and end coordinate of last region
    for key, value in reference_loci_region_dict.items():
        if len(value) == 1:
            region_chrom, region_start, region_end = value[0].split("\t")
            reference_loci_region_dict[key] = f"{region_chrom}:{region_start}-{region_end}"
        else:
            region_chrom, _, _ = value[0].split("\t")
            region_start = min([int(x.split("\t")[1]) for x in value])
            key_start = key.split(":")[1].split("-")[0]
            if region_start < int(key_start):
                region_start = key_start
            region_end = max([int(x.split("\t")[2]) for x in value])
            key_end = key.split("-")[1]
            if region_end > int(key_end):
                region_end = key_end
            reference_loci_region_dict[key] = f"{region_chrom}:{region_start}-{region_end}"

    # logger.warning(reference_loci_region_dict)
    return reference_loci_region_dict


# extracts a sequence from an assembly and returns a biopython object
def get_seq(genome, chr, start, end, strand, description):
    """
        Extracts a DNA sequence from a 2bit genome assembly using twoBitToFa and returns a Biopython SeqRecord object.

        Parameters:
        ----------
        genome : str
            Path to the .2bit genome file (e.g. "/beegfs/projects/hillerlab/genome/gbdb-HL/hg38/hg38.2bit").
        chr : str
            Chromosome name  (e.g. "chr1").
        start : int
            Start coordinate (0-based).
        end : int
            End coordinate (1-based).
        strand : str
            Strand direction, either '+' or '-'.

        Returns:
        -------
        seq_record : SeqRecord
            Biopython SeqRecord object
        """
    # genome = "NC_081840:17765171-17765943"
    command = f"twoBitToFa {genome} -seq={chr} -start={start} -end={end} stdout"
    # logger.debug(command)

    # command = f"twoBitToFa /beegfs/projects/hillerlab/genome/gbdb-HL/HLmyoDau2/HLmyoDau2.2bit -seq=NC_081840 -start=17765171 -end=17765943 stdout"
    result = subprocess.run(command, shell=True, capture_output=True, text=True)
    result = result.stdout.splitlines()
    if result:
        if strand == "+":
            #seq = Seq("".join(result[1:]).upper().replace("N", ""))
            seq = Seq("".join(result[1:]).upper())
        else:
            #seq = Seq.reverse_complement(Seq("".join(result[1:])).upper().replace("N", ""))
            seq = Seq.reverse_complement(Seq("".join(result[1:])).upper())
            # seq = Seq("".join(result[1:]).upper())
    else:
        seq = Seq("")

    # twoBitToFa sometimes doesn't retrieve a record
    attempts = 0
    seq_record = SeqRecord(Seq(""), id=f"{os.path.basename(genome).split('.')[0]}_None",
                           description=description)
    while attempts < 3:
        try:
            seq_record = SeqRecord(seq, id=f"{os.path.basename(genome).split('.')[0]}_{result[0][1:]}",
                                   description=description)
            attempts = 3
        except:
            attempts += 1
            if attempts == 3:
                logger.warning(f"Could not extract sequence for {command}!")

    # seq_record = SeqRecord(seq, id=f"{os.path.basename(genome).split('.')[0]}_{result[0][1:]}", description=description)
    return seq_record


def make_subseq_record(
    sub_seq,
    genome_path,
    chr_name,
    start_ext,
    seq_start,
    seq_end,
    description="upstream"
):
    """
    Create SeqRecord using actual genomic coordinates derived from slicing.
    """

    #genome_name = os.path.basename(genome_path).split(".")[0]

    genomic_start = start_ext + seq_start
    genomic_end   = start_ext + seq_end

    seq_id = f"{chr_name}:{genomic_start}-{genomic_end}"

    return SeqRecord(
        Seq(str(sub_seq)),
        id=seq_id,
        description=description
    )

def align_with_parasail(s1, s2, align_viral_region=False):
    """
    Use parasail to align two sequences. Either flanking region or EVE candidate another ingroup species.

    Args:
        s1 (SeqRecord): Outgroup flank or EVE candidate sequence
        s2 (SeqRecord): Ingroup flank or potential viral ingroup target sequence
        align_viral_region (Boolean): True or False (EVE or flank)

    Returns: float, percentage of matching bases (and coordinates in target of semi-global where the EVE candidate aligns)

    """

    if (s1.seq == "" or s2.seq == "") and align_viral_region:
        return 0, None, None
    elif s1.seq == "" or s2.seq == "":
        return 0

    s1seq = str(s1.seq)
    s2seq = str(s2.seq)
    len_longer_seq = max(len(s1seq), len(s2seq))

    matrix = parasail.Matrix(MATRIX)

    if align_viral_region:
        result = parasail.sg_dx_trace(s1seq, s2seq, 400, 30, matrix)
    else:
        result = parasail.sg_trace(s1seq, s2seq, 400, 30, matrix)

    cigar_bytes = result.cigar.decode  # parasail -> bytes
    result_string = cigar_bytes.decode("utf-8")

    # Traceback alignment
    x = result.get_traceback()
    aln_s1 = x.query
    aln_s2 = x.ref

    # get start and end coordinates of alignment
    aln_start = None
    aln_end = None
    if align_viral_region:
        # Find positions in the alignment string where s1 (EVE) is non-gap.
        aln_start_raw = None
        aln_end_raw = None
        # Find positions in the alignment string where s1 (EVE) is non-gap.
        aln_start_raw = None
        aln_end_raw = None
        for i, c in enumerate(aln_s1):
            if c != "-":
                aln_start_raw = i
                break
        for i in range(len(aln_s1) - 1, -1, -1):
            if aln_s1[i] != "-":
                aln_end_raw = i
                break

        # Convert alignment-string positions to actual s2 (ingroup) sequence offsets
        # by counting non-gap characters in aln_s2 up to those positions.
        # Using raw alignment indices directly overcounts when aln_s2 has gaps
        # (insertions in EVE relative to ingroup, or when s2 is shorter than s1).
        if aln_start_raw is not None:
            aln_start = sum(1 for c in aln_s2[:aln_start_raw] if c != "-")
        if aln_end_raw is not None:
            aln_end = sum(1 for c in aln_s2[:aln_end_raw + 1] if c != "-")

    # count all matches in CIGAR string
    matches = 0
    for length, op in re.findall(r"(\d+)([=XID])", result_string):
        if op == "=":
            matches += int(length)

    # calc match score, percentage of matching bases
    if align_viral_region:
        match_score = matches / len(s1seq)
        logger.info(f"Viral region match score: {match_score}")
    else:
        match_score = matches / len_longer_seq
        logger.info(f"Flank match score: {match_score}")

    # Print alignment
    logger.debug(f"{s1.id}:\t{aln_s1}")
    logger.debug(f"{s2.id}:\t{aln_s2}")

    if align_viral_region:
        return match_score, aln_start, aln_end
    else:
        return match_score


def get_viral_coords(coords_middle, aln_start, aln_end, query_strand):
    """
    Calculate genomic coordinates of the EVE in the ingroup based on
    where the semi-global alignment placed it within the search window.
    Calculate genomic coordinates of the EVE in the ingroup based on
    where the semi-global alignment placed it within the search window.

    Args:
        coords_middle: Genomic coordinates of the ingroup search window ("chr:start-end")
        aln_start: Number of ingroup sequence bases before the EVE alignment starts
                   (non-gap chars in aln_s2 before the first non-gap char in aln_s1)
        aln_end:   Number of ingroup sequence bases up to and including the last
                   aligned EVE base (non-gap chars in aln_s2[:last_s1_pos+1])
        query_strand: Strand of the ingroup locus ('+' or '-')

    Returns: genomic coordinate string "chr:start-end"
    Returns: genomic coordinate string "chr:start-end"
    """
    chrom, coords = coords_middle.split(":")
    start, end = coords.split("-")
    start, end = int(start), int(end)
    # add offset from alignment to get coordinates of viral sequence
    if query_strand == "+":
        viral_start = start + aln_start
        viral_end = start + aln_end
    else:
        viral_start = end - aln_end
        viral_end = end - aln_start
    viral_coords_string = f"{chrom}:{viral_start}-{viral_end}"
    return viral_coords_string


def move_coords(chr, start, end, strand, extension_size, end_of_chrom):
    """
    Extends a region upstream depending on strand.
    Keeps original region intact and enlarges search space.

    Parameters
    ----------
    start, end : int
        Original coordinates
    strand : str
        '+' or '-'
    extension_size : int
        Total upstream extension
    end_of_chrom : int
        Chromosome length
    """

    start = int(start)
    end = int(end)

    if strand == "+":
        start_new = max(0, start - extension_size)
        end_new = end  # anchor end
    else:
        start_new = start  # anchor start
        end_new = min(end_of_chrom, end + extension_size)

    return chr, start_new, end_new


def align_extended_upstream_flanks(
    query_taxa,
    query_seqs_upstream_coords,
    query_taxa_dict,
    outgroup_upstream_coord,
    outgroup_downstream_coord,
    outgroup_chr,
    outgroup_name,
    chrom_sizes_dict,
    flanking_distance,
    flanking_score,
    max_flank_step_number=10
):
    """
    Extended flank approach for upstream flank confirmation.

    Instead of sliding a fixed-size window in lockstep, grows the comparison window
    from flanking_distance up to max_flank_step_number * flanking_distance in steps of
    flanking_distance (e.g. 50, 100, 150, ..., 500 bp). Both the query and outgroup
    windows always anchor at their respective locus boundaries and extend outward.
    Stops as soon as score >= flanking_score. Falls back to the best score seen.

    Updates query_taxa_dict in-place with 'score_upstream' and 'flankup_coords'.
    """
    outgroup_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{outgroup_name}/{outgroup_name}.2bit"

    for i, query_taxon in enumerate(query_taxa):

        if query_seqs_upstream_coords[i] is None or "query_coords" not in query_taxa_dict[query_taxon]:
            query_taxa_dict[query_taxon]["score_upstream"] = 0
            query_taxa_dict[query_taxon]["flankup_coords"] = None
            continue

        query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxon}/{query_taxon}.2bit"
        query_coords_str = query_taxa_dict[query_taxon]["query_coords"]
        query_chr, _, _, query_strand = query_coords_str.split(",")

        chr_flankup, coords_flankup = query_seqs_upstream_coords[i].split(":")
        start_flankup, end_flankup = map(int, coords_flankup.split("-"))

        # Locus boundary: where the upstream flank meets the insertion.
        # For + strand: end_flankup == query_start (left edge of insertion).
        # For - strand (after coord swap): start_flankup == query_end (right edge of insertion).
        locus_boundary_query = end_flankup if query_strand == "+" else start_flankup

        query_chrom_size = int(chrom_sizes_dict[query_taxon][query_chr])

        best_score = -1
        best_coords = None

        for step in range(1, max_flank_step_number + 1):
            window_size = step * int(flanking_distance)

            # Query window: grows upstream from locus boundary, strand-aware
            if query_strand == "+":
                q_start = max(0, locus_boundary_query - window_size)
                q_end = locus_boundary_query
            else:
                q_start = locus_boundary_query
                q_end = min(query_chrom_size, locus_boundary_query + window_size)

            # Outgroup window: always + strand, grows left from outgroup locus boundary
            out_start = max(0, outgroup_upstream_coord - window_size)
            out_end = outgroup_upstream_coord

            query_sub_record = get_seq(query_genome, chr_flankup, q_start, q_end, query_strand, "upstream")
            out_sub_record = get_seq(outgroup_genome, outgroup_chr, out_start, out_end, "+", "upstream")

            score = align_with_parasail(out_sub_record, query_sub_record)
            window_coords = f"{chr_flankup}:{q_start}-{q_end}"

            logger.debug(f"[ext_upstream] {query_taxon} step={step} window={window_size}bp score={score:.3f}")

            if query_taxon == "HLmyoDau2":
                print(f"{outgroup_chr}:{outgroup_upstream_coord}-{outgroup_downstream_coord}\t{out_sub_record.id}\t{query_sub_record.id}\t{score}\t{step}\t{query_strand}")

            if score > best_score:
                best_score = score
                best_coords = window_coords

            if score >= flanking_score:
                logger.info(f"[ext_upstream] {query_taxon}: passed at step={step} ({window_size}bp), score={score:.3f}")
                break

        query_taxa_dict[query_taxon]["score_upstream"] = best_score if best_score >= 0 else 0
        query_taxa_dict[query_taxon]["flankup_coords"] = best_coords


def _load_chain_file(chain_file_path):
    """Parse a (possibly gzipped) chain file into {chain_id (int): (header, blocks)}."""
    chain_map = {}
    opener = gzip.open if chain_file_path.endswith((".gz", ".gzip")) else open
    with opener(chain_file_path, "rt") as fh:
        current_header = None
        current_blocks = []
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("chain"):
                if current_header is not None:
                    cid = int(current_header.split()[-1])
                    chain_map[cid] = (current_header, current_blocks)
                current_header = line
                current_blocks = []
            else:
                parts = list(map(int, line.split()))
                current_blocks.append(parts)
        if current_header is not None:
            cid = int(current_header.split()[-1])
            chain_map[cid] = (current_header, current_blocks)
    return chain_map


def _load_chain_file_selective(chain_file_path, needed_ids):
    """
    Parse a (possibly gzipped) chain file, loading only chains whose IDs are in needed_ids.
    Stops reading as soon as all needed chains have been found.
    """
    needed_ids = set(int(i) for i in needed_ids)
    chain_map = {}
    opener = gzip.open if chain_file_path.endswith((".gz", ".gzip")) else open
    with opener(chain_file_path, "rt") as fh:
        current_header = None
        current_id = None
        current_blocks = []
        collecting = False
        for raw in fh:
            line = raw.strip()
            if not line:
                continue
            if line.startswith("chain"):
                if collecting and current_header is not None:
                    chain_map[current_id] = (current_header, current_blocks)
                    if len(chain_map) == len(needed_ids):
                        return chain_map
                current_id = int(line.split()[-1])
                collecting = current_id in needed_ids
                if collecting:
                    current_header = line
                    current_blocks = []
            elif collecting:
                parts = list(map(int, line.split()))
                current_blocks.append(parts)
        if collecting and current_header is not None:
            chain_map[current_id] = (current_header, current_blocks)
    return chain_map


def get_chain_by_id(chain_file_path, chain_id):
    """Return (header, blocks) for the given chain ID. Expects the file to be pre-loaded
    into _chain_cache via _preload_needed_chains; falls back to loading the full file if not."""
    chain_id = int(chain_id)
    if chain_file_path not in _chain_cache:
        logger.warning(
            f"Chain file {chain_file_path} was not pre-loaded; loading fully now (slow path)"
        )
        _chain_cache[chain_file_path] = _load_chain_file(chain_file_path)
    return _chain_cache[chain_file_path].get(chain_id, (None, None))


def extract_ungapped_flank_segments(chain_header, chain_blocks, flank_t_start, flank_t_end):
    """
    Walk a chain and return ungapped alignment segments that overlap
    [flank_t_start, flank_t_end) in target (outgroup, always +strand) coordinates.

    Returns:
        segments  : list of (t_start, t_end, q_start, q_end) in genomic +strand coords
        q_strand  : strand of the chain query ('+'  or '-')
        q_chr     : query chromosome name
    """
    parts = chain_header.split()
    # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
    t_start = int(parts[5])
    q_chr = parts[7]
    q_size = int(parts[8])
    q_strand = parts[9]
    q_start = int(parts[10])

    current_t = t_start
    current_q = q_start if q_strand == "+" else q_size - q_start

    segments = []
    for block in chain_blocks:
        if len(block) == 1:
            size, t_gap, q_gap = block[0], 0, 0
        else:
            size, t_gap, q_gap = block[0], block[1], block[2]

        bt_start = current_t
        bt_end = current_t + size

        if q_strand == "+":
            bq_start = current_q
            bq_end = current_q + size
        else:
            bq_end = current_q
            bq_start = current_q - size

        # Intersect with flank window
        ot_start = max(flank_t_start, bt_start)
        ot_end = min(flank_t_end, bt_end)
        if ot_start < ot_end:
            off_s = ot_start - bt_start
            off_e = bt_end - ot_end
            if q_strand == "+":
                oq_start = bq_start + off_s
                oq_end = bq_end - off_e
            else:
                oq_end = bq_end - off_s
                oq_start = bq_start + off_e
            segments.append((ot_start, ot_end, oq_start, oq_end))

        # Advance positions
        current_t = bt_end + t_gap
        if q_strand == "+":
            current_q = bq_end + q_gap
        else:
            current_q = bq_start - q_gap

    return segments, q_strand, q_chr


def _get_proximal_segments_up_to(segments, flank, target_bases, anchor=None):
    """
    Return the subset of segments within target_bases outgroup genomic distance
    from the insertion anchor, in ascending target-coordinate order.

    When anchor is given, filtering is by outgroup genomic position (target coords).
    This ensures the outgroup window grows by flanking_distance each step even when
    ingroup deletions leave fewer ungapped aligned blocks per unit of outgroup sequence.

    Without anchor (legacy fallback): accumulates segments by ungapped base count.
    """
    if anchor is not None:
        if flank == "upstream":
            # Include segments whose right end falls within [anchor - target_bases, anchor]
            return [seg for seg in segments if seg[1] > anchor - target_bases]
        else:
            # Include segments whose left start falls within [anchor, anchor + target_bases]
            return [seg for seg in segments if seg[0] < anchor + target_bases]

    # Legacy: accumulate by ungapped base count (insertion-proximal first)
    source = reversed(segments) if flank == "upstream" else iter(segments)
    selected = []
    total = 0
    for seg in source:
        selected.append(seg)
        total += seg[1] - seg[0]  # t_end - t_start (ungapped bases in this segment)
        if total >= target_bases:
            break
    if flank == "upstream":
        selected.reverse()
    return selected


def align_chain_flanks(
    query_taxa,
    query_taxa_dict,
    outgroup_upstream_coord,
    outgroup_downstream_coord,
    outgroup_chr,
    outgroup_name,
    flanking_distance,
    flanking_score,
    max_flank_step_number=10,
):
    """
    For each ingroup taxon, use the chain that originally identified the locus to
    extract only ungapped alignment blocks within the flank region.

    Alignment is iterative: starting from the insertion-proximal end, aligned bases
    are grown by flanking_distance per step (50 bp, 100 bp, … up to
    max_flank_step_number * flanking_distance). Alignment stops as soon as the score
    meets flanking_score. The best score seen across all steps is kept.

    After all taxa are processed, sets 'flank_failed' = True for any taxon where
    either flank could not reach flanking_score after all steps. Those taxa are
    later classified as '?' without running the semi-global alignment.

    Sets 'score_upstream', 'flankup_coords', 'score_downstream', 'flankdown_coords',
    and 'flank_failed' in query_taxa_dict in-place.
    """
    outgroup_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{outgroup_name}/{outgroup_name}.2bit"
    flank_window = max_flank_step_number * int(flanking_distance)
    min_ungapped = int(flanking_distance)  # require at least one step's worth of bases

    up_t_start = max(0, outgroup_upstream_coord - flank_window)
    up_t_end = outgroup_upstream_coord
    down_t_start = outgroup_downstream_coord
    down_t_end = outgroup_downstream_coord + flank_window

    for query_taxon in query_taxa:
        if "query_coords" not in query_taxa_dict[query_taxon]:
            query_taxa_dict[query_taxon]["score_upstream"] = 0
            query_taxa_dict[query_taxon]["flankup_coords"] = None
            query_taxa_dict[query_taxon]["score_downstream"] = 0
            query_taxa_dict[query_taxon]["flankdown_coords"] = None
            continue

        chain_id = query_taxa_dict[query_taxon].get("chain_id")
        if chain_id is None:
            query_taxa_dict[query_taxon]["score_upstream"] = 0
            query_taxa_dict[query_taxon]["flankup_coords"] = None
            query_taxa_dict[query_taxon]["score_downstream"] = 0
            query_taxa_dict[query_taxon]["flankdown_coords"] = None
            continue

        chain_file = (
            f"/projects/hillerlab/genome/gbdb-HL/{outgroup_name}/lastz/"
            f"vs_{query_taxon}/axtChain/{outgroup_name}.{query_taxon}.allfilled.chain.gz"
        )

        chain_header, chain_blocks = get_chain_by_id(chain_file, chain_id)
        if chain_header is None:
            logger.warning(
                f"Chain ID {chain_id} not found in {chain_file} for {query_taxon}"
            )
            query_taxa_dict[query_taxon]["score_upstream"] = 0
            query_taxa_dict[query_taxon]["flankup_coords"] = None
            query_taxa_dict[query_taxon]["score_downstream"] = 0
            query_taxa_dict[query_taxon]["flankdown_coords"] = None
            continue

        query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxon}/{query_taxon}.2bit"

        t_chr = chain_header.split()[2]
        if t_chr != outgroup_chr:
            logger.warning(
                f"Chain {chain_id} target chrom {t_chr} != expected {outgroup_chr} for {query_taxon}"
            )

        for flank, t_start, t_end, score_key, coords_key, anchor in [
            ("upstream", up_t_start, up_t_end, "score_upstream", "flankup_coords", outgroup_upstream_coord),
            ("downstream", down_t_start, down_t_end, "score_downstream", "flankdown_coords", outgroup_downstream_coord),
        ]:
            segments, q_strand, q_chr = extract_ungapped_flank_segments(
                chain_header, chain_blocks, t_start, t_end
            )

            if not segments:
                logger.debug(
                    f"[chain_flank] {query_taxon} {flank}: no ungapped blocks in window"
                )
                query_taxa_dict[query_taxon][score_key] = 0
                query_taxa_dict[query_taxon][coords_key] = None
                continue

            # Batch-fetch the full window for each side once; steps slice in memory.
            # Ingroup is always fetched as + strand; RC is applied per piece if needed.
            out_window = str(get_seq(outgroup_genome, outgroup_chr, t_start, t_end, "+", flank).seq)
            q_span_start = min(s[2] for s in segments)
            q_span_end = max(s[3] for s in segments)
            q_window = str(get_seq(query_genome, q_chr, q_span_start, q_span_end, "+", flank).seq)

            best_score = 0
            best_coords_str = None

            for step in range(1, max_flank_step_number + 1):
                target_bases = step * int(flanking_distance)
                step_segs = _get_proximal_segments_up_to(segments, flank, target_bases, anchor=anchor)

                if not step_segs:
                    if flank == "upstream":
                        _dbg_out_window = f"{outgroup_chr}:{max(0, anchor - target_bases)}-{anchor}"
                    else:
                        _dbg_out_window = f"{outgroup_chr}:{anchor}-{anchor + target_bases}"
                    logger.debug(
                        f"[chain_flank] {query_taxon} {flank} step={step}: "
                        f"no segments within {target_bases}bp of insertion anchor | "
                        f"outgroup_window={_dbg_out_window}"
                    )
                    continue

                out_parts = []
                q_parts = []
                clipped_q_all = []  # collect clipped ingroup coords for ingroup_window
                for seg_t_start, seg_t_end, seg_q_start, seg_q_end in step_segs:
                    # Clip segment to the outgroup window for this step so that
                    # segments straddling the boundary don't contribute bases beyond it.
                    if flank == "upstream":
                        clipped_t_start = max(seg_t_start, anchor - target_bases)
                        clipped_t_end = seg_t_end
                    else:
                        clipped_t_start = seg_t_start
                        clipped_t_end = min(seg_t_end, anchor + target_bases)

                    # Propagate clipping to ingroup coords (1:1 in an ungapped block).
                    leading_clip = clipped_t_start - seg_t_start
                    trailing_clip = seg_t_end - clipped_t_end
                    if q_strand == "+":
                        clipped_q_start = seg_q_start + leading_clip
                        clipped_q_end = seg_q_end - trailing_clip
                    else:
                        clipped_q_start = seg_q_start + trailing_clip
                        clipped_q_end = seg_q_end - leading_clip

                    clipped_q_all.extend([clipped_q_start, clipped_q_end])

                    out_piece = out_window[clipped_t_start - t_start : clipped_t_end - t_start]
                    q_piece = q_window[clipped_q_start - q_span_start : clipped_q_end - q_span_start]
                    if q_strand == "-":
                        q_piece = str(Seq(q_piece).reverse_complement())
                    if out_piece and q_piece:
                        out_parts.append(out_piece)
                        q_parts.append(q_piece)

                total_ungapped = sum(len(p) for p in out_parts)
                if total_ungapped < min_ungapped:
                    if flank == "upstream":
                        _dbg_out_window = f"{outgroup_chr}:{max(0, anchor - target_bases)}-{anchor}"
                    else:
                        _dbg_out_window = f"{outgroup_chr}:{anchor}-{anchor + target_bases}"
                    logger.debug(
                        f"[chain_flank] {query_taxon} {flank} step={step}: "
                        f"only {total_ungapped} ungapped bases, skipping | "
                        f"outgroup_window={_dbg_out_window}"
                    )
                    continue

                out_concat = SeqRecord(
                    Seq("".join(out_parts)),
                    id=f"{outgroup_name}_concat_{flank}",
                    description=flank,
                )
                q_concat = SeqRecord(
                    Seq("".join(q_parts)),
                    id=f"{query_taxon}_concat_{flank}",
                    description=flank,
                )
                score = align_with_parasail(out_concat, q_concat)

                q_start_step = min(s[2] for s in step_segs)
                q_end_step = max(s[3] for s in step_segs)
                step_coords_str = f"{q_chr}:{q_start_step}-{q_end_step}"

                out_t_start_step = min(s[0] for s in step_segs)
                out_t_end_step = max(s[1] for s in step_segs)
                # Clamp to the step's outgroup window boundary (mirrors the clip above)
                if flank == "upstream":
                    out_t_start_step = max(out_t_start_step, anchor - target_bases)
                else:
                    out_t_end_step = min(out_t_end_step, anchor + target_bases)
                out_segs_str = f"{outgroup_chr}:{out_t_start_step}-{out_t_end_step}"

                # Intended outgroup genomic window for this step (anchor ± target_bases)
                if flank == "upstream":
                    out_window_str = f"{outgroup_chr}:{max(0, anchor - target_bases)}-{anchor}"
                else:
                    out_window_str = f"{outgroup_chr}:{anchor}-{anchor + target_bases}"

                # Ingroup window: full genomic span of the clipped segments, including
                # any gaps/deletions between them — mirrors what you'd see in a genome browser.
                ingroup_window_str = f"{q_chr}:{min(clipped_q_all)}-{max(clipped_q_all)}"

                logger.debug(
                    f"[chain_flank] {query_taxon} {flank} step={step} "
                    f"({total_ungapped}bp ungapped): score={score:.3f} | "
                    f"outgroup_window={out_window_str} outgroup_segs={out_segs_str} "
                    f"ingroup_window={ingroup_window_str} ingroup_segs={step_coords_str}"
                )

                if score > best_score:
                    best_score = score
                    best_coords_str = step_coords_str

                if score >= flanking_score:
                    break

            query_taxa_dict[query_taxon][score_key] = best_score
            query_taxa_dict[query_taxon][coords_key] = best_coords_str

    # Set flank_failed flag for every taxon based on final scores.
    # Taxa that hit an early-exit continue above will have score 0 (< flanking_score),
    # so they are correctly flagged here without needing per-branch flag setting.
    for query_taxon in query_taxa:
        s_up = query_taxa_dict[query_taxon].get("score_upstream") or 0
        s_down = query_taxa_dict[query_taxon].get("score_downstream") or 0
        query_taxa_dict[query_taxon]["flank_failed"] = (
            s_up < flanking_score or s_down < flanking_score
        )


def align_flanks_and_insertion(header, line, outgroup_name, outgroup_path, reference, flanking_distance,
                               reference_loci_region_dict, chrom_sizes_dict, extension_range, flanking_score):
    """

    Args:
        header:
        line:
        outgroup_name:
        outgroup_path:
        reference:
        flanking_distance:
        reference_loci_region_dict:
        chrom_sizes_dict:

    Returns:

    """
    line = line.split("\t")
    header = header.split("\t")
    query_taxa = header[6:]
    query_taxa_dict = dict()
    query_taxa_dict["ref_site"] = dict()
    query_taxa_dict["ref_site"]["coords"] = line[0]
    query_taxa_dict["ref_site"]["top_evalue"] = line[4]
    query_taxa_dict["ref_site"]["virus"] = line[5]
    for qt in query_taxa:
        query_taxa_dict[qt] = dict()

    # check for insertions that are too large
    reference_genome_index = header.index(reference)
    try:
        ref_chrom, ref_start, ref_end, ref_strand = line[reference_genome_index].split(",")[:4]
    except ValueError:  # in case of empty line
        return None
    ref_start = int(ref_start)
    ref_end = int(ref_end)

    # remove viral loci that are more than 100kb in size
    if abs(ref_end - ref_start) > 100000:
        return None
    
    # parameters for flank comparison
    max_flank_step_number = 10

    outgroup_upstream_coord = int(line[2])
    outgroup_downstream_coord = int(line[3])
    outgroup_chr = line[1]

    # check for coordinates extending beyond the chromosome
    # if outgroup_upstream_coord - flanking_distance * max_flank_step_number > 0:
    #     outgroup_upstream_coord_ext = outgroup_upstream_coord - flanking_distance * max_flank_step_number
    # else:
    #     outgroup_upstream_coord_ext = 0

    # if outgroup_downstream_coord + flanking_distance * max_flank_step_number < int(chrom_sizes_dict[outgroup_name][outgroup_chr]):
    #     outgroup_downstream_coord_ext = outgroup_downstream_coord + flanking_distance * max_flank_step_number
    # else:
    #     outgroup_downstream_coord_ext = int(chrom_sizes_dict[outgroup_name][outgroup_chr])

    if outgroup_upstream_coord - flanking_distance > 0:
        outgroup_upstream_coord_ext = outgroup_upstream_coord - flanking_distance
    else:
        outgroup_upstream_coord_ext = 0

    if outgroup_downstream_coord + flanking_distance < int(chrom_sizes_dict[outgroup_name][outgroup_chr]):
        outgroup_downstream_coord_ext = outgroup_downstream_coord + flanking_distance
    else:
        outgroup_downstream_coord_ext = int(chrom_sizes_dict[outgroup_name][outgroup_chr])


    outgroup_seq_upstream = get_seq(outgroup_path, outgroup_chr, outgroup_upstream_coord_ext,
                                    outgroup_upstream_coord, "+",
                                    "upstream")
    outgroup_seq_middle = get_seq(outgroup_path, outgroup_chr, outgroup_upstream_coord, outgroup_downstream_coord, "+",
                                  "middle")
    outgroup_seq_downstream = get_seq(outgroup_path, outgroup_chr, outgroup_downstream_coord,
                                      outgroup_downstream_coord_ext
                                      ,
                                      "+", "downstream")

    query_seqs_upstream = []
    query_seqs_upstream_coords = []
    query_seqs_middle = []
    query_seqs_middle_coords = []
    query_seqs_downstream = []
    query_seqs_downstream_coords = []
    for i, query_coords in enumerate(line[6:]):
        # print(i)
        try:
            query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxa[i]}/{query_taxa[i]}.2bit"
        except IndexError:
            pprint.pprint(query_taxa)
            logger.error(f"{i} does not exist in {query_taxa}!")
            query_genome = None

        try:
            coord_parts = query_coords.split(",")
            query_chr, query_start, query_end, query_strand = coord_parts[:4]
            query_taxa_dict[query_taxa[i]]["query_coords"] = f"{query_chr},{query_start},{query_end},{query_strand}"
            query_taxa_dict[query_taxa[i]]["chain_id"] = coord_parts[4] if len(coord_parts) > 4 else None
            query_start = int(query_start)
            query_end = int(query_end)

            # extract sequences of size flanking distance from query taxon for comparison against ref
            query_seq_upstream_coords = f"{query_chr}:{query_start - flanking_distance}-{query_start}"
            query_seq_upstream = get_seq(query_genome, query_chr, query_start - flanking_distance, query_start,
                                         query_strand, "upstream")
            if query_taxa[i] == reference:
                viral_region_coords = reference_loci_region_dict[f"{query_chr}:{query_start}-{query_end}"]
                viral_region_chrom = viral_region_coords.split(":")[0]
                viral_region_start, viral_region_end = viral_region_coords.split(":")[1].split("-")
                query_seq_middle_coords = f"{viral_region_chrom}:{viral_region_start}-{viral_region_end}"
                query_seq_middle = get_seq(query_genome, viral_region_chrom, viral_region_start, viral_region_end,
                                           query_strand, "middle")
                query_taxa_dict[query_taxa[i]]["query_seq_middle"] = query_seq_middle
            else:
                query_seq_middle_coords = f"{query_chr}:{query_start}-{query_end}"
                query_seq_middle = get_seq(query_genome, query_chr, query_start, query_end, query_strand, "middle")
                query_taxa_dict[query_taxa[i]]["query_seq_middle"] = query_seq_middle

            query_seq_downstream_coords = f"{query_chr}:{query_end}-{query_end + flanking_distance}"
            query_seq_downstream = get_seq(query_genome, query_chr, query_end, query_end + flanking_distance,
                                           query_strand,
                                           "downstream")

            # switch upstream and downstream when on minus strand in query
            if query_strand == "-":
                query_seq_upstream, query_seq_downstream = query_seq_downstream, query_seq_upstream
                query_seq_upstream_coords, query_seq_downstream_coords = query_seq_downstream_coords, query_seq_upstream_coords
                query_seq_upstream.description = "upstream"
                query_seq_downstream.description = "downstream"

            query_seqs_upstream.append(query_seq_upstream)
            query_seqs_middle.append(query_seq_middle)
            query_seqs_downstream.append(query_seq_downstream)
            query_seqs_upstream_coords.append(query_seq_upstream_coords)
            query_seqs_middle_coords.append(query_seq_middle_coords)
            query_seqs_downstream_coords.append(query_seq_downstream_coords)

        except ValueError:
            logging.debug(f"{query_taxa[i]} has no chain for {query_taxa_dict["ref_site"]["coords"]}")
            query_seqs_upstream_coords.append(None)
            query_seqs_middle_coords.append(None)
            query_seqs_downstream_coords.append(None)
            query_seqs_upstream.append(SeqRecord(Seq(""), id=f"{query_taxa[i]}", description="upstream"))
            query_seqs_middle.append(SeqRecord(Seq(""), id=f"{query_taxa[i]}", description="middle"))
            query_seqs_downstream.append(SeqRecord(Seq(""), id=f"{query_taxa[i]}", description="downstream"))




    # --- Chain-based flank comparison (upstream and downstream) ---
    align_chain_flanks(
        query_taxa,
        query_taxa_dict,
        outgroup_upstream_coord,
        outgroup_downstream_coord,
        outgroup_chr,
        outgroup_name,
        flanking_distance,
        flanking_score,
        max_flank_step_number=max_flank_step_number,
    )

    # for i in range(len(query_seqs_upstream)):
    #
    #     # ---------------- QUERY SETUP ---------------- #
    #     query_coords = query_taxa_dict[query_taxa[i]]["query_coords"]
    #     query_chr, _, _, strand = query_coords.split(",")

    #     chr_flankup, coords_flankup = query_seqs_upstream_coords[i].split(":")
    #     start_flankup, end_flankup = map(int, coords_flankup.split("-"))
    #
    #     flank_length = int(flanking_distance)
    #     total_length = flank_length * max_flank_step_number
    #
    #     query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxa[i]}/{query_taxa[i]}.2bit"
    #
    #     chr_flankup, start_ext, end_ext = move_coords(
    #         chr_flankup, start_flankup, end_flankup, strand, total_length,
    #         int(chrom_sizes_dict[query_taxa[i]][query_chr])
    #     )
    #
    #     large_seq_record = get_seq(query_genome, chr_flankup, start_ext, end_ext, strand, "upstream")
    #     large_seq = str(large_seq_record.seq)
    #
    #     # ---------------- OUTGROUP SETUP ---------------- #
    #     outgroup_chr, coords = outgroup_seq_upstream.id.split("_", 1)[1].split(":")
    #     out_start, out_end = map(int, coords.split("-"))
    #     outgroup_strand = "+"
    #     outgroup_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{outgroup_name}/{outgroup_name}.2bit"
    #     outgroup_chr, out_start_ext, out_end_ext = move_coords(
    #         outgroup_chr, out_start, out_end, outgroup_strand, total_length,
    #         int(chrom_sizes_dict[outgroup_name][outgroup_chr])
    #     )
    #     outgroup_large_seq_record = get_seq(
    #         outgroup_genome, outgroup_chr, out_start_ext, out_end_ext, outgroup_strand, "upstream"
    #     )
    #     outgroup_large_seq = str(outgroup_large_seq_record.seq)
    #
    #     # ---------------- SAFETY CHECK ---------------- #
    #     if len(large_seq) < flank_length or len(outgroup_large_seq) < flank_length:
    #         continue
    #     if len(large_seq) != len(outgroup_large_seq):
    #         raise ValueError("Query and outgroup sequences differ in length")
    #
    #     best_score = -1
    #     best_coords = None
    #     found = False
    #     seq_len = len(large_seq)
    #
    #     # ---------------- SLIDING WINDOWS ---------------- #
    #     for step in range(max_flank_step_number):
    #         offset = step * flank_length
    #         end = seq_len - offset
    #         start = end - flank_length
    #         if start < 0:
    #             break
    #         sub_seq = large_seq[start:end]
    #         sub_seq_record = make_subseq_record(sub_seq, query_genome, chr_flankup, start_ext, start, end)
    #         out_end = seq_len - offset
    #         out_start = out_end - flank_length
    #         if out_start < 0:
    #             break
    #         out_sub_seq = outgroup_large_seq[out_start:out_end]
    #         out_sub_seq_record = make_subseq_record(
    #             out_sub_seq, outgroup_genome, outgroup_chr, out_start_ext, out_start, out_end
    #         )
    #         score_upstream = align_with_parasail(out_sub_seq_record, sub_seq_record)
    #         if score_upstream > best_score:
    #             best_score = score_upstream
    #             best_coords = sub_seq_record.id
    #         if score_upstream >= flanking_score:
    #             query_taxa_dict[query_taxa[i]]["score_upstream"] = score_upstream
    #             query_taxa_dict[query_taxa[i]]["flankup_coords"] = sub_seq_record.id
    #             found = True
    #             break
    #
    #     # ---- FALLBACK ----
    #     if not found and best_score >= 0:
    #         query_taxa_dict[query_taxa[i]]["score_upstream"] = best_score
    #         query_taxa_dict[query_taxa[i]]["flankup_coords"] = best_coords

    # for i in range(len(query_seqs_upstream)):
    #     query_coords = query_taxa_dict[query_taxa[i]]["query_coords"]
    #     query_chr, _, _, strand = query_coords.split(",")

    #     chr_flankup, coords_flankup = query_seqs_upstream_coords[i].split(":")
    #     start_flankup, end_flankup = map(int, coords_flankup.split("-"))

    #     flank_length = int(flanking_distance)
    #     total_length = flank_length * max_flank_step_number

    #     query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxa[i]}/{query_taxa[i]}.2bit"

    #     chr_flankup, start_ext, end_ext = move_coords(
    #         chr_flankup,
    #         start_flankup,
    #         end_flankup,
    #         strand,
    #         total_length,
    #         int(chrom_sizes_dict[query_taxa[i]][query_chr])
    #     )

    #     large_seq_record = get_seq(
    #         query_genome,
    #         chr_flankup,
    #         start_ext,
    #         end_ext,
    #         strand,
    #         "upstream"
    #     )

    #     large_seq = str(large_seq_record.seq)
    #     outgroup_seq_upstream_seq = str(outgroup_seq_upstream.seq)


    #     if len(large_seq) < flank_length:
    #         continue

    #     best_score = -1
    #     best_coords = None
    #     found = False

    #     for step in range(max_flank_step_number):
    #         offset = step * flank_length
    #         end = len(large_seq) - offset
    #         start = end - flank_length

    #         sub_seq = large_seq[start:end]

    #         if len(sub_seq) < flank_length:
    #             break

    #         sub_seq_record = make_subseq_record(
    #             sub_seq,
    #             query_genome,
    #             chr_flankup,
    #             start_ext,
    #             start,
    #             end,
    #         )


    #         out_end = len(outgroup_seq_upstream_seq) - offset
    #         out_start = out_end - flank_length

    #         out_sub_seq = outgroup_seq_upstream_seq[out_start:out_end]

    #         if len(out_sub_seq) < flank_length:
    #             break

    #         score_upstream = align_with_parasail(out_sub_seq, sub_seq_record)

    #         #logger.error(f"{query_taxa[i]} {sub_seq_record.id}")
    #         #logger.error(f"{query_taxa[i]} {sub_seq_record.seq}")


    #         print(f"outgroup flank id: {outgroup_seq_upstream.id}")
    #         #print(f"{outgroup_name}:\t{chr_flankup}\t{start_ext + start}\t{start_ext + end}\t{outgroup_chr}:{outgroup_upstream_coord}-{outgroup_downstream_coord}\t{score_upstream*1000}\t{strand}")

    #         if query_taxa[i] == "HLmyoDau2":
    #             print(f"{query_taxa[i]}:\t{chr_flankup}\t{start_ext + start}\t{start_ext + end}\t{outgroup_chr}:{outgroup_upstream_coord}-{outgroup_downstream_coord}\t{score_upstream*1000}\t{strand}")

    #         # Track best score regardless
    #         if score_upstream > best_score:
    #             best_score = score_upstream
    #             best_coords = sub_seq_record.id

    #         if score_upstream >= flanking_score:
    #             query_taxa_dict[query_taxa[i]]["score_upstream"] = score_upstream

    #             if strand == "+":
    #                 new_start = start_flankup - offset
    #                 new_end = end_flankup - offset
    #             else:
    #                 new_start = start_flankup + offset
    #                 new_end = end_flankup + offset

    #             query_taxa_dict[query_taxa[i]]["flankup_coords"] = (
    #                 f"{chr_flankup}:{new_start}-{new_end}"
    #             )

    #             found = True
    #             break

    #     if not found and best_score >= 0:
    #         query_taxa_dict[query_taxa[i]]["score_upstream"] = best_score
    #         query_taxa_dict[query_taxa[i]]["flankup_coords"] = best_coords


    # downstream flank scores are now set by align_chain_flanks above

    # extend middle seq if flanks don't meet threshold
    #extension_range = 100000
    for i in range(len(query_taxa)):
        if query_taxa_dict[query_taxa[i]].get("flank_failed", False):
            query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"] = None
            query_taxa_dict[query_taxa[i]]["query_seq_middle_coords_extended"] = None
            continue
        if "query_coords" in query_taxa_dict[query_taxa[i]]:
            query_coords = query_taxa_dict[query_taxa[i]]["query_coords"]
            query_chr, query_start, query_end, query_strand = query_coords.split(",")
            query_start_new = int(query_start)
            query_end_new = int(query_end)
            if query_taxa_dict[query_taxa[i]]["score_upstream"] < flanking_score:
                if query_strand == "+":
                    if (query_start_new - extension_range) > 0:
                        query_start_new -= extension_range
                    else:
                        query_start_new = 0
                else:
                    if (query_end_new + extension_range) < int(chrom_sizes_dict[query_taxa[i]][query_chr]):
                        query_end_new += extension_range
                    else:
                        query_end_new = int(chrom_sizes_dict[query_taxa[i]][query_chr])
            if query_taxa_dict[query_taxa[i]]["score_downstream"] < flanking_score:
                if query_strand == "+":
                    if (query_end_new + extension_range) < int(chrom_sizes_dict[query_taxa[i]][query_chr]):
                        query_end_new += extension_range
                    else:
                        query_end_new = int(chrom_sizes_dict[query_taxa[i]][query_chr])
                else:
                    if (query_start_new - extension_range) > 0:
                        query_start_new -= extension_range
                    else:
                        query_start_new = 0
            if query_taxa_dict[query_taxa[i]]["score_upstream"] < flanking_score or query_taxa_dict[query_taxa[i]][
                "score_downstream"] < flanking_score:
                query_seq_middle_coords_extended = f"{query_chr}:{query_start_new}-{query_end_new}"
                query_genome = f"/beegfs/projects/hillerlab/genome/gbdb-HL/{query_taxa[i]}/{query_taxa[i]}.2bit"
                query_seq_middle_extended = get_seq(query_genome, query_chr, query_start_new, query_end_new,
                                                    query_strand,
                                                    "middle_extended")
                query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"] = query_seq_middle_extended
                query_taxa_dict[query_taxa[i]]["query_seq_middle_coords_extended"] = query_seq_middle_coords_extended
            else:
                query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"] = None
                query_taxa_dict[query_taxa[i]]["query_seq_middle_coords_extended"] = None
        else:
            query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"] = None
            query_taxa_dict[query_taxa[i]]["query_seq_middle_coords_extended"] = None

    # compare inserted sequences of queries against query where originally EVEs were found
    ref_query_middle = query_taxa_dict[reference]["query_seq_middle"]
    ref_query_middle_coords = str(query_taxa_dict[reference]["query_seq_middle"].id).split("_",1)[1]
    query_taxa_dict[reference]["viral_alignment_coords"] =  ref_query_middle_coords
    for i in range(len(query_seqs_middle)):
        if query_taxa_dict[query_taxa[i]].get("flank_failed", False):
            query_taxa_dict[query_taxa[i]]["score_middle"] = None
            query_taxa_dict[query_taxa[i]]["viral_alignment_coords"] = None
            query_taxa_dict[query_taxa[i]]["middle_coords"] = query_seqs_middle_coords[i]
            continue
        if query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"]:
            if len(query_seqs_middle[i]) <= (extension_range * 2 + 100000):
                # score_middle = align_with_prank(ref_query_middle, query_seqs_middle[i])
                score_middle, aln_start, aln_end = align_with_parasail(ref_query_middle,
                                                                       query_taxa_dict[query_taxa[i]][
                                                                           "query_seq_middle_extended"], True)
                if aln_start is not None and aln_end is not None:
                    _, _, _, query_strand = query_taxa_dict[query_taxa[i]]["query_coords"].split(",")
                    viral_alignment_coords = get_viral_coords(
                        query_taxa_dict[query_taxa[i]]["query_seq_middle_coords_extended"], aln_start, aln_end,
                        query_strand)
                else:
                    viral_alignment_coords = None
                query_taxa_dict[query_taxa[i]]["viral_alignment_coords"] = viral_alignment_coords

            else:
                score_middle = -1
                query_taxa_dict[query_taxa[i]]["viral_alignment_coords"] = None
        else:
            if len(query_seqs_middle[i]) <= 200000:
                # score_middle = align_with_prank(ref_query_middle, query_seqs_middle[i])
                score_middle, aln_start, aln_end = align_with_parasail(ref_query_middle, query_seqs_middle[i], True)
                if aln_start is not None and aln_end is not None:
                    _, _, _, query_strand = query_taxa_dict[query_taxa[i]]["query_coords"].split(",")
                    viral_alignment_coords = get_viral_coords(
                        query_seqs_middle_coords[i], aln_start, aln_end, query_strand)
                else:
                    viral_alignment_coords = None
                query_taxa_dict[query_taxa[i]]["viral_alignment_coords"] = viral_alignment_coords
            else:
                score_middle = -1
                query_taxa_dict[query_taxa[i]]["viral_alignment_coords"] = None

        query_taxa_dict[query_taxa[i]]["score_middle"] = score_middle
        query_taxa_dict[query_taxa[i]]["middle_coords"] = query_seqs_middle_coords[i]

    # append the outgroup, only the insertion will later decide if the insertion is present in the outgroup
    outgroup_middle_score, aln_start, aln_end = align_with_parasail(ref_query_middle, outgroup_seq_middle, True)
    outgroupname = os.path.basename(os.path.dirname(outgroup_path))
    query_taxa_dict[outgroupname] = dict()

    outgroup_middle_coords = f"{outgroup_chr}:{outgroup_upstream_coord}-{outgroup_downstream_coord}"
    viral_alignment_coords = get_viral_coords(
        outgroup_middle_coords, aln_start, aln_end, "+")
    query_taxa_dict[outgroupname]["viral_alignment_coords"] = viral_alignment_coords

    query_taxa_dict[outgroupname]["score_upstream"] = 1.0
    query_taxa_dict[outgroupname]["score_downstream"] = 1.0
    query_taxa_dict[outgroupname]["score_middle"] = outgroup_middle_score
    query_taxa_dict[outgroupname][
        "flankup_coords"] = f"{outgroup_chr}:{outgroup_upstream_coord - flanking_distance * max_flank_step_number}-{outgroup_upstream_coord}"
    query_taxa_dict[outgroupname][
        "flankdown_coords"] = f"{outgroup_chr}:{outgroup_downstream_coord}-{outgroup_downstream_coord + flanking_distance * max_flank_step_number}"
    query_taxa_dict[outgroupname][
        "middle_coords"] = outgroup_middle_coords
    query_taxa_dict[outgroupname]["query_seq_middle_coords_extended"] = None
    query_taxa_dict[outgroupname]["query_seq_middle_extended"] = None

    logger.info(f"Finished all alignments for {line[reference_genome_index]}")

    return query_taxa_dict


# safely get only 3 decimals
def safe_format(val):
    try:
        return f"{float(val):.3f}"
    except (ValueError, TypeError):
        return str(val)


def get_leaf(tree, name):
    """Returns leaf node from ETE3 tree."""
    nodes = tree.search_nodes(name=name)
    if not nodes:
        raise KeyError(f"Species '{name}' not found in tree (exact match required).")
    # if there are multiple matches, return the first leaf match
    for n in nodes:
        if n.is_leaf():
            return n
    return nodes[0]


def get_evol_distance_threshold_recuction(reference, query, insertion_score_upper_base, insertion_score_lower_base,
                                          tree_path, reduction_factor=4):
    """
    Adjust the threshold to consider an EVE present, ambiguous, or absent based on evolutionary distance.

    Args:
        reference (str): Name of reference species, i.e. HLmyoMyo6
        query (str): Name of query species that was the target in the semi-global alignment, i.e. HLmyoLuc2
        insertion_score_upper_base (float): Threshold that needs to be surpassed to consider an EVE present if the evol. distance between species is (theoretically) 0 Mya
        insertion_score_lower_base (float): Threshold below which the EVE is considered absent if the evol. distance between species is (theoretically) 0 Mya
        tree_path (str): Path to tree that has branch lenghts in My
        reduction_factor (int or float): Factor by which the thresholds should be lowered.
            Corresponds to how many My are needed to reduce the thresholds by 1%. I.e. if reduction_factor=4 and reference and query are 20 My apart, the thresholds get lowered by 0.05.
    Returns: floats, 2 new thresholds

    """
    insertion_score_lower_cutoff = 0.3
    insertion_score_upper_cutoff = 0.65

    with open(tree_path) as file:
        newick_string = file.read().strip()
        tree = Tree(newick_string, format=1)

    ref_node = get_leaf(tree, reference)
    query_node = get_leaf(tree, query)

    mrca = tree.get_common_ancestor(ref_node, query_node)

    ref_distance = ref_node.get_distance(mrca)
    query_distance = query_node.get_distance(mrca)

    new_insertion_score_upper = insertion_score_upper_base
    new_insertion_score_lower = insertion_score_lower_base

    # floor down for comparison because branch lengths are truncated...
    if math.floor(ref_distance) != math.floor(query_distance):
        logger.warning(f"Time to MRCA of {reference} and {query_distance} is unequal!")
    else:
        # calculate sequence similarity threshold reduction, assumption is 1% reduction == 4 My evol distance, 20 My to MRCA -> 0.05 threshold reduction
        reduction = (float(ref_distance) / reduction_factor) / 100
        new_insertion_score_upper = round(insertion_score_upper_base - reduction, 2)
        new_insertion_score_lower = round(insertion_score_lower_base - reduction, 2)

    if new_insertion_score_upper < insertion_score_upper_cutoff:
        new_insertion_score_upper = insertion_score_upper_cutoff
    if new_insertion_score_lower < insertion_score_lower_cutoff:
        new_insertion_score_lower = insertion_score_lower_cutoff

    return new_insertion_score_upper, new_insertion_score_lower


def verfiy_indel(list_of_query_taxa_dict, evidence_header, output, flanking_score, insertion_score_upper_base,
                 insertion_score_lower_base, query_species, outgroup, reference, tree=None):
    """
    Decides whether an EVE is present (+), ambiguous (?), or absent (-) based on scores calculated by align_flanks_and_insertion().

    Args:
        list_of_query_taxa_dict (list): List of dictionaries.
            Each dictionary corresponds to an EVE/line in the evidence file.
            The keys are species names, and the values are dictionaries with information about all coordinates and scores for that EVE in that species.
        evidence_header (str): First line of the evidence file. Contains species names and column headers.
        output (str): Path to output file.
        flanking_score (float): Minimal score that needs to be reached to establish an EVE flank.
        insertion_score_upper_base (float): Base threshold that needs to be surpassed to consider an EVE present. May be lowered by evolutionary distance if tree is supplied.
        insertion_score_lower_base (float): Base threshols below which an EVE is considered absent. May be lowered by evolutionary distance if tree is supplied.
        query_species (list): List of species names.
        outgroup (str): Name of outgroup species, i.e. HLrhiFer5
        reference (str): Name of reference species, i.e. HLmyoMyo6
        tree (str): Path to tree that has branch lenghts in My.

    Returns: None.

    """
    with open(output, "w") as file:
        file.write(f"{evidence_header}\n")
        query_species.insert(0, outgroup)
        for query_taxa_dict in list_of_query_taxa_dict:
            # line = f"{query_taxa_dict["ref_site"]["coords"]}\t{query_taxa_dict["ref_site"]["top_evalue"]}\t{query_taxa_dict["ref_site"]["virus"]}\t"
            line = ""
            # for key in query_taxa_dict:
            for key in query_species:
                if key == "ref_site":
                    continue
                logger.debug(f'Calculating scores for {key} in {query_taxa_dict["ref_site"]["coords"]}')
                try:
                    score_up = float(query_taxa_dict[key]["score_upstream"])
                    score_down = float(query_taxa_dict[key]["score_downstream"])
                    score_middle_raw = query_taxa_dict[key]["score_middle"]
                except KeyError:  # in case of empty key -> no chain was covering that position
                    line += f"{key}_{"?"}\t{"~"}\t{"~"}\t{key}_{None}\t{"~"}\t{key}_{None}\t{"~"}\t{key}_{None}\t{key}_{None}\t{key}_{None}\t"
                    continue

                # Flank(s) failed after all steps: force ambiguous, skip semi-global
                if score_middle_raw is None:
                    final_score = round((score_up + score_down) / 2, 2)
                    line += (
                        f"{key}_?\t"
                        f"{safe_format(final_score)}\t"
                        f"{safe_format(score_up)}\t"
                        f"{key}_{query_taxa_dict[key]['flankup_coords']}\t"
                        f"{safe_format(score_down)}\t"
                        f"{key}_{query_taxa_dict[key]['flankdown_coords']}\t"
                        f"~\t"
                        f"{key}_{query_taxa_dict[key]['middle_coords']}\t"
                        f"{key}_{None}\t"
                        f"{key}_{None}\t"
                    )
                    continue

                score_middle = float(score_middle_raw)

                # get custom sequence similarity thresholds
                if tree:
                    insertion_score_upper, insertion_score_lower = get_evol_distance_threshold_recuction(reference, key,
                                                                                                         insertion_score_upper_base,
                                                                                                         insertion_score_lower_base,
                                                                                                         tree)

                    logger.info(
                        f"New insertion thresholds calculated for EVE {query_taxa_dict["ref_site"]["coords"]} and {key}. insertion_score_upper is {insertion_score_upper} and insertion_score_lower is {insertion_score_lower}.")

                else:
                    insertion_score_upper = insertion_score_upper_base
                    insertion_score_lower = insertion_score_lower_base

                # if both flanks pass threshold and the insertion passes the upper threshold -> +
                # if both flanks pass threshold, but the insertion doesn't pass the lower threshold -> -
                # if flanks don't pass, extend search space
                if score_up >= flanking_score and score_down >= flanking_score and score_middle >= insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 3)
                    result = "+"
                elif score_up >= flanking_score and score_down >= flanking_score and insertion_score_lower <= score_middle < insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 3)
                    result = "?"
                elif score_up >= flanking_score and score_down >= flanking_score and score_middle < insertion_score_lower:
                    score_absent = 1 - score_middle
                    final_score = round(sum([score_up, score_down, score_absent]) / 3, 3)
                    result = "-"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and score_middle >= insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 3)
                    result = "+"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and insertion_score_lower <= score_middle < insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 3)
                    result = "?"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and score_middle < insertion_score_lower:
                    score_absent = 1 - score_middle
                    final_score = round(sum([score_up, score_down, score_absent]) / 3, 3)
                    result = "-"
                else:
                    logger.info(
                        f"{query_taxa_dict["ref_site"]["coords"]}:\t{key} could not be properly classified.\tflankup:{score_up}\tflankdown:{score_down}\tmiddle:{score_middle}")
                    final_score = "~"
                    result = "?"

                # try:
                if key == "HLrhiFer5":
                    pass
                try:
                    # line += f"{key}_{result}\t{final_score:.2f}\t{score_up:.2f}\t{key}_{query_taxa_dict[key]["flankup_coords"]}\t{score_down:.2f}\t{key}_{query_taxa_dict[key]["flankdown_coords"]}\t{score_middle:.2f}\t{key}_{query_taxa_dict[key]["middle_coords"]}\t"
                    line += (
                        f"{key}_{result}\t"
                        f"{safe_format(final_score)}\t"
                        f"{safe_format(score_up)}\t"
                        f"{key}_{query_taxa_dict[key]['flankup_coords']}\t"
                        f"{safe_format(score_down)}\t"
                        f"{key}_{query_taxa_dict[key]['flankdown_coords']}\t"
                        f"{safe_format(score_middle)}\t"
                        f"{key}_{query_taxa_dict[key]['middle_coords']}\t"
                        f"{key}_{query_taxa_dict[key]['query_seq_middle_coords_extended']}\t"
                        f"{key}_{query_taxa_dict[key]['viral_alignment_coords']}\t"
                    )
                except KeyError as e:
                    print(f"Missing key in query_taxa_dict: {e}")
                    print(f"Key:{key}")

            # move outgroup logs to front of line
            # outgroup_logs = line.split("\t")[-9:]
            # query_logs = line.split("\t")[:-9]
            # log_elements = [query_taxa_dict["ref_site"]["coords"], query_taxa_dict["ref_site"]["top_evalue"], query_taxa_dict["ref_site"]["virus"]] + outgroup_logs + query_logs
            log_elements = [query_taxa_dict["ref_site"]["coords"], query_taxa_dict["ref_site"]["top_evalue"],
                            query_taxa_dict["ref_site"]["virus"]] + line.split("\t")
            log_elements = [x for x in log_elements if x != ""]
            line = "\t".join(log_elements)
            file.write(f"{line}\n")


def get_chrom_sizes(query_species_list):
    """
    Create dictionary with sizes of every chromosome for all query species.
    :param query_species_list: List of query species
    :return: Dictionary with query species as keys and dictionaries with chromosome names as keys.
    """
    genome_path = Path("/projects/hillerlab/genome/gbdb-HL")
    chrom_sizes_dict = dict()

    for query_species in query_species_list:
        chrom_sizes_dict[query_species] = dict()
        chrom_file = genome_path / query_species / "chrom.sizes"
        with chrom_file.open(encoding="utf-8") as file:
            lines = file.read().splitlines()
        for line in lines:
            chrom, size = line.split("\t")
            chrom_sizes_dict[query_species][chrom] = size

    return chrom_sizes_dict


def check_overlap(locus, blacklist, fraction, flanking_distance=0):
    """
    Check if locus is covered >=fraction by any blacklisted locus,
    or if it covers >=fraction of any blacklisted locus.

    Args:
        locus (str): Locus to be checked in the format chrom:start-end
        blacklist (list): List of blacklisted locus
        fraction (float): Fraction of blacklisted locus coverage
        flanking_distance (int): Number of flanking bases (on each side) to consider when caluculation overlap of outgroup loci.

    Returns: Boolean (True -> blacklisted)

    """

    chrom, coords = locus.split(":")
    start, end = map(int, coords.split("-"))
    start = max(1, start - flanking_distance)
    end += flanking_distance
    locus_len = end - start + 1

    if not blacklist:
        return False

    # Convert blacklist to DataFrame
    df = pd.DataFrame([bl.split(":") for bl in blacklist], columns=["chrom", "coords"])
    try:
        df[["start", "end"]] = df["coords"].str.split("-", expand=True).astype(int)
    except:
        bad_rows = df[~df["coords"].str.contains("-", na=False)]
        print("Malformed coords:")
        print(bad_rows)

    df = df.drop(columns="coords")

    # Filter same chromosome
    df = df[df["chrom"] == chrom]
    if df.empty:
        return False

    # Vectorized overlap calculation
    overlap_start = df["start"].clip(lower=start)
    overlap_end = df["end"].clip(upper=end)
    overlap_len = (overlap_end - overlap_start + 1).clip(lower=0)

    bl_lengths = df["end"] - df["start"] + 1

    logger.info(f"df:{df}")
    logger.info(f"overlap_len:{overlap_len}")
    logger.info(f"locus_len:{locus_len}")
    logger.info(f"bl_lengths:{bl_lengths}")

    # Condition: overlap covers >=fraction of locus OR >=fraction of blacklist
    cond = (overlap_len / locus_len >= fraction) | (overlap_len / bl_lengths >= fraction)
    # blacklist_cover_fraction = 0.1
    # cond = (overlap_len / locus_len >= fraction) & (overlap_len / bl_lengths >= blacklist_cover_fraction)
    logger.warning(f"cond:{cond}")
    return cond.any()


def _preload_needed_chains(passed_lines, outgroup_name):
    """
    Scan all input lines once, collect every chain ID needed per outgroup→ingroup chain file,
    then load only those chains into _chain_cache with a single selective pass per file.
    This avoids loading entire chain files (millions of chains) into memory.
    """
    header_taxa = passed_lines[0].split("\t")[6:]
    needed: dict[str, set] = {}
    for line in passed_lines[1:]:
        if not line:
            continue
        fields = line.split("\t")
        for i, taxon in enumerate(header_taxa):
            if 6 + i >= len(fields):
                continue
            coord_parts = fields[6 + i].split(",")
            if len(coord_parts) > 4 and coord_parts[4] not in ("", "None"):
                chain_file = (
                    f"/projects/hillerlab/genome/gbdb-HL/{outgroup_name}/lastz/"
                    f"vs_{taxon}/axtChain/{outgroup_name}.{taxon}.allfilled.chain.gz"
                )
                needed.setdefault(chain_file, set()).add(int(coord_parts[4]))

    for chain_file, chain_ids in needed.items():
        logger.info(f"Pre-loading {len(chain_ids)} chains from {chain_file}")
        _chain_cache[chain_file] = _load_chain_file_selective(chain_file, chain_ids)


def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="The path of the custom sites tsv file that contains the coordinates of query vs outgroup vs query. "
             "It should only contain coordinates that passed the reciprocal chain test."
    )

    parser.add_argument(
        "--outgroup",
        type=str,
        required=True,
        help="The name of the outgroup genome."
    )

    parser.add_argument(
        "-f", "--flankingdistance",
        type=str,
        required=True,
        help="The size of the flanking distance on the sides of the indel."
    )

    parser.add_argument(
        "-r", "--reference",
        type=str,
        required=True,
        help="The assembly in which the EVEs were found initially and that was used to prepare the search sites in the outgroup."
    )

    parser.add_argument(
        "-m", "--regions_for_mapping",
        type=str,
        required=True,
        help="The file with the viral regions in the reference used for initial mapping to the outgroup."
    )

    parser.add_argument(
        "--blacklist",
        type=str,
        required=False,
        help="The loci that don't need be verified anymore because other runs already did it."
    )

    parser.add_argument(
        "--output",
        type=str,
        required=True,
        help="The name of the output file."
    )

    parser.add_argument(
        "-v", "--verbose",
        action='store_true',
        help="Verbose output. Prints the aligned sequences upstream, downstream and the insertion sequence."
    )

    parser.add_argument(
        "--flankingscore",
        type=str,
        required=False,
        default=0.65,
        help="Threshold of aligning sequences in both flanks of a viral indel to reach, for it to be counted as the same locus."
    )

    parser.add_argument(
        "--insertionscore_upper",
        type=str,
        required=False,
        # default=0.4,
        default=0.75,
        help="Sequence threshold in a viral indel relative to the reference for counting it as the same insertion."
    )

    parser.add_argument(
        "--insertionscore_lower",
        type=str,
        required=False,
        # default=0.15,
        default=0.4,
        help="Sequence threshold in a viral indel relative to the reference for counting it as absent."
    )

    parser.add_argument(
        "--fraction",
        type=float,
        required=False,
        default=0.5,
        help="The minimal amount of overlap for a blacklisted locus and a potential EVE to be considered identical."
    )

    parser.add_argument(
        "--tree",
        type=str,
        required=False,
        help="The tree to be used to estimate evolutionary distance and adapt sequence similarity thresholds. Branch lengths need to be in My."
    )

    parser.add_argument(
        "--extension",
        type=int,
        required=False,
        default=100000,
        help="The range by which to extend the search space during semi-global alignment when flank thresholds are not met."
    )

    parser.add_argument(
        "--reclassify_lqtd",
        type=str,
        required=False,
        help="Path to a JSON object containing a list of query_taxa_dicts with alignment scores from a previous run. Skips alignment and " \
        "reclassifies all EVE candidates."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    input_file = args.input
    outgroup_genome = args.outgroup
    # query_path = args.queries
    reference = args.reference
    regions_for_mapping_file = args.regions_for_mapping
    flanking_distance = int(args.flankingdistance)
    blacklist_file = args.blacklist
    output_file = args.output
    flanking_score = float(args.flankingscore)
    insertion_score_upper = float(args.insertionscore_upper)
    insertion_score_lower = float(args.insertionscore_lower)
    fraction = args.fraction
    tree_path = args.tree
    extension_range = int(args.extension)
    reclassify_lqtd = args.reclassify_lqtd
    

    # read tree for test
    # x, y = get_evol_distance_threshold_recuction("HLmyoMyo6", "HLmyoDau2", insertion_score_upper, insertion_score_lower,
    #                                             tree_path)
    # print(x, y)
    # sys.exit(0)

    # Create .log filename based on output file
    log_file = f"{args.output}.log"
    # Set up logger *after* parsing args
    setup_logger(log_file, verbose=args.verbose)

    with open(input_file) as file:
        lines = file.read().splitlines()
        lines = [l.strip() for l in lines]

    passed_lines = [lines[0]]
    removed_loci = []

    # create dictionary with all insertion sequences of reference as keys and  as value
    # the start coord of the first EVE candidate and end coord of last EVE candidate in that insertion sequence
    try:
        reference_index = lines[0].split("\t").index(reference)
    except:
        logger.error("Reference sites were not found exiting...")
        raise Exception("Reference sites were not found exiting...")
    reference_insertion_loci = [l.split("\t")[reference_index] for l in lines[1:]]
    reference_loci_region_dict = create_reference_loci_region_dict(reference_insertion_loci,
                                                                   regions_for_mapping_file)

    if blacklist_file:
        try:
            with open(blacklist_file) as file:
                blacklisted_lines = file.read().splitlines()

            blacklisted_coordinates_outgroup = []
            blacklisted_coordinates_ingroup = []
            for b_line in blacklisted_lines:
                b_line_outgroup, _, b_line_ingroup = b_line.split("\t")
                blacklisted_coordinates_outgroup.append(b_line_outgroup)
                blacklisted_coordinates_ingroup.extend([bl for bl in b_line_ingroup.split(",")])

            # remove blacklisted loci
            for line in lines[1:]:
                outgroup_locus = line.split("\t")[0]
                blacklisted_outgroup = check_overlap(outgroup_locus, blacklisted_coordinates_outgroup, fraction,
                                                     flanking_distance)

                # if outgroup locus overlaps with blacklist,
                # check ingroup locus to account for multiple EVEs on same insertion sequence identified by one outgroup locus
                if blacklisted_outgroup:
                    ingroup_reference_index = lines[0].split("\t").index(f"{reference}")
                    reference_insertion_coords = line.split("\t")[ingroup_reference_index]
                    r_chrom, r_start, r_end, _ = reference_insertion_coords.split(",")[:4]
                    reference_insertion_coords_formatted = f"{r_chrom}:{r_start}-{r_end}"
                    blacklisted_ingroup = check_overlap(reference_loci_region_dict[reference_insertion_coords_formatted],
                                                        blacklisted_coordinates_ingroup, fraction)
                    if blacklisted_ingroup:  # remove only if outgroup locus and ingroup locus is blacklisted
                        removed_loci.append((outgroup_locus, reference_loci_region_dict[reference_insertion_coords_formatted]))
                        logger.info(
                            f"Outgroup locus {outgroup_locus} and reference locus {reference_insertion_coords} are blacklisted. Skipping indel verification...")
                    else:
                        passed_lines.append(line)
                else:
                    passed_lines.append(line)

        except FileNotFoundError:
            logger.info(f"Blacklist file for {reference} doesn't (yet) exist. Skipping blacklist filtering...")
            passed_lines = lines

    with open(f"{output_file}.removed_loci", "w") as file:
        for loci in removed_loci:
            file.write(f"{loci[0]}\t{loci[1]}\n")

    query_species = passed_lines[0].split("\t")[6:]

    # load chrom sizes for every query species
    chrom_sizes_dict = get_chrom_sizes(query_species + [outgroup_genome])

    evidence_header = f"viral_indel_locus_{outgroup_genome}\ttop_evalue\tvirus\t{outgroup_genome}_indel_presence\t{outgroup_genome}_indel_presence_score\t{outgroup_genome}_flankup_score\t{outgroup_genome}_flankup_coords\t{outgroup_genome}_flankdown_score\t{outgroup_genome}_flankdown_coords\t{outgroup_genome}_insertion_score\t{outgroup_genome}_insertion_coords\t{outgroup_genome}_insertion_coords_extended\t{outgroup_genome}_viral_alignment_coords\t"
    evidence_header += "\t".join([
        f"{q}_indel_presence\t{q}_indel_presence_score\t{q}_flankup_score\t{q}_flankup_coords\t"
        f"{q}_flankdown_score\t{q}_flankdown_coords\t{q}_insertion_score\t{q}_insertion_coords\t{q}_insertion_coords_extended\t{q}_viral_alignment_coords"
        for q in query_species])

    # in case everything was blacklisted, wirte empty outputfile with header for blacklist script and exit
    if not passed_lines[1:] and blacklist_file:
        logger.info(f"All sites for input file {input_file} were blacklisted, skipping...")
        with open(output_file, "w") as file:
            file.write(f"{evidence_header}")
        sys.exit(0)

    outgroup_path = os.path.join("/beegfs/projects/hillerlab/genome/gbdb-HL/", outgroup_genome,
                                 f"{outgroup_genome}.2bit")

    if not reclassify_lqtd:
        _preload_needed_chains(passed_lines, outgroup_genome)
        list_of_query_taxa_dict = []
        for line in passed_lines[1:]:
            if line:
                logger.info(f"Align flanks and insertion for {line}")

                # Align EVE candidates and calucalte scores
                query_taxa_dict = align_flanks_and_insertion(passed_lines[0], line, outgroup_genome, outgroup_path,
                                                            reference,
                                                            flanking_distance, reference_loci_region_dict,
                                                            chrom_sizes_dict, extension_range, flanking_score)
                if query_taxa_dict is not None and list(query_taxa_dict.keys())[0] != "":
                    list_of_query_taxa_dict.append(query_taxa_dict)
    
        with open(f"{output_file}_lqtd.pkl", "wb") as f:
            pickle.dump(list_of_query_taxa_dict, f)
    else:
        with open(f"{reclassify_lqtd}", "rb") as f:
            list_of_query_taxa_dict = pickle.load(f)

    # Decide if EVE is present, ambiguous, or absent
    verfiy_indel(list_of_query_taxa_dict, evidence_header, output_file, flanking_score, insertion_score_upper,
                 insertion_score_lower, query_species, outgroup_genome, reference, tree_path)


if __name__ == "__main__":
    main()
