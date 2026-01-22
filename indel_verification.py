import argparse
import os
import subprocess
import sys
from pathlib import Path
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio import SeqIO, AlignIO
from io import StringIO
import tempfile
import parasail
import pprint
import logging
import pandas as pd
from ete3 import Tree
import math

import traceback

MATRIX = "/projects/project-aschleiter/src/master_scripts/substitution_matrix.txt"

# Set up logging
logger = logging.getLogger(__name__)


def setup_logger(logfile_path: str, verbose: bool = False):
    log_level = logging.DEBUG if verbose else logging.INFO

    # Ensure existing handlers don't duplicate logs
    for handler in logging.root.handlers[:]:
        logging.root.removeHandler(handler)

    logging.basicConfig(
        filename=logfile_path,
        level=log_level,
        format='%(asctime)s - %(levelname)s - %(message)s'
    )


def create_reference_loci_region_dict(reference_insertion_loci, regions_for_mapping_file):
    # Build BED string in memory
    bed_lines = []
    for locus in reference_insertion_loci:
        chrom, start, end, strand = locus.split(",")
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
        ["bedtools", "intersect", "-a", "stdin", "-b", regions_for_mapping_file, "-wa", "-wb"],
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
            seq = Seq("".join(result[1:]).upper().replace("N", ""))
        else:
            seq = Seq.reverse_complement(Seq("".join(result[1:])).upper().replace("N", ""))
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


# adapted from pisco champ_utils.py, count only matches and mismatches
"""
def align_with_parasail(rs, qs):
    if rs.seq == "":
        logger.warning(f"{rs} is None...")
        return 0
    elif qs.seq == "":
        logger.warning(f"{qs} is None...")
        return 0

    rseq = str(rs.seq)
    qseq = str(qs.seq)

    matrix_path = MATRIX
    matrix = parasail.Matrix(matrix_path)

    if len(rseq) == 0 or len(qseq) == 0:
        return 0

    result = parasail.sg_trace(rseq, qseq, 400, 30, matrix)
    try:
        cigar_str = str(result.cigar.decode).strip()
    except AttributeError:
        print(rs)
        print(qs)
        traceback.print_exc()
        return 0

    traceback_result = result.get_traceback()

    # Count matches and aligned (non-gap) positions
    matches = 0
    aligned_positions = 0

    # Use the aligned sequences to count matches and exclude gaps
    aligned_query = traceback_result.query  # This may include gaps ('-')
    aligned_ref = traceback_result.ref      # This may include gaps ('-')

    for a, b in zip(aligned_query, aligned_ref):
        if a != '-' and b != '-':
            aligned_positions += 1
            if a == b:
                matches += 1

    if aligned_positions == 0:
        logger.warning(f"No aligned (non-gap) positions found for {rs.id} and {qs.id}")
        return 0

    match_score = float(matches) / aligned_positions

    # switch x.ref and x.query because they get returned in the wrong order.....................
    logger.info(f"Match score is {match_score} for {rs.id} and {qs.id}")
    logger.debug(f"{rs.id}:\t{aligned_query}")
    logger.debug(f"{qs.id}:\t{aligned_ref}")

    return match_score

"""


# adapted from pisco champ_utils.py
def align_with_parasail(s1, s2, align_viral_region=False):
    if s1.seq == "":
        logger.warning(f"{s1} is None...")
        return 0
    elif s2.seq == "":
        logger.warning(f"{s2} is None...")
        return 0

    s1seq = str(s1.seq)
    s2seq = str(s2.seq)
    len_longer_seq = max([len(s1seq), len(s2seq)])
    # hoxd55_path = '{}hoxd55.txt'.format(config.get('Paths', 'inputsdir', 0))
    matrix_path = MATRIX
    matrix = parasail.Matrix(matrix_path)
    if len(s1seq) == 0 or len(s2seq) == 0:
        return 0
    if align_viral_region:
        # use sg_dx to not penalize gaps at beginning and end of s1, even though according to the github it should be qx,
        # however, the docs have a different interpretation of what a gap is than the paper they reference....
        result = parasail.sg_dx_trace(s1seq, s2seq, 400, 30, matrix)
    else:
        result = parasail.sg_trace(s1seq, s2seq, 400, 30, matrix)
    try:
        s = str(result.cigar.decode).strip()
    except AttributeError:
        print(s1)
        print(s2)
        traceback.print_exc()

    x = result.get_traceback()

    matches = 0
    for i, char in enumerate(s):
        if char == "=":
            j = i - 1
            num = ""
            while s[j].isdigit():
                num = s[j] + num
                j -= 1
            if num == "":
                print("num is empty!")
            matches += int(num)

    # print("\nMatches: {}".format(matches))

    if align_viral_region:
        match_score = float(matches) / len(s1seq)
        logger.info(f"Viral region match score is {match_score} for {s1.id} and {s2.id}")
    else:
        match_score = float(matches) / len_longer_seq
        logger.info(f"Flank match score is {match_score} for {s1.id} and {s2.id}")

    logger.debug(f"{s1.id}:\t{x.query}")
    logger.debug(f"{s2.id}:\t{x.ref}")

    return match_score


def align_with_prank(seq1, seq2, prank_path='prank'):
    if seq1.seq == "":
        logger.warning(f"{seq1} is None...")
        return 0
    elif seq2.seq == "":
        logger.warning(f"{seq2} is None...")
        return 0
    # Create temporary directory
    os.makedirs("/dev/shm/aschleiter", exist_ok=True)
    in_ram_file_input = f"/dev/shm/aschleiter/align_input_{seq1.id}_{seq2.id}.fasta"

    with open(in_ram_file_input, "w") as file:
        # Prepare input FASTA
        records = [seq1, seq2]
        SeqIO.write(records, in_ram_file_input, "fasta")

        # Output prefix (PRANK uses prefix, not full path)
        out_prefix = os.path.join("/dev/shm/aschleiter/", f"prank_output_{seq1.id}_{seq2.id}")

        # Run PRANK
        cmd = [
            prank_path,
            '-d={}'.format(in_ram_file_input),
            '-o={}'.format(out_prefix),
            '-F',
            '-once'  # just one iteration of alignment
        ]
        subprocess.run(cmd, check=True)

        # PRANK outputs aligned sequences as <prefix>.best.fas
        aligned_path = out_prefix + ".best.fas"
        alignment = AlignIO.read(aligned_path, "fasta")

        seq1 = alignment[0].seq
        seq2 = alignment[1].seq

        longer_seq = max(len(seq1), len(seq2))

        # percent of matching bases
        # RATHER DIVIDE BY LENGTH OF REFERENCE SPECIES?
        match_score = sum(1 for a, b in zip(seq1, seq2) if a == b and a != '-' and b != '-') / longer_seq

        logger.debug(f"Insertion match score is {match_score} for {alignment[0].id} and {alignment[1].id}")
        logger.debug(f"{alignment[0].id}:\t\n{alignment[0].seq}")
        logger.debug(f"{alignment[1].id}:\t\n{alignment[1].seq}")

    if os.path.exists(in_ram_file_input):
        os.remove(in_ram_file_input)
    else:
        print(f"{in_ram_file_input} does not exist.")

    if os.path.exists(aligned_path):
        os.remove(aligned_path)
    else:
        print(f"{aligned_path} does not exist.")

    return match_score


def run_muscle(rseq, qseqs):
    if isinstance(qseqs, list):
        seqs = [rseq] + qseqs
    else:
        seqs = [rseq, qseqs]
    # Convert sequences to FASTA format string
    fasta_input = StringIO()
    SeqIO.write(seqs, fasta_input, "fasta")
    fasta_input.seek(0)

    # Use temp files for Muscle input and output
    with tempfile.NamedTemporaryFile(mode="w+", suffix=".fasta", delete=False) as tmp_in, \
            tempfile.NamedTemporaryFile(mode="r", suffix=".fasta", delete=False) as tmp_out:

        tmp_in.write(fasta_input.read())
        tmp_in.flush()

        result = subprocess.run(
            ["prank",
             f"-d={tmp_in.name}",
             f"-o={tmp_out.name}"],
            capture_output=True,
            text=True
        )

        if result.returncode != 0:
            raise RuntimeError(f"MUSCLE failed: {result.stderr}")

        # Read aligned sequences from the output file
        aligned_seqs = list(SeqIO.parse(f"{tmp_out.name}.best.fas", "fasta"))

    results = []

    # Output aligned sequences
    for record in aligned_seqs:
        if record.id == rseq.id:
            results.append(record)

    for record in aligned_seqs:
        if record.id != rseq.id:
            results.append(record)

    return results


def align_flanks_and_insertion(header, line, outgroup_name, outgroup_path, reference, flanking_distance,
                               reference_loci_region_dict, chrom_sizes_dict):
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
        ref_chrom, ref_start, ref_end, ref_strand = line[reference_genome_index].split(",")
    except ValueError:  # in case of empty line
        return None
    ref_start = int(ref_start)
    ref_end = int(ref_end)

    # remove viral loci that are more than 100kb in size
    if abs(ref_end - ref_start) > 100000:
        return None

    outgroup_upstream_coord = int(line[2])
    outgroup_downstream_coord = int(line[3])
    outgroup_chr = line[1]

    # check for coordinates extending beyond the chromosome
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

        try:
            query_chr, query_start, query_end, query_strand = query_coords.split(",")
            query_taxa_dict[query_taxa[i]]["query_coords"] = query_coords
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

    # compare upstream flanking region of query against outgroup
    for i in range(len(query_seqs_upstream)):
        score_upstream = align_with_parasail(outgroup_seq_upstream, query_seqs_upstream[i])
        query_taxa_dict[query_taxa[i]]["score_upstream"] = score_upstream
        query_taxa_dict[query_taxa[i]]["flankup_coords"] = query_seqs_upstream_coords[i]

    # compare downstream flanking region of query against outgroup
    for i in range(len(query_seqs_downstream)):
        score_downstream = align_with_parasail(outgroup_seq_downstream, query_seqs_downstream[i])
        query_taxa_dict[query_taxa[i]]["score_downstream"] = score_downstream
        query_taxa_dict[query_taxa[i]]["flankdown_coords"] = query_seqs_downstream_coords[i]

    # extend middle seq if flanks don't meet threshold
    flanking_score = 0.5
    extension_range = 100000
    for i in range(len(query_taxa)):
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
    for i in range(len(query_seqs_middle)):
        # if 0.75 * len(ref_query_middle) <= len(query_seqs_middle[i]) <= 1.25 * len(ref_query_middle):
        # align with prank because the sequences get too large for parasail
        # score_middle = align_with_prank(ref_query_middle, query_seqs_middle[i])
        # else:
        #    score_middle = 0
        if query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"]:
            if len(query_seqs_middle[i]) <= 400000:
                # score_middle = align_with_prank(ref_query_middle, query_seqs_middle[i])
                score_middle = align_with_parasail(ref_query_middle,
                                                   query_taxa_dict[query_taxa[i]]["query_seq_middle_extended"], True)
            else:
                score_middle = -1
        else:
            if len(query_seqs_middle[i]) <= 200000:
                # score_middle = align_with_prank(ref_query_middle, query_seqs_middle[i])
                score_middle = align_with_parasail(ref_query_middle, query_seqs_middle[i], True)
            else:
                score_middle = -1

        query_taxa_dict[query_taxa[i]]["score_middle"] = score_middle
        query_taxa_dict[query_taxa[i]]["middle_coords"] = query_seqs_middle_coords[i]

    # append the outgroup, only the insertion will later decide if the insertion is present in the outgroup
    # ref_middle_score = align_with_prank(outgroup_seq_middle, query_taxa_dict[reference]["query_seq_middle"])
    outgroup_middle_score = align_with_parasail(ref_query_middle, outgroup_seq_middle, True)
    outgroupname = os.path.basename(os.path.dirname(outgroup_path))
    query_taxa_dict[outgroupname] = dict()
    query_taxa_dict[outgroupname]["score_upstream"] = 1.0
    query_taxa_dict[outgroupname]["score_downstream"] = 1.0
    query_taxa_dict[outgroupname]["score_middle"] = outgroup_middle_score
    query_taxa_dict[outgroupname][
        "flankup_coords"] = f"{outgroup_chr}:{outgroup_upstream_coord - flanking_distance}-{outgroup_upstream_coord}"
    query_taxa_dict[outgroupname][
        "flankdown_coords"] = f"{outgroup_chr}:{outgroup_downstream_coord}-{outgroup_downstream_coord + flanking_distance}"
    query_taxa_dict[outgroupname][
        "middle_coords"] = f"{outgroup_chr}:{outgroup_upstream_coord}-{outgroup_downstream_coord}"
    query_taxa_dict[outgroupname]["query_seq_middle_coords_extended"] = None
    query_taxa_dict[outgroupname]["query_seq_middle_extended"] = None

    logger.info(f"Finished all alignments for {line[reference_genome_index]}")

    return query_taxa_dict


# safely get only 2 decimals
def safe_format(val):
    try:
        return f"{float(val):.2f}"
    except (ValueError, TypeError):
        return str(val)


def get_leaf(tree, name):
    nodes = tree.search_nodes(name=name)
    if not nodes:
        raise KeyError(f"Species '{name}' not found in tree (exact match required).")
    # if there are multiple matches, return the first leaf match
    for n in nodes:
        if n.is_leaf():
            return n
    return nodes[0]


def get_evol_distance_threshold_recuction(reference, query, insertion_score_upper_base, insertion_score_lower_base,
                                          tree_path):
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
        reduction = (float(ref_distance) / 4) / 100
        new_insertion_score_upper = round(insertion_score_upper_base - reduction, 2)
        new_insertion_score_lower = round(insertion_score_lower_base - reduction, 2)

    if new_insertion_score_upper < insertion_score_upper_cutoff:
        new_insertion_score_upper = insertion_score_upper_cutoff
    if new_insertion_score_lower < insertion_score_lower_cutoff:
        new_insertion_score_lower = insertion_score_lower_cutoff

    return new_insertion_score_upper, new_insertion_score_lower


def verfiy_indel(list_of_query_taxa_dict, logfile_header, output, flanking_score, insertion_score_upper_base,
                 insertion_score_lower_base, query_species, outgroup, reference, tree=None):
    with open(output, "w") as file:
        file.write(f"{logfile_header}\n")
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
                    score_middle = float(query_taxa_dict[key]["score_middle"])
                except KeyError:  # in case of empty key -> no chain was covering that position
                    line += f"{key}_{"?"}\t{"~"}\t{"~"}\t{key}_{None}\t{"~"}\t{key}_{None}\t{"~"}\t{key}_{None}\t{key}_{None}\t"
                    continue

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
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 2)
                    result = "+"
                elif score_up >= flanking_score and score_down >= flanking_score and insertion_score_lower <= score_middle < insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 2)
                    result = "?"
                elif score_up >= flanking_score and score_down >= flanking_score and score_middle < insertion_score_lower:
                    score_absent = 1 - score_middle
                    final_score = round(sum([score_up, score_down, score_absent]) / 3, 2)
                    result = "-"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and score_middle >= insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 2)
                    result = "+"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and insertion_score_lower <= score_middle < insertion_score_upper:
                    final_score = round(sum([score_up, score_down, score_middle]) / 3, 2)
                    result = "?"
                elif (
                        score_up < flanking_score or score_down < flanking_score) and score_middle < insertion_score_lower:
                    score_absent = 1 - score_middle
                    final_score = round(sum([score_up, score_down, score_absent]) / 3, 2)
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


def check_overlap(locus, blacklist, flanking_distance, fraction):
    """
    Check if locus is covered >=80% by any blacklist locus,
    or if it covers >=80% of any blacklist locus.
    locus: "chr:start-end"
    blacklist: list of "chr:start-end"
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
    df[["start", "end"]] = df["coords"].str.split("-", expand=True).astype(int)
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

    # Condition: overlap covers >=80% of locus OR >=80% of blacklist
    blacklist_cover_fraction = 0.1
    cond = (overlap_len / locus_len >= fraction) & (overlap_len / bl_lengths >= blacklist_cover_fraction)
    logger.warning(f"cond:{cond}")
    return cond.any()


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
        default=0.50,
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
    if blacklist_file:
        try:
            with open(blacklist_file) as file:
                blacklisted_lines = file.read().splitlines()

            blacklisted_coordinates = [b.split("\t")[0] for b in blacklisted_lines]
            # remove blacklisted loci
            # lines = [l for l in lines if l.split("\t")[0] not in blacklisted_coordinates]
            for line in lines[1:]:
                locus = line.split("\t")[0]
                blacklisted = check_overlap(locus, blacklisted_coordinates, flanking_distance, fraction)

                if blacklisted:
                    logger.info(f"Locus {locus} is blacklisted. Skipping indel verification...")
                    removed_loci.append(locus)
                else:
                    passed_lines.append(line)

        except FileNotFoundError:
            logger.info(f"Blacklist file for {reference} doesn't (yet) exist. Skipping blacklist filtering...")
            passed_lines = lines

    with open(f"{output_file}.removed_loci", "w") as file:
        for locus in removed_loci:
            file.write(f"{locus}\n")

    query_species = passed_lines[0].split("\t")[6:]

    # load chrom sizes for every query species
    chrom_sizes_dict = get_chrom_sizes(query_species + [outgroup_genome])

    evidence_header = f"viral_indel_locus_{outgroup_genome}\ttop_evalue\tvirus\t{outgroup_genome}_indel_presence\t{outgroup_genome}_indel_presence_score\t{outgroup_genome}_flankup_score\t{outgroup_genome}_flankup_coords\t{outgroup_genome}_flankdown_score\t{outgroup_genome}_flankdown_coords\t{outgroup_genome}_insertion_score\t{outgroup_genome}_insertion_coords\t{outgroup_genome}_insertion_coords_extended\t"
    evidence_header += "\t".join([
        f"{q}_indel_presence\t{q}_indel_presence_score\t{q}_flankup_score\t{q}_flankup_coords\t"
        f"{q}_flankdown_score\t{q}_flankdown_coords\t{q}_insertion_score\t{q}_insertion_coords\t{q}_insertion_coords_extended"
        for q in query_species])

    # in case everything was blacklisted, wirte empty outputfile with header for blacklist script and exit
    if not passed_lines[1:] and blacklist_file:
        logger.info(f"All sites for input file {input_file} were blacklisted, skipping...")
        with open(output_file, "w") as file:
            file.write(f"{evidence_header}")
        sys.exit(0)

    splitlines = [l.split("\t") for l in passed_lines]
    # extract all reference insertion loci
    try:
        reference_index = splitlines[0].index(reference)
    except:
        logger.error("Reference sites were not found exiting...")
        raise Exception("Reference sites were not found exiting...")

    reference_insertion_loci = [l[reference_index] for l in splitlines[1:]]
    reference_loci_region_dict = create_reference_loci_region_dict(reference_insertion_loci,
                                                                   regions_for_mapping_file)

    outgroup_path = os.path.join("/beegfs/projects/hillerlab/genome/gbdb-HL/", outgroup_genome,
                                 f"{outgroup_genome}.2bit")

    list_of_query_taxa_dict = []
    for line in passed_lines[1:]:
        if line:
            logger.info(f"Align flanks and insertion for {line}")
            query_taxa_dict = align_flanks_and_insertion(passed_lines[0], line, outgroup_genome, outgroup_path,
                                                         reference,
                                                         flanking_distance, reference_loci_region_dict,
                                                         chrom_sizes_dict)
            if query_taxa_dict is not None and list(query_taxa_dict.keys())[0] != "":
                list_of_query_taxa_dict.append(query_taxa_dict)

    verfiy_indel(list_of_query_taxa_dict, evidence_header, output_file, flanking_score, insertion_score_upper,
                 insertion_score_lower, query_species, outgroup_genome, reference, tree_path)


if __name__ == "__main__":
    main()
