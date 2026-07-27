import time
import argparse
import sys
import gzip


def parse_chain_file(file_path, min_chain_score):
    chain_dict = {}  # Stores chain headers as keys and alignment blocks as values
    current_key = None  # Track the latest chain header
    current_data = []  # Track the alignment blocks

    # Choose correct opener based on file extension
    if file_path.endswith(".gz") or file_path.endswith(".gzip"):
        opener = lambda p: gzip.open(p, "rt")
    else:
        opener = lambda p: open(p, "r", encoding="utf-8")

    with opener(file_path) as file:
        for line in file:
            line = line.strip()

            if line.startswith("chain"):
                # If there's an existing chain, store its data before moving to the next
                if current_key:
                    chain_dict[current_key] = current_data

                chain_score = line.split(" ")[1]

                # because chain files are sorted according to their score, we can return the dict if we no longer pass the score
                if int(chain_score) < min_chain_score:
                    return chain_dict

                # Extract header as key
                current_key = sys.intern(line)  # Saves memory if headers repeat
                current_data = []  # Reset data for the new chain

            elif line:  # Alignment block line
                parts = list(map(int, line.split()))  # Convert to integers
                if len(parts) == 3:  # Valid alignment block (size, ref gap, query gap)
                    current_data.append(parts)
                elif len(parts) == 1 and parts[0] != "":
                    current_data.append(parts)

        # Store last parsed chain
        if current_key:
            chain_dict[current_key] = current_data

    # with open("/projects/project-aschleiter/src/master_scripts/chain_dict.txt", "a") as f:
    #    json.dump(chain_dict, f, indent=2)
    return chain_dict


def filter_dict(chains_dict, viral_hits):
    start = time.time()
    # keep only chains that contain viral hits
    virus_chains_dict = dict()
    for key in chains_dict:
        key_list = key.split(" ")
        chain_chrom = key_list[2]
        chain_start = int(key_list[5])
        chain_end = int(key_list[6])
        for hit in viral_hits:
            try:
                virus_chrom = hit[0]
                virus_start = int(hit[1])
                virus_end = int(hit[2])
                hit_key = "$".join(hit[:4])
            except:
                print(hit)
            if chain_chrom == virus_chrom:
                if chain_start <= virus_start <= chain_end or chain_start <= virus_end <= chain_end:
                    if hit_key in virus_chains_dict:
                        virus_chains_dict[hit_key].append(key)
                    else:
                        virus_chains_dict[hit_key] = [key]

    # with open("/projects/project-aschleiter/src/master_scripts/virus_chains_dict.txt", "a") as f:
    #    json.dump(virus_chains_dict, f, indent=2)

    end = time.time()
    print(f"Time in minutes for filtering dictionary: {(end - start) / 60}")
    return virus_chains_dict


def get_query_coordinates(chains_keys, chains_dict, eve_start, eve_end, flanking_distance_threshold, outgroup_increase):
    results = []

    for chain_key in chains_keys:
        header = chain_key.split(" ")
        adl = chains_dict[chain_key]

        chain_score = int(header[1])
        ref_chrom = header[2]
        ref_start = int(header[5])
        ref_end = int(header[6])
        query_chrom = header[7]
        query_chrom_size = int(header[8])
        query_strand = header[9]
        query_start = int(header[10])
        chain_id = int(header[-1])

        # skip if chain does not fully contain EVE
        if ref_start > eve_start or ref_end < eve_end:
            continue

        current_ref_pos = ref_start
        current_query_pos = query_start if query_strand == '+' else query_chrom_size - query_start

        eve_alignment_start = None
        last_aligned_query_pos = None
        first_aligned_query_pos = None
        missing_before = None
        missing_after = None
        aligned_length = 0
        prev_aligned_block = None
        next_aligned_block = None
        eve_start_aligned = False
        eve_end_aligned = False
        ref_missing_before = None
        ref_missing_after = None

        for block in adl:
            if len(block) == 1:
                size = int(block[0])
                ref_gap = 0
                query_gap = 0
            else:
                size = int(block[0])
                ref_gap = int(block[1])
                query_gap = int(block[2])

            block_ref_start = current_ref_pos
            block_ref_end = current_ref_pos + size

            if query_strand == '+':
                block_query_start = current_query_pos
                block_query_end = current_query_pos + size
            else:
                block_query_end = current_query_pos
                block_query_start = current_query_pos - size

            # If block overlaps EVE
            if block_ref_end >= eve_start and block_ref_start <= eve_end:
                overlap_start = max(eve_start, block_ref_start)
                overlap_end = min(eve_end, block_ref_end)
                overlap_length = overlap_end - overlap_start
                aligned_length += overlap_length

                if eve_alignment_start is None:
                    if query_strand == '+':
                        eve_alignment_start = block_query_start + (overlap_start - block_ref_start)
                    else:
                        eve_alignment_start = block_query_end - (overlap_start - block_ref_start)
                    first_aligned_query_pos = eve_alignment_start

                if query_strand == '+':
                    eve_alignment_end = block_query_start + (overlap_end - block_ref_start)
                else:
                    eve_alignment_end = block_query_end - (overlap_end - block_ref_start)
                last_aligned_query_pos = eve_alignment_end

            # Was EVE start aligned?
            if block_ref_start <= eve_start < block_ref_end:
                eve_start_aligned = True

            # Was EVE end aligned?
            if block_ref_start < eve_end <= block_ref_end:
                eve_end_aligned = True

            # Closest block upstream of EVE
            if block_ref_end <= eve_start:
                # last aligned base before the gap
                prev_aligned_block = (block_query_end - 1) if query_strand == '+' else (block_query_start + 1)
                ref_missing_before = block_ref_end - 1

            # Closest block downstream of EVE
            if block_ref_start >= eve_end and next_aligned_block is None:
                # first aligned base after the gap
                next_aligned_block = block_query_start if query_strand == '+' else block_query_end
                ref_missing_after = block_ref_start

            current_ref_pos = block_ref_end + ref_gap
            if query_strand == '+':
                current_query_pos = block_query_end + query_gap
            else:
                current_query_pos = block_query_start - query_gap

        if query_strand == '-':
            first_aligned_query_pos, last_aligned_query_pos = last_aligned_query_pos, first_aligned_query_pos
            prev_aligned_block, next_aligned_block = next_aligned_block, prev_aligned_block
            missing_before, missing_after = missing_after, missing_before

        if first_aligned_query_pos == last_aligned_query_pos and first_aligned_query_pos is not None:
            last_aligned_query_pos += 1
        if prev_aligned_block == next_aligned_block and prev_aligned_block is not None:
            next_aligned_block += 1
        if missing_before == missing_after and missing_before is not None:
            missing_after += 1

        # alignment statistics
        ref_eve_size = eve_end - eve_start
        aligned_fraction = aligned_length / ref_eve_size if ref_eve_size > 0 else 0
        alignment_threshold = 0.6

        if query_strand == "-":
            eve_start_aligned, eve_end_aligned = eve_end_aligned, eve_start_aligned

        # Inference logic (use closest aligned bases if no direct mapping)
        if eve_start_aligned and first_aligned_query_pos is not None:
            inferred_start = first_aligned_query_pos
        # elif aligned_fraction >= alignment_threshold and prev_aligned_block is not None:
        elif aligned_fraction >= alignment_threshold and first_aligned_query_pos is not None:
            inferred_start = first_aligned_query_pos
        elif missing_before is not None:
            inferred_start = missing_before
        else:
            inferred_start = prev_aligned_block or 0

        if eve_end_aligned and last_aligned_query_pos is not None:
            inferred_end = last_aligned_query_pos
        # elif aligned_fraction < alignment_threshold and next_aligned_block is not None:
        elif aligned_fraction >= alignment_threshold and last_aligned_query_pos is not None:
            inferred_end = last_aligned_query_pos
        elif missing_after is not None:
            inferred_end = missing_after
        else:
            inferred_end = next_aligned_block or inferred_start

        if inferred_start == inferred_end:  # ensure locus has length 1
            inferred_end += 1

        # BED output: start is 0-based inclusive, end is exclusive
        # if + strand
        if query_strand == "+":
            bed_start = inferred_start
            bed_end = inferred_end + 1
        else:
            bed_start = inferred_start -1
            bed_end = inferred_end

        # increae outgroup coord window to catch close EVEs with slightly different outgroupp coords because of chains
        if outgroup_increase:
            print(f"Applied outgroup_increase of {outgroup_increase} to {query_chrom}:{inferred_start}-{inferred_end}")
            bed_start -= outgroup_increase
            bed_end += outgroup_increase

        if ref_missing_before is not None and ref_missing_after is not None:
            flanking_distance = abs(ref_missing_after - ref_missing_before)
        else:
            flanking_distance = float('inf')

        result_entry = {
            'chain_id': chain_id,
            'chain_score': chain_score,
            'ref_chrom': ref_chrom,
            'query_chrom': query_chrom,
            'query_strand': query_strand,
            'aligned_start': first_aligned_query_pos,
            'aligned_end': last_aligned_query_pos,
            'prev_aligned_block': prev_aligned_block,
            'next_aligned_block': next_aligned_block,
            'missing_before': missing_before,
            'missing_after': missing_after,
            'alignment_score': aligned_fraction,
            'flanking_distance': flanking_distance,
            'inferred_start': bed_start,
            'inferred_end': bed_end,
        }
        if result_entry["flanking_distance"] <= flanking_distance_threshold:
            results.append(result_entry)
        else:
            print(
                f"{result_entry} exceeds flanking_distance of {flanking_distance_threshold} for reference locus {ref_chrom}:{ref_start}-{ref_end}. Discarding...")

    filtered_results = []
    target_keys = ['aligned_start', 'aligned_end', 'prev_aligned_block', 'next_aligned_block']
    for result in results:
        count_of_None = sum(str(result[key]).count("None") for key in target_keys if key in result)
        if count_of_None < 3:
            filtered_results.append(result)

    # sort results
    filtered_results.sort(
        key=lambda x: (x['flanking_distance'], -x['chain_score'])
        if x['alignment_score'] < 0.3
        else (-x['alignment_score'], -x['chain_score'])
    )

    return filtered_results


def save_results(outfile, virus_chains_dict, chains_dict, flanking_distance, outgroup_increase):
    top_chain_per_virus = []
    for virus in virus_chains_dict:
        chain_keys = virus_chains_dict[virus]
        ref_chromosome, eve_start, eve_end, hit_name = virus.split("$")[:4]
        eve_start = int(eve_start)
        eve_end = int(eve_end)
        results_tc = get_query_coordinates(chain_keys, chains_dict, eve_start, eve_end, flanking_distance, outgroup_increase)
        try:
            top_chain = results_tc[0]
        except IndexError:
            continue

        top_chain_list = []
        for key in top_chain:
            top_chain_list.append(top_chain[key])

        top_chain_string = "\t".join(map(str, top_chain_list))
        virus_formatted_colon = virus.replace("$", ":", 1)
        virus_formatted = virus_formatted_colon.replace("$", "-", 1)
        top_chain_per_virus.append(f"{virus_formatted}\t{top_chain_string}")

    with open(outfile, "w") as file:
        file.write(
            "hit\tchain_id\tchain_score\tref_chrom\tquery_chrom\tquery_strand\taligned_start\taligned_end\tprev_aligned_block\tnext_aligned_block\tmissing_before\tmissing_after\talignment_score\tflanking_distance\tinferred_start\tinferred_end\n")
        for tcpv in top_chain_per_virus:
            file.write(f"{tcpv}\n")


def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="The path of the viral hits input bed file. Needs to be tab-separated. Column 1 is the ID. Column 2 and 3 are start and end coordinates. This should not be the man-merged file but instead completely merged -> non-overlapping regions!!!"
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="The path of the output bed file."
    )

    parser.add_argument(
        "-c", "--chains",
        type=str,
        required=True,
        help="The path of the chain file."
    )

    parser.add_argument(
        "-f", "--flankingdistance",
        type=int,
        default=100000,
        help="The maximum distance from the flanks in the reference at which a hit is still considered mapped. Default is 100000."
    )

    parser.add_argument(
        "-s", "--chain_score",
        type=int,
        default=1000000,
        help="The minimum chain score to consider the chain when identifying orthology. Default is 100000."
    )

    parser.add_argument(
        "--outgroup_increase",
        type=int,
        required=False,
        default=0,
        help="The number of bases by which to increase the calculated up- and downstream coordinates in the outgroup."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    input_file = args.input
    output_file = args.output
    chains_file = args.chains
    flanking_distance = args.flankingdistance
    chain_score = int(args.chain_score)
    outgroup_increase = int(args.outgroup_increase)

    print(
        "REMEMBER: The input bed file should not be the man-merged file but instead completely merged -> non-overlapping regions!")

    # chain_file = "/home/aschleiter/master/find_indel/testchains"
    chains_dict = parse_chain_file(chains_file, chain_score)

    # load viral hits
    with open(input_file) as file:
        lines = file.read().splitlines()
        viral_hits = [x.split("\t") for x in lines]

    virus_chains_dict = filter_dict(chains_dict, viral_hits)

    save_results(output_file, virus_chains_dict, chains_dict, flanking_distance, outgroup_increase)


if __name__ == "__main__":
    main()
