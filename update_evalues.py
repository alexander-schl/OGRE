#!/usr/bin/env python3

import argparse
import os
import re
from collections import defaultdict


def parse_args():
    parser = argparse.ArgumentParser(
        description="Update e-values in evidence file using overlapping eve_candidates."
    )
    parser.add_argument(
        "-i", "--input", required=True, help="Path to evidence file"
    )
    parser.add_argument(
        "--candidates",
        default="./{species}/{species}_eves.tsv",
        help="Path template of the EVE candidates of every species, with placeholder {species} "
             "(default: ./{species}/{species}_eves.tsv)"
    )
    parser.add_argument(
        "--debug", action="store_true", help="Enable debug logging"
    )
    return parser.parse_args()


# ----------------------------
# Helpers
# ----------------------------

coord_pattern = re.compile(r"(.+?)_(.+?):(\d+)-(\d+)")


def parse_coord(coord_str):
    m = coord_pattern.match(coord_str)
    if not m:
        return None
    species, scaffold, start, end = m.groups()
    return species, scaffold, int(start), int(end)


def extract_evalues(annotation_field):
    evalues = []
    annotations = annotation_field.split(",")

    for ann in annotations:
        parts = ann.split("_")
        if len(parts) < 2:
            continue
        try:
            evalue = float(parts[-2])
            evalues.append(evalue)
        except ValueError:
            continue

    return evalues


def overlaps(start1, end1, start2, end2):
    return (start1 <= end2) and (end1 >= start2)


# ----------------------------
# Load eve_candidates
# ----------------------------

def load_eve_candidates(species, path_template):
    path = path_template.format(species=species)

    if not os.path.exists(path):
        return {}

    data = defaultdict(list)

    with open(path) as f:
        for line in f:
            parts = line.strip().split("\t")
            if len(parts) < 4:
                continue

            scaffold = parts[0]
            start = int(parts[1])
            end = int(parts[2])

            evalues = extract_evalues(parts[3])
            if not evalues:
                continue

            min_eval = min(evalues)
            data[scaffold].append((start, end, min_eval, parts[3]))

    return data


# ----------------------------
# Main
# ----------------------------

def main():
    args = parse_args()
    infile = args.input
    debug = args.debug

    outfile = infile.replace(".txt", ".updated.txt")
    logfile = infile.replace(".txt", ".updated.log")

    # Read header
    with open(infile) as f:
        header = f.readline().strip().split("\t")

    # Detect outgroup
    first_col = header[0]
    outgroup = first_col.split("_")[-1]
    print(f"Detected outgroup: {outgroup}")

    viral_cols = []
    species_set = set()

    for i, col in enumerate(header):
        if col.endswith("_viral_alignment_coords"):
            species = col.replace("_viral_alignment_coords", "")
            viral_cols.append((i, species))
            if species != outgroup:
                species_set.add(species)

    # Load eve candidates
    print(f"Loading eve_candidates for {len(species_set)} species...")
    eve_db = {sp: load_eve_candidates(sp, args.candidates) for sp in species_set}

    log_fh = open(logfile, "w") if debug else None

    # Process file
    with open(infile) as fin, open(outfile, "w") as fout:
        fout.write(fin.readline())  # header

        for line in fin:
            parts = line.rstrip("\n").split("\t")

            locus_id = parts[0]

            try:
                current_eval = float(parts[1])
            except ValueError:
                fout.write(line)
                continue

            best_eval = current_eval
            best_species = None
            best_coord = None

            overlap_log = []

            for idx, species in viral_cols:

                if species == outgroup:
                    continue

                coord_str = parts[idx].strip()

                if coord_str == "" or coord_str.endswith("_None"):
                    continue

                parsed = parse_coord(coord_str)
                if not parsed:
                    continue

                _, scaffold, start, end = parsed

                if species not in eve_db:
                    continue

                if scaffold not in eve_db[species]:
                    continue

                for c_start, c_end, c_eval, raw_ann in eve_db[species][scaffold]:
                    if overlaps(start, end, c_start, c_end):

                        overlap_log.append(
                            f"{species}:{scaffold}:{c_start}-{c_end} eval={c_eval}"
                        )

                        if c_eval < best_eval:
                            best_eval = c_eval
                            best_species = species
                            best_coord = f"{scaffold}:{c_start}-{c_end}"

            # Update + logging
            if best_eval < current_eval:
                parts[1] = f"{best_eval:.2e}"

                if debug:
                    log_fh.write(
                        f"Locus: {locus_id}\n"
                        f"Old evalue: {current_eval:.2e}\n"
                        f"New evalue: {best_eval:.2e}\n"
                        f"Best species: {best_species}\n"
                        f"Best overlap coord: {best_coord}\n"
                        f"Overlaps found:\n"
                        + "\n".join(overlap_log)
                        + "\n"
                        + "-" * 60
                        + "\n"
                    )

            fout.write("\t".join(parts) + "\n")

    if debug:
        log_fh.close()
        print(f"Debug log written to: {logfile}")

    print(f"Done. Output written to: {outfile}")


if __name__ == "__main__":
    main()