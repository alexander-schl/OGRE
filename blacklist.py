import argparse
import logging
import pandas as pd
from pathlib import Path
import glob
import os
import re

logger = logging.getLogger(__name__)

COORD_RE = re.compile(r"^[^:\s]+:\d+-\d+$")


def parse_coord(val, remove_species_prefix=False):
    """Parse coordinate and remove species prefix."""
    if not val:
        return None

    val = str(val).strip()

    if val in {"", "NA", "NaN", "nan", "None", ".", "-", "NULL"}:
        return None

    # Ignore values like species_None
    if "_None" in val:
        return None

    # remove species prefix
    if remove_species_prefix:
        val = val.split("_",1)[1]

    if not COORD_RE.match(val):
        return None

    return val


def split_coord(coord):
    chrom, rest = coord.split(":")
    start, end = map(int, rest.split("-"))
    return chrom, start, end


def locus_str(chrom, start, end):
    return f"{chrom}:{start}-{end}"


def extend_coord(coord, flank):
    chrom, start, end = split_coord(coord)
    start = max(1, start - flank)
    end += flank
    return locus_str(chrom, start, end)


def merge_viral_coords(coords, fraction):

    if not coords:
        return []

    coords = sorted(coords)

    merged = []
    cur_chrom, cur_start, cur_end = coords[0]

    for chrom, start, end in coords[1:]:

        if chrom != cur_chrom:
            merged.append((cur_chrom, cur_start, cur_end))
            cur_chrom, cur_start, cur_end = chrom, start, end
            continue

        overlap_start = max(cur_start, start)
        overlap_end = min(cur_end, end)
        overlap = max(0, overlap_end - overlap_start + 1)

        len_cur = cur_end - cur_start + 1
        len_new = end - start + 1

        if (overlap / len_cur >= fraction) or (overlap / len_new >= fraction):
            cur_end = max(cur_end, end)
        else:
            merged.append((cur_chrom, cur_start, cur_end))
            cur_chrom, cur_start, cur_end = chrom, start, end

    merged.append((cur_chrom, cur_start, cur_end))
    return merged



def merge_loci_df(loci, fraction):

    if not loci:
        return []

    df = pd.DataFrame(loci, columns=["chrom", "start", "end", "refs", "coord_dict"])
    df = df.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    merged = []

    cur_chrom, cur_start, cur_end, cur_refs, cur_coords = df.iloc[0]
    cur_refs = set(cur_refs)
    cur_coords = {k: set(v) for k, v in cur_coords.items()}

    for _, row in df.iloc[1:].iterrows():

        chrom, start, end, refs, coords = row
        refs = set(refs)
        coords = {k: set(v) for k, v in coords.items()}

        if chrom != cur_chrom:
            merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_coords))
            cur_chrom, cur_start, cur_end = chrom, start, end
            cur_refs = refs
            cur_coords = coords
            continue

        overlap_start = max(cur_start, start)
        overlap_end = min(cur_end, end)
        overlap = max(0, overlap_end - overlap_start + 1)

        len_cur = cur_end - cur_start + 1
        len_new = end - start + 1

        cond = (overlap / len_cur >= fraction) or (overlap / len_new >= fraction)

        if cond:

            new_end = max(cur_end, end)
            logger.info(
                f"Merging {locus_str(chrom, start, end)} into "
                f"{locus_str(cur_chrom, cur_start, cur_end)} -> "
                f"{locus_str(cur_chrom, cur_start, new_end)}"
            )
            cur_end = new_end
            cur_refs |= refs

            for sp, vals in coords.items():
                if sp not in cur_coords:
                    cur_coords[sp] = set()
                cur_coords[sp] |= vals

        else:

            merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_coords))
            cur_chrom, cur_start, cur_end = chrom, start, end
            cur_refs = refs
            cur_coords = coords

    merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_coords))

    return merged



def main():

    parser = argparse.ArgumentParser()

    parser.add_argument("-i", "--input", required=True)
    parser.add_argument("--overlapped", required=True)
    parser.add_argument("-r", "--reference", required=True)
    parser.add_argument("-o", "--output", required=True)

    parser.add_argument("--flank_size", type=int, default=50)
    parser.add_argument("--fraction", type=float, default=0.5)
    parser.add_argument("-v", "--verbose", action="store_true", default=False)

    args = parser.parse_args()

    log_file = f"{args.input}_blacklist.log"
    handler = logging.FileHandler(log_file)
    handler.setFormatter(logging.Formatter("%(asctime)s - %(levelname)s - %(message)s"))
    logger.addHandler(handler)
    logger.setLevel(logging.INFO if args.verbose else logging.WARNING)

    logger.info(f"Input:     {args.input}")
    logger.info(f"Reference: {args.reference}")
    logger.info(f"Output:    {args.output}")
    logger.info(f"Flank:     {args.flank_size}  Fraction: {args.fraction}")

    df = pd.read_csv(args.input, sep="\t", dtype=str).fillna("")
    logger.info(f"Loaded {len(df)} rows from input TSV")

    outgroup_col = next((c for c in df.columns if c.startswith("viral_indel_locus_")), None)
    if outgroup_col is None:
        raise ValueError("No viral_indel_locus_ column found")
    logger.info(f"Outgroup locus column: {outgroup_col}")

    overlap_files = glob.glob(args.overlapped)
    logger.info(f"Found {len(overlap_files)} overlap file(s)")

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)

    presence_cols = [c for c in df.columns if c.endswith("_indel_presence")]
    logger.info(f"Processing {len(presence_cols)} species")

    for col in presence_cols:

        species = col.replace("_indel_presence", "")
        coord_col = f"{species}_viral_alignment_coords"

        blacklist_file = outdir / f"{species}_blacklist.tsv"

        loci = []

        # Load existing blacklist
        n_existing = 0
        if blacklist_file.exists():

            with open(blacklist_file) as f:

                for line in f:

                    parts = line.strip().split("\t")

                    if len(parts) < 2:
                        continue

                    og = parts[0]
                    refs = parts[1] if len(parts) >= 2 else ""
                    coords = parts[2] if len(parts) >= 3 else ""

                    chrom, start, end = split_coord(og)

                    ref_set = set(refs.split(",")) if refs else set()

                    coord_dict = {}

                    if coords:
                        coord_dict[species] = set(coords.split(","))

                    loci.append(
                        (chrom, start, end, ref_set, coord_dict)
                    )
                    n_existing += 1
                    logger.info(
                        f"{species}: [existing] og={og}  "
                        f"refs={','.join(sorted(ref_set))}  "
                        f"ingroup={','.join(sorted(coord_dict.get(species, set())))}"
                    )

            logger.info(f"{species}: loaded {n_existing} existing blacklist entries from {blacklist_file}")

        # Evidence from TSV
        n_tsv = 0
        for _, row in df.iterrows():

            value = str(row[col])

            if not value.endswith(("+", "?")):
                continue

            og = row[outgroup_col].strip()
            if not og:
                continue

            og = extend_coord(og, args.flank_size)

            species_coord = parse_coord(row.get(coord_col, ""), True)

            chrom, start, end = split_coord(og)

            coord_dict = {}

            if species_coord:
                coord_dict[species] = {species_coord}

            loci.append(
                (chrom, start, end, {args.reference}, coord_dict)
            )
            n_tsv += 1
            logger.info(
                f"{species}: [TSV] og={og}  ingroup={species_coord or '(none)'}"
            )

        logger.info(f"{species}: added {n_tsv} loci from TSV (+ or ? rows)")

        # Evidence from overlap files
        n_overlap = 0
        for ov_file in overlap_files:

            with open(ov_file) as f:

                for line in f:

                    parts = line.strip().split()

                    if len(parts) < 2:
                        continue

                    og = parts[0]
                    coord = parts[1]

                    if not og:
                        continue

                    og = extend_coord(og, args.flank_size)

                    chrom, start, end = split_coord(og)

                    coord_dict = {}

                    if coord:
                        coord_dict[args.reference] = {coord}

                    loci.append(
                        (chrom, start, end, {args.reference}, coord_dict)
                    )
                    n_overlap += 1
                    logger.info(
                        f"{species}: [overlap] og={og}  ingroup={coord or '(none)'}"
                    )

        logger.info(f"{species}: added {n_overlap} loci from overlap files")
        logger.info(f"{species}: merging {len(loci)} total loci")

        merged = merge_loci_df(loci, args.fraction)

        logger.info(f"{species}: {len(merged)} entries after merging")

        n_written = 0
        with open(blacklist_file, "w") as f:

            for chrom, start, end, refs, coord_dict in sorted(merged):

                coords = coord_dict.get(species, set())

                # old: skip entries without ingroup coords
                # if not coords:
                #     continue

                if coords:
                    coord_intervals = [split_coord(c) for c in coords]
                    coord_intervals = merge_viral_coords(
                        coord_intervals,
                        args.fraction
                    )
                    merged_coords = [
                        locus_str(c, s, e) for c, s, e in coord_intervals
                    ]
                else:
                    merged_coords = []

                f.write(
                    f"{locus_str(chrom,start,end)}\t"
                    f"{','.join(sorted(refs))}\t"
                    f"{','.join(merged_coords)}\n"
                )
                n_written += 1

        logger.info(f"{species}: wrote {n_written} entries to {blacklist_file}")

    logger.info("Removing overlap files")
    for ov_file in overlap_files:
        try:
            os.remove(ov_file)
        except OSError:
            pass
    logger.info("Done")


if __name__ == "__main__":
    main()