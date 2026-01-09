import argparse
import pandas as pd
from pathlib import Path
import glob
import os


def parse_locus_entry(line):
    """Parse a blacklist line into (chrom, start, end, refs)."""
    locus, refs = line.strip().split("\t", 1)
    chrom, coords = locus.split(":")
    start, end = map(int, coords.split("-"))
    refs = set(refs.split(","))
    return chrom, start, end, refs


def locus_str(chrom, start, end):
    return f"{chrom}:{start}-{end}"


def extend_coords(start, end, flank_size):
    start = max(1, start - flank_size)
    end = end + flank_size
    return start, end


def merge_loci_df(loci, fraction, require_fraction=True):
    """
    Merge loci into non-overlapping intervals.
    loci: list of (chrom, start, end, refs) where refs is a list of reference strings
    """
    if not loci:
        return []

    df = pd.DataFrame(loci, columns=["chrom", "start", "end", "refs"])
    df = df.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    merged = []
    cur_chrom, cur_start, cur_end, cur_refs = df.iloc[0]
    cur_refs = list(cur_refs)  # ensure list

    for _, row in df.iloc[1:].iterrows():
        chrom, start, end, refs = row
        refs = list(refs)

        if chrom != cur_chrom:
            merged.append((cur_chrom, cur_start, cur_end, cur_refs))
            cur_chrom, cur_start, cur_end, cur_refs = chrom, start, end, refs
            continue

        # check overlap
        if require_fraction:
            overlap_start = max(cur_start, start)
            overlap_end = min(cur_end, end)
            overlap = max(0, overlap_end - overlap_start + 1)
            len_cur = cur_end - cur_start + 1
            len_new = end - start + 1
            cond = (overlap / len_cur >= fraction) or (overlap / len_new >= fraction)
        else:
            cond = start <= cur_end

        if cond:
            cur_end = max(cur_end, end)
            # merge references preserving order & uniqueness
            for r in refs:
                if r not in cur_refs:
                    cur_refs.append(r)
        else:
            merged.append((cur_chrom, cur_start, cur_end, cur_refs))
            cur_chrom, cur_start, cur_end, cur_refs = chrom, start, end, refs

    merged.append((cur_chrom, cur_start, cur_end, cur_refs))
    return merged


def filter_overlaps(overlap_loci, blacklist_loci, fraction):
    """
    Keep overlap loci only if >=fraction% covered in either direction by some blacklist locus.
    Both inputs are lists of (chrom, start, end, refs).
    """
    if not overlap_loci or not blacklist_loci:
        return []

    df_ov = pd.DataFrame(overlap_loci, columns=["chrom", "start", "end", "refs"])
    df_bl = pd.DataFrame(blacklist_loci, columns=["chrom", "start", "end", "refs"])

    keep = []
    for chrom, group in df_ov.groupby("chrom"):
        bl = df_bl[df_bl["chrom"] == chrom]
        if bl.empty:
            continue
        for _, ov in group.iterrows():
            ov_len = ov.end - ov.start + 1
            overlap_start = bl["start"].clip(lower=ov.start)
            overlap_end = bl["end"].clip(upper=ov.end)
            overlap_len = (overlap_end - overlap_start + 1).clip(lower=0)
            bl_len = bl["end"] - bl["start"] + 1
            cond = (overlap_len / ov_len >= fraction) | (overlap_len / bl_len >= fraction)
            if any(cond):
                keep.append((chrom, ov.start, ov.end, set(ov.refs)))
    return keep


def main():
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="The path of the combined evidence file for a reference."
    )

    parser.add_argument(
        "--overlapped",
        type=str,
        required=True,
        help="The glob path of the loci that overlapped with loci in the current blacklists and now need to be merged together."
    )

    parser.add_argument(
        "-r", "--reference",
        type=str,
        required=True,
        help="The name of the reference used to create the evidence file."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="The output folder with the blacklist files. Creates the files if they don't exist."
    )

    parser.add_argument(
        "--flank_size",
        type=int,
        required=False,
        default=50,
        help="The flank size used in the indel_verification step."
    )

    parser.add_argument(
        "--fraction",
        type=float,
        required=False,
        default=0.5,
        help="The minimal amount of overlap for a blacklisted locus and a potential EVE to be considered identical."
    )

    args = parser.parse_args()

    input_file = args.input
    overlap_file_glob = args.overlapped
    output_folder = args.output
    reference = args.reference
    flank_size = args.flank_size
    fraction = args.fraction

    outdir = Path(output_folder)
    outdir.mkdir(parents=True, exist_ok=True)

    overlap_files = glob.glob(overlap_file_glob)

    # Read TSV
    df = pd.read_csv(input_file, sep="\t", dtype=str).fillna("")

    viral_locus_col = next((c for c in df.columns if c.startswith("viral_indel_locus_")), None)
    if viral_locus_col is None:
        raise ValueError("No column starting with 'viral_indel_locus_' found.")

    for col in [c for c in df.columns if c.endswith("_indel_presence")]:
        prefix = col[:-len("_indel_presence")]
        blacklist_file = outdir / f"{prefix}_blacklist.tsv"

        # Load existing blacklist
        existing_coords = []
        if blacklist_file.exists():
            with open(blacklist_file, "r") as bf:
                for line in bf:
                    if line.strip():
                        existing_coords.append(parse_locus_entry(line))

        # Add evidence loci (always, merged with any overlap)
        evidence_coords = []
        for _, row in df.iterrows():
            value = str(row[col])
            if value.endswith(("+", "?")):
                locus_value = str(row[viral_locus_col])
                chrom, start, end = locus_value.split(":")[0], *map(int, locus_value.split(":")[1].split("-"))
                start, end = extend_coords(start, end, flank_size)
                evidence_coords.append((chrom, start, end, {reference}))
        existing_coords.extend(evidence_coords)
        existing_coords = merge_loci_df(existing_coords, fraction, require_fraction=False)

        # Add loci from overlapped files (only if >=80% overlap with existing)
        overlap_coords = []
        for ov_file in overlap_files:
            with open(ov_file, "r") as f:
                for line in f:
                    locus = line.strip()
                    if not locus:
                        continue
                    chrom, coords = locus.split(":")
                    start, end = map(int, coords.split("-"))
                    start, end = extend_coords(start, end, flank_size)
                    overlap_coords.append((chrom, start, end, {reference}))
        filtered_overlap = filter_overlaps(overlap_coords, existing_coords, fraction)
        existing_coords.extend(filtered_overlap)
        existing_coords = merge_loci_df(existing_coords, fraction, require_fraction=True)

        # Write updated blacklist
        with open(blacklist_file, "w") as f:
            for chrom, start, end, refs in sorted(existing_coords):
                ref_str = ",".join(refs)
                f.write(f"{locus_str(chrom, start, end)}\t{ref_str}\n")

    # Delete overlap files at the very end
    for ov_file in overlap_files:
        try:
            os.remove(ov_file)
        except OSError:
            pass


if __name__ == "__main__":
    main()
