import argparse
import pandas as pd
from pathlib import Path
import glob
import os
import re

COORD_RE = re.compile(r"^[^:\s]+:\d+-\d+$")


def parse_locus_entry(line):
    """Parse a blacklist line into (chrom, start, end, refs, viral_coords)."""
    parts = line.strip().split("\t")
    locus = parts[0]
    chrom, coords = locus.split(":")
    start, end = map(int, coords.split("-"))

    refs = set()
    viral_coords = []

    if len(parts) >= 2 and parts[1]:
        refs = set(parts[1].split(","))

    if len(parts) == 3 and parts[2]:
        for v in parts[2].split(","):
            c, co = v.split(":")
            s, e = map(int, co.split("-"))
            viral_coords.append((c, s, e))

    return chrom, start, end, refs, viral_coords

def parse_viral_coord(val):
    val = str(val).strip()
    if val in {"", "NA", "NaN", "nan", "None", ".", "-", "NULL"}:
        return None
    #val = re.sub(r"^[A-Za-z0-9]+_", "", val)
    if not COORD_RE.match(val):
        return None
    chrom, coords = val.split(":", 1)
    start, end = map(int, coords.split("-"))
    return chrom, start, end


def locus_str(chrom, start, end):
    return f"{chrom}:{start}-{end}"


def extend_coords(start, end, flank_size):
    start = max(1, start - flank_size)
    end = end + flank_size
    return start, end


def merge_loci_df(loci, fraction, require_fraction=True):
    """Merge loci intervals with refs + viral coords."""
    if not loci:
        return []

    df = pd.DataFrame(loci, columns=["chrom", "start", "end", "refs", "viral"])
    df = df.sort_values(["chrom", "start", "end"]).reset_index(drop=True)

    merged = []
    cur_chrom, cur_start, cur_end, cur_refs, cur_viral = df.iloc[0]
    cur_refs = list(cur_refs)
    cur_viral = list(cur_viral)

    for _, row in df.iloc[1:].iterrows():
        chrom, start, end, refs, viral = row
        refs = list(refs)
        viral = list(viral)

        if chrom != cur_chrom:
            merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_viral))
            cur_chrom, cur_start, cur_end, cur_refs, cur_viral = chrom, start, end, refs, viral
            continue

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

            for r in refs:
                if r not in cur_refs:
                    cur_refs.append(r)

            cur_viral.extend(viral)
        else:
            merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_viral))
            cur_chrom, cur_start, cur_end, cur_refs, cur_viral = chrom, start, end, refs, viral

    merged.append((cur_chrom, cur_start, cur_end, cur_refs, cur_viral))
    return merged


def merge_viral_coords(coords, fraction):
    """Merge viral alignment intervals."""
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


def main():
    parser = argparse.ArgumentParser()

    parser.add_argument("-i", "--input", required=True)
    parser.add_argument("--overlapped", required=True)
    parser.add_argument("-r", "--reference", required=True)
    parser.add_argument("-o", "--output", required=True)
    parser.add_argument("--flank_size", type=int, default=50)
    parser.add_argument("--fraction", type=float, default=0.5)

    args = parser.parse_args()

    flank_size = args.flank_size
    fraction = args.fraction
    reference = args.reference

    df = pd.read_csv(args.input, sep="\t", dtype=str).fillna("")
    viral_locus_col = next(c for c in df.columns if c.startswith("viral_indel_locus_"))

    outdir = Path(args.output)
    outdir.mkdir(parents=True, exist_ok=True)

    overlap_files = glob.glob(args.overlapped)

    for col in [c for c in df.columns if c.endswith("_viral_alignment_coords")]:
        prefix = col.replace("_viral_alignment_coords", "")
        df[col] = df[col].str.replace(fr"^{prefix}_", "", regex=True)

    for col in [c for c in df.columns if c.endswith("_indel_presence")]:
        prefix = col.replace("_indel_presence", "")
        viral_col = f"{prefix}_viral_alignment_coords"
        blacklist_file = outdir / f"{prefix}_blacklist.tsv"

        existing = []
        if blacklist_file.exists():
            with open(blacklist_file) as f:
                for line in f:
                    if line.strip():
                        existing.append(parse_locus_entry(line))

        # === Add outgroup loci ===
        for _, row in df.iterrows():
            if row[col].endswith(("+", "?")):
                chrom, coords = row[viral_locus_col].split(":")
                start, end = map(int, coords.split("-"))
                start, end = extend_coords(start, end, args.flank_size)
                existing.append((chrom, start, end, {args.reference}, []))

        existing = merge_loci_df(existing, args.fraction, require_fraction=False)

        # === Add viral alignment coords per OUTGROUP locus ===
        for _, row in df.iterrows():
            if not row[col].endswith(("+", "?")):
                continue
            if viral_col not in df.columns:
                continue

            val = str(row[viral_col]).strip()
            if val in {"", "NA", "NaN", "nan", "None", ".", "-", "NULL"}:
                continue

            if not COORD_RE.match(val):
                #print(f"WARNING: skipping non-coordinate viral entry '{val}' in row {_}")
                continue

            vchrom, vcoords = val.split(":", 1)
            #vchrom = vchrom.split("_",1)[1] # remove species prefix
            vstart, vend = map(int, vcoords.split("-"))
            v_interval = (vchrom, vstart, vend)

            # get the OUTGROUP locus for this row
            og_chrom, og_coords = row[viral_locus_col].split(":")
            og_start, og_end = map(int, og_coords.split("-"))
            og_start, og_end = extend_coords(og_start, og_end, args.flank_size)

            # find the corresponding blacklist locus (by overlap)
            attached = False
            for i, (chrom, start, end, refs, viral_list) in enumerate(existing):
                if chrom != og_chrom:
                    continue

                overlap_start = max(start, og_start)
                overlap_end = min(end, og_end)
                overlap = max(0, overlap_end - overlap_start + 1)
                len1 = end - start + 1
                len2 = og_end - og_start + 1

                if (overlap / len1 >= args.fraction) or (overlap / len2 >= args.fraction):
                    viral_list.append(v_interval)
                    viral_list = merge_viral_coords(viral_list, args.fraction)
                    existing[i] = (chrom, start, end, refs, viral_list)
                    attached = True
                    break

            if not attached:
                print(f"WARNING: could not attach viral coords {val} to outgroup locus {row[viral_locus_col]}")

        # === Add loci from overlapped files (outgroup + viral coords) ===
        for ov_file in overlap_files:
            with open(ov_file, "r") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue

                    parts = line.split()
                    if len(parts) < 2:
                        continue

                    og_val, v_val = parts[0], parts[1]

                    # ---- parse outgroup locus ----
                    if not COORD_RE.match(og_val):
                        continue
                    og_chrom, og_coords = og_val.split(":", 1)
                    og_start, og_end = map(int, og_coords.split("-"))
                    og_start, og_end = extend_coords(og_start, og_end, flank_size)

                    # ---- parse viral coord ----
                    v_parsed = parse_viral_coord(v_val)
                    if v_parsed is None:
                        continue
                    vchrom, vstart, vend = v_parsed
                    v_interval = (vchrom, vstart, vend)

                    # ---- add / merge outgroup locus ----
                    existing.append((og_chrom, og_start, og_end, {reference}, []))

        # === Attach viral coords from overlapped files ===
        for ov_file in overlap_files:
            with open(ov_file, "r") as f:
                for line in f:
                    line = line.strip()
                    if not line:
                        continue

                    parts = line.split()
                    if len(parts) < 2:
                        continue

                    og_val, v_val = parts[0], parts[1]

                    if not COORD_RE.match(og_val):
                        continue
                    og_chrom, og_coords = og_val.split(":", 1)
                    og_start, og_end = map(int, og_coords.split("-"))
                    og_start, og_end = extend_coords(og_start, og_end, flank_size)

                    v_parsed = parse_viral_coord(v_val)
                    if v_parsed is None:
                        continue
                    vchrom, vstart, vend = v_parsed
                    v_interval = (vchrom, vstart, vend)

                    # attach to matching outgroup locus
                    for i, (chrom, start, end, refs, viral_list) in enumerate(existing):
                        if chrom != og_chrom:
                            continue

                        overlap_start = max(start, og_start)
                        overlap_end = min(end, og_end)
                        overlap = max(0, overlap_end - overlap_start + 1)
                        len1 = end - start + 1
                        len2 = og_end - og_start + 1

                        if (overlap / len1 >= fraction) or (overlap / len2 >= fraction):
                            viral_list.append(v_interval)
                            viral_list = merge_viral_coords(viral_list, fraction)
                            existing[i] = (chrom, start, end, refs, viral_list)
                            break

        # merge outgroup loci first
        existing = merge_loci_df(existing, fraction, require_fraction=True)

        # === Write blacklist ===
        with open(blacklist_file, "w") as f:
            for chrom, start, end, refs, viral_list in sorted(existing):
                ref_str = ",".join(refs)
                viral_str = ",".join(locus_str(c, s, e) for c, s, e in viral_list)
                if viral_str != "":
                    f.write(f"{locus_str(chrom, start, end)}\t{ref_str}\t{viral_str}\n")

    # cleanup overlap files
    for ov in overlap_files:
        try:
            # os.remove(ov)
            pass
        except:
            pass


if __name__ == "__main__":
    main()
