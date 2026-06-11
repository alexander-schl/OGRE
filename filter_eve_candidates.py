import argparse
import sys


def min_evalue(annotation_field):
    """Return the minimum e-value across all comma-separated annotations.

    Each annotation has the e-value as the second-to-last underscore-separated
    field, e.g. 'YP_009268898.1(...)_26.984_63_4.65e-11_23.5' -> 4.65e-11.
    """
    best = float("inf")
    for annotation in annotation_field.split(","):
        parts = annotation.split("_")
        if len(parts) < 2:
            continue
        try:
            best = min(best, float(parts[-2]))
        except ValueError:
            continue
    return best


def main():
    parser = argparse.ArgumentParser(
        description="Filter EVE candidate TSV by minimum e-value across all annotations."
    )
    parser.add_argument("-i", "--input", required=True, help="Input EVE candidate TSV (4 columns)")
    parser.add_argument("-o", "--output", required=True, help="Output filtered TSV")
    parser.add_argument(
        "--evalue",
        type=float,
        default=1e-15,
        help="Keep candidates whose best e-value is strictly below this threshold (default: 1e-15)",
    )
    args = parser.parse_args()

    kept = removed = 0

    with open(args.input) as infile, open(args.output, "w") as outfile:
        for line in infile:
            stripped = line.rstrip("\n")
            if not stripped:
                continue
            parts = stripped.split("\t")
            if len(parts) < 4:
                outfile.write(line)
                continue
            if min_evalue(parts[3]) < args.evalue:
                outfile.write(line)
                kept += 1
            else:
                removed += 1

    print(f"File: {args.input} Kept: {kept}  Removed: {removed}", file=sys.stderr)


if __name__ == "__main__":
    main()
