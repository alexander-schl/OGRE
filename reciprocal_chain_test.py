import glob
import os
import subprocess
import argparse


def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Checks if reciprocal mapping fo viral hits chose the same chain.")

    parser.add_argument(
        "-f", "--forward",
        type=str,
        required=True,
        help="Viral hit .tsv file from bat to reference."
    )

    parser.add_argument(
        "-r", "--reverse",
        type=str,
        required=True,
        help="Viral hit .tsv file from reference to bat."
    )

    parser.add_argument(
        "-oc", "--output_correct",
        type=str,
        required=True,
        help="Output file for hits that passed the reciprocal chain test."
    )

    parser.add_argument(
        "-ow", "--output_wrong",
        type=str,
        required=True,
        help="Output file for hits that failed the reciprocal chain test."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    forward_file = args.forward
    reverse_file = args.reverse
    output_correct = args.output_correct
    output_wrong = args.output_wrong

    with open(forward_file) as file:
        forward_lines = file.read().splitlines()
        forward_lines_header = forward_lines[0].split("\t")
        forward_lines = [x.split("\t") for x in forward_lines[1:]]
        #forward_lines_header = forward_lines[0].split("\t")

    with open(reverse_file) as file:
        reverse_lines = file.read().splitlines()
        reverse_lines = [x.split("\t") for x in reverse_lines[1:]]

    f_coords = []
    for l in forward_lines:
        f_coord = f"{l[0]}#{l[1]}#{l[4]}"
        f_coords.append(f_coord)

    r_coords = []
    r_coords_ref = []
    for l in reverse_lines:
        r_coord = f"{l[0].split("$", 1)[1]}#{l[1]}#{l[3]}"
        ref = l[0].split("$")[0]
        r_coords_ref.append(ref)
        r_coords.append(r_coord)

    wrongly_mapped = []
    correctly_mapped = [forward_lines_header]
    for i, f in enumerate(f_coords):
        if f not in r_coords:
            wrongly_mapped.append(f)
        else:
            correctly_mapped.append(forward_lines[i])

    wrongly_mapped_reverse = []
    for w in wrongly_mapped:
        coord = w.split("$")[0]
        for r in r_coords:
            if r.startswith(coord):
                chain_id, chrom = r.split("#")[1:]
                index = r_coords.index(r)
                ref = r_coords_ref[index]
                w += f"#reverse_{chain_id}#reverse_{chrom}#refpos_{ref}"
                wrongly_mapped_reverse.append(w)
                break

    with open(output_correct, "w") as file:
        for c in correctly_mapped:
            to_print = "\t".join(c)
            file.write(to_print + "\n")

    with open(output_wrong, "w") as file:
        for w in wrongly_mapped_reverse:
            to_print = f"{w.split("$")[0]}#{'#'.join(w.split('#')[1:])}"
            file.write(to_print + "\n")


if __name__ == "__main__":
    main()
