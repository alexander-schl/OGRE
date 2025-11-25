
import argparse

def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="The path of the viral hits mapped to ref coordinates tsv file."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="The path of the output bed file."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    input_file = args.input
    output_file = args.output

    with open(input_file) as file:
        lines = file.read().splitlines()
        lines = [x.split("\t") for x in lines]

    with open(output_file, "w") as file:
        for l in lines[1:]:
            chrom = l[4]
            hit_id = l[0]

            # # aligned_start
            # if l[6] != "None":
            #     start = l[6]
            # else:
            #     start = l[8]
            #
            # # missing
            # if l[7] != "None":
            #     end = l[7]
            # else:
            #     end = l[9]
            start = l[-2]
            end = l[-1]
            file.write(f"{chrom}\t{start}\t{end}\t{hit_id}\n")

if __name__ == "__main__":
    main()
