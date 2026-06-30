import glob
import os
import argparse
import traceback

def split_outside_parentheses(s, delimiter=","):
    parts = []
    current = []
    depth = 0

    for char in s:
        if char == '(':
            depth += 1
        elif char == ')':
            depth -= 1
        elif char == delimiter and depth == 0:
            parts.append(''.join(current).strip())
            current = []
            continue
        current.append(char)

    if current:
        parts.append(''.join(current).strip())

    return parts


def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-p", "--path",
        type=str,
        required=True,
        help="The glob path of mapped hits in the reference i.e. ./all_virushits_HLmyoMyo6_in_hg38_vs*.bed"
    )

    parser.add_argument(
        "-q", "--queries",
        type=str,
        required=True,
        help="List of all the queries to be included in the sites.tsv."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="The name of the sites.tsv output file."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    glob_path = args.path
    queries_path = args.queries
    output_path = args.output

    #command = f"cat {glob_path} | cut -d$'\t' -f1 | cut -d$'(' -f 1 | sort -u | cut -d$'$' -f1 | sort -u"

    paths = glob.glob(glob_path)
    sites = []
    for filepath in paths:
        with open(filepath) as file:
            lines = file.read().splitlines()[1:]
            lines = [l.split("\t")[0] for l in lines]
            sites_of_file = [l.split("$") for l in lines]
            sites_with_topvirus = []
            for s in sites_of_file:
                site = s[0]
                # extract all viruses that scored a hit in that region and get the one with the lowest e value
                # account for comma in annotation...
                virus_hits = split_outside_parentheses(s[2],",")
                virus_hits_evalues = []
                # get evalue
                for v in virus_hits:
                    evalue = v.split("_")[-2]
                    virus_hits_evalues.append((v, evalue))
                try:
                    virus_hits_evalues.sort(key=lambda x: float(x[1]))
                except ValueError:
                    traceback.print_exc()
                sites_with_topvirus.append((site,virus_hits_evalues[0][1],[x[0] for x in virus_hits_evalues]))

            best_hits = {}
            for gene, evalue, info in sites_with_topvirus:
                if gene not in best_hits:
                    try:
                        best_hits[gene] = [gene, float(evalue), info]
                    except:
                        print(sites_with_topvirus)
                elif gene in best_hits and float(evalue) < float(best_hits[gene][1]):
                    try:
                        best_hits[gene][1] = float(evalue)
                        best_hits[gene][2] += info
                    except:
                        print(sites_with_topvirus)

            # Convert back the float to string if needed (or keep as float)
            unique_sites = [(gene, f"{evalue:.2e}", info) for gene, evalue, info in best_hits.values()]
            for us in unique_sites:
                sites.append(us)

        print(f"Finished preparing sites for {filepath}")


    # result = subprocess.run(command, shell=True, capture_output=True, text=True)
    # if result.returncode == 0:
    #     pass
    # else:
    #     print("Error:", result.stderr)

    # sites = result.stdout.splitlines()
    # print(sites[:10])

    with open(queries_path) as file:
        bats = file.read().splitlines()

    # fill sites_dict with keys
    sites_dict = dict()
    for site_tuple in sites:
        site = site_tuple[0]
        evalue = site_tuple[1]
        virus = site_tuple[2]
        sites_dict[site] = dict()
        sites_dict[site]["gene"] = ""
        sites_dict[site]["chr"] = ""
        sites_dict[site]["start"] = ""
        sites_dict[site]["end"] = ""
        sites_dict[site]["evalue"] = evalue
        sites_dict[site]["virus"] = virus
        for bat in bats:
            sites_dict[site][f"{bat}"] = ""

    # fill sites_dict with values
    for bat_file in glob.glob(glob_path):
        # print(bat_file)
        with open(bat_file) as file:
            lines = file.read().splitlines()
            lines = [x.split("\t") for x in lines]
            bat = os.path.basename(bat_file).split("_vs")[1].split(".")[0]
            for line in lines[1:]:
                start, end = line[0].split("$")[0].split(":")[1].split("-")
                site = line[0].split("(")[0].split("$")[0]
                chrom, coords = site.split(":")
                s, e = coords.split("-")
                s = int(s)
                e = int(e)
                s+=1 # increase start coord for display purposes in browser
                non_bed_format_site = f"{chrom}:{s}-{e}"
                sites_dict[site]["gene"] = non_bed_format_site
                sites_dict[site]["chr"] = line[3]
                sites_dict[site]["start"] = start
                sites_dict[site]["end"] = end
                # check if region aligns in query
                if line[14] != "None" and line[15] != "None":
                    sites_dict[site][f"{bat}"] = f"{line[4]},{line[14]},{line[15]},{line[5]},{line[1]}"
                # otherwise take closest aligning flanks
                else:
                    sites_dict[site][f"{bat}"] = f"{line[4]},{line[8]},{line[9]},{line[5]},{line[1]}"

    output_lines = []

    bat_header = ""
    for bat in bats:
        bat_header += f"\t{bat}"

    for site in sites_dict:
        #print(sites_dict[site].values())
        values = list(sites_dict[site].values())
        values[5] = "$".join(values[5])
        line = "\t".join(list(values))
        output_lines.append(line)

    with open(output_path, "w") as file:
        file.write(f"site\tchr\tstart\tend\ttop_evalue\tvirus{bat_header}\n")
        for line in output_lines:
            file.write(f"{line}\n")

if __name__ == "__main__":
    main()
