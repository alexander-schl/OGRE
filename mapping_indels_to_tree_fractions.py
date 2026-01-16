import argparse
import logging
import glob
import os
import json

from ete3 import TreeStyle, NodeStyle
from ete3 import Tree
from collections import defaultdict

# Or DEBUG for more verbosity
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


# Tree Style for better visualization
def my_tree_style():
    ts = TreeStyle()
    ts.show_leaf_name = True  # Show leaf names
    ts.show_branch_length = False
    ts.show_branch_support = False
    return ts


# Apply node styles (optional)
def apply_node_styles(tree):
    for node in tree.traverse():
        nstyle = NodeStyle()
        nstyle["size"] = 8 if not node.is_leaf() else 0  # Size for internal nodes
        nstyle["fgcolor"] = "red" if not node.is_leaf() else "black"
        node.set_style(nstyle)


# Function to map insertions to MRCA nodes and add insertion labels
# def map_insertions(tree, taxa_insertions):
#     # Assign names to unnamed internal nodes
#     unnamed_node_counter = 1
#     for node in tree.traverse():
#         if not node.name:
#             node.name = f"Node_{unnamed_node_counter}"
#             unnamed_node_counter += 1
#
#     # A dictionary to count insertions at each node
#     # node_insertion_count = {node.name: [] for node in tree.traverse()}
#     node_insertion_count = {node.name: 0 for node in tree.traverse()}
#     # print(taxa_insertions.values())
#
#     num_insertions = len(next(iter(taxa_insertions.values())))  # Total number of insertions
#     results = []
#
#     # Loop through each insertion index
#     for i in range(num_insertions):
#         # Find taxa where this insertion is present
#         taxa_with_insertion = [
#             taxon for taxon, presence_list in taxa_insertions.items() if presence_list[i] == 1
#         ]
#         if len(taxa_with_insertion) == 1:
#             #print(taxa_with_insertion)
#             continue
#
#         if taxa_with_insertion:  # If any taxa have this insertion
#             mrca = tree.get_common_ancestor(taxa_with_insertion)
#             # if mrca.name == "Node_1":
#             #    print(taxa_with_insertion)
#             # node_insertion_count[mrca.name].append(i)  # Increment insertion count for the MRCA node
#             node_insertion_count[mrca.name] += 1
#             results.append((i, taxa_with_insertion, mrca.name))
#             # print(f"Insertion {i}: MRCA for taxa {taxa_with_insertion} is at node {mrca.name}")
#
#     # Annotate nodes with their insertion counts
#     for node in tree.traverse():
#         if node_insertion_count[node.name] > 0:
#             # if len(node_insertion_count[node.name]) > 0:
#             label = f"{node.name}\nInsertions: {node_insertion_count[node.name]}"
#             node.add_face(TextFace(label, fsize=10, fgcolor="blue"), column=0, position="branch-top")
#
#     return results
def prepare_insertions(input_file, evalue):
    with open(input_file) as file:
        lines = file.read().splitlines()
        lines = [l.strip() for l in lines]

    lines = [l.split("\t") for l in lines]
    header_queries = ""
    if lines[0][0].startswith("viral_indel_locus"):
        header_queries = lines[0]
        # filter for query names
        header_queries = [x.split("_")[0] for x in header_queries if x.endswith("_indel_presence")]
    indel_outcomes = []
    for line in lines[1:]:  # skip header
        if float(line[1]) > evalue:
            logger.info(f"E-value is too high for EVE {line[0]}. Skipping...")
            continue
        indel_presence_line = []
        for v in line:
            # filter every line for indel outcomes
            if line.index(v) == 0 or (v.endswith("+") or v.endswith("?") or v.endswith("-")):
                indel_presence_line.append(v)
        indel_outcomes.append(indel_presence_line)

    # filter out indels that are present in the outgroup -> they are probably too old to be mapped properly
    # keep only definite absence in outgroup
    insertions = []
    for indel in indel_outcomes:
        if indel[1].endswith("-"):
            insertions.append(indel)
        else:
            logger.info(f"EVE {indel[0]} is not absent in outgroup. Viral integration too old? Skipping...")
    #insertions = [indel for indel in indel_outcomes if indel[1].endswith("-")]

    for i, v in enumerate(insertions):
        # get length in outgroup
        splitter = v[0].split("-")
        start = splitter[0].split(":")[1]
        end = splitter[1]
        length = int(end) - int(start)
        logger.debug(f"Index {i}\tlength_{length};{v[0]}")

    # create empty dict with bats as keys
    insertion_matrix = dict()
    insertion = insertions[0]
    for i in range(1, len(insertion)):
        # key = insertion[i].split("_")[0]
        # header file is one element short because it does not viral_indel_locus
        key = header_queries[i - 1]
        insertion_matrix[key] = []

    # fill insertion dict with insertions
    indel_presences_locus = [x[1:] for x in insertions]
    for outcomes in indel_presences_locus:
        for i in range(len(outcomes)):
            # print(x)
            query_name = header_queries[i]
            insertion_matrix[query_name].append(outcomes[i])

    # convert insertion presence -, ?, + to 0 and 1
    for key in insertion_matrix:
        insertions_convert = insertion_matrix[key]
        insertions01 = []
        for event in insertions_convert:
            if event.endswith("+"):
                insertions01.append("+")
            elif event.endswith("?"):
                insertions01.append("?")
            else:
                insertions01.append("-")

        insertion_matrix[key] = insertions01

    insertions_loci = [x[0] for x in insertions]

    return insertion_matrix, insertions_loci

from collections import defaultdict

from collections import defaultdict

def map_insertions(tree, taxa_insertions, insertions_loci, homoplasy_flag):
    unnamed_node_counter = 1
    for node in tree.traverse():
        if not node.name:
            node.name = f"Node_{unnamed_node_counter}"
            unnamed_node_counter += 1

    node_insertion_map = defaultdict(list)
    num_insertions = len(next(iter(taxa_insertions.values())))
    logging_results = []

    for i in range(num_insertions):
        positive_taxa = [taxon for taxon, states in taxa_insertions.items() if states[i] == '+']
        ambiguous_taxa = [taxon for taxon, states in taxa_insertions.items() if states[i] == '?']
        absent_taxa = [taxon for taxon, states in taxa_insertions.items() if states[i] == '-']

        if not positive_taxa:
            continue  # No positive taxa to map

        # if an EVE is only present in the reference and ambiguous in all other taxa (except the outgroup),
        # assign it as species-specific
        if len(positive_taxa) == 1 and len(absent_taxa) == 1:
            absent_taxa += ambiguous_taxa
            ambiguous_taxa = []


        root = tree.get_tree_root()

        # --- start with MRCA of positives (works for single or multiple) ---
        current_taxa = set(positive_taxa)
        current_mrca = tree.get_common_ancestor(current_taxa)
        leaves_under_mrca = {leaf.name for leaf in current_mrca.iter_leaves()}
        ignored_absent_taxa = set()

        if not homoplasy_flag:
            if len(positive_taxa) > 1:
                # only filter if multiple positives AND MRCA includes -
                homoplasy_cases = leaves_under_mrca & set(absent_taxa)
                if homoplasy_cases:
                    logger.info(f"Homoplasy detected in {','.join(homoplasy_cases)}. "
                                f"Skipping {insertions_loci[i]}...")
                    continue
                else:
                    current_taxa = leaves_under_mrca
        else:
            ignored_absent_taxa = leaves_under_mrca & set(absent_taxa)
            current_taxa = leaves_under_mrca

        # Skip if current MRCA is root
        if current_mrca == root:
            # For single positives, fall back to the leaf itself
            if len(positive_taxa) == 1:
                pos_leaf = tree & positive_taxa[0]  # get leaf node
                current_mrca = pos_leaf
            else:
                continue

        mrcas = [current_mrca]
        included_taxa = [set(current_taxa)]

        # --- Expand basally by climbing parents and adding ambiguous taxa ---
        expanded = True
        while expanded:
            expanded = False
            parent = current_mrca.up
            if parent is None or parent == root:
                break  # don't go past root

            leaves_under_parent = {leaf.name for leaf in parent.iter_leaves()}
            # Ambiguous taxa that would be gained if we expand
            gained_amb = leaves_under_parent & set(ambiguous_taxa)

            if not gained_amb:
                break  # no new ambiguous taxa gained by moving up

            # Check whether expansion would bring in unwanted "-" taxa
            if homoplasy_flag:
                if leaves_under_parent & (set(absent_taxa) - ignored_absent_taxa):
                    break
            else:
                if leaves_under_parent & set(absent_taxa):
                    break

            # Expansion is allowed
            current_mrca = parent
            current_taxa |= gained_amb
            if current_mrca not in mrcas:
                mrcas.append(current_mrca)
            included_taxa.append(set(current_taxa))
            expanded = True

        # Assign insertion evenly across all accepted MRCA nodes
        share = round(1.0 / len(mrcas), 3)
        for mrca_node in mrcas:
            node_insertion_map[mrca_node.name].append((insertions_loci[i], share))

        logging_results.append((insertions_loci[i], list(current_taxa), [n.name for n in mrcas]))

    return node_insertion_map, logging_results


def label_tree(tree, node_insertion_map, insertions_flag, output_file, eve_per_time=True):
    # Label nodes
    insertion_label_strings = []
    for node in tree.traverse():
        insertions = node_insertion_map.get(node.name, [])
        if insertions:
            insertion_string = ','.join(f"{loc}({share})" for loc, share in insertions[:10])
            if insertions_flag:
                insertion_label_strings.append(f"{node.name}\t{insertion_string}")
            else:
                insertions_fractions = 0
                for loc, share in insertions:
                    insertions_fractions += float(share)
                insertions_fractions = round(insertions_fractions, 2)
                if eve_per_time:
                    eve_scale = insertions_fractions / float(node.dist)
                    node.name += f"_{insertions_fractions}_EVEs_{round(eve_scale, 2)}_EVEs/My"
                    #node.name += f" {insertions_fractions} EVEs~ {round(eve_scale, 2)} EVEs/My"
                    #node.name = f"'{node.name}'"
                else:
                    node.name += f"_{insertions_fractions}_EVEs"
        else:
            if "Node_" in node.name:
                node.name = ""

    if insertions_flag:
        with open("/projects/project-aschleiter/viruses/bats/tree/itol_label.txt") as file:
        #with open("/home/aschleiter/master/mapped_to_tree/itol_label.txt") as file:
            label_lines = file.read().splitlines()

        with open(f"{output_file}_label.txt", "w") as file:
            for l in label_lines:
                file.write(f"{l}\n")
            for i in insertion_label_strings:
                file.write(f"{i}\n")

    return tree

def main():
    # Create the argument parser
    parser = argparse.ArgumentParser(description="Process and save output to a specified file.")

    parser.add_argument(
        "-i", "--input",
        type=str,
        required=True,
        help="The path of the evidence file of verified indels."
    )

    parser.add_argument(
        "-t", "--tree",
        type=str,
        required=True,
        help="The path of the tree file."
    )

    parser.add_argument(
        "-o", "--output",
        type=str,
        required=True,
        help="The path of the output file."
    )

    parser.add_argument(
        "-s","--summary",
        type=str,
        required=False,
        help="The path of the summary file."
    )

    parser.add_argument(
        "--homoplasy",
        action='store_true',
        help="Homoplasy mode. When chechking for MRCA and trying to map more basally, ignore absence in a species if at least one presence is recorded."
    )

    parser.add_argument(
        "-v", "--verbose",
        action='store_true',
        help="Verbose output. Prints the indel events."
    )

    parser.add_argument(
        "--insertions",
        action='store_true',
        help="Maps the indices of the insertions to the tree. If omitted, just their number gets mapped."
    )

    parser.add_argument(
        "--evalue",
        type=float,
        required=False,
        default=1,
        help="Exclude EVEs with e-values that are larger than this number."
    )

    # Parse the command-line arguments
    args = parser.parse_args()

    # Access the input and output file names
    input_string = args.input
    tree_file = args.tree
    output_file = args.output
    insertions_flag = args.insertions
    homoplasy_flag = args.homoplasy
    summary_file = args.summary
    evalue = args.evalue

    # Create .log filename based on output file
    log_file = f"{args.output}.log"

    if not summary_file:
        summary_file = f"{output_file}.summary"

    # Set up logger *after* parsing args
    setup_logger(log_file, verbose=args.verbose)

    # open tree and convert to ETE3
    # tree_path = "/projects/project-aschleiter/viruses/bats/tree/tree21fam0.tree"
    # tree_path = "/projects/project-aschleiter/viruses/analysis/pisco7bats/7bats.nwk"
    with open(tree_file) as file:
        tree = Tree(file.read())

    list_of_node_insertion_maps = []

    input_files = glob.glob(input_string)

    logger.info(f"Input files are: {input_files}")

    # delete summary file from previous run
    if os.path.isfile(summary_file):
        os.remove(summary_file)

    json_summary_list = []

    for i, input_file in enumerate(input_files):
        insertion_matrix, insertions_loci = prepare_insertions(input_file, evalue)

        # Map insertions
        node_insertion_map, logging_results = map_insertions(tree, insertion_matrix, insertions_loci, homoplasy_flag)
        for mi in logging_results:
            logger.debug(mi)

        logger.info(f"In iteration {i} using input file {input_file} these indels were mapped to the tree:")
        for node in node_insertion_map:
            insertions = node_insertion_map[node]
            insertions_fractions = 0
            for loc, share in insertions:
                insertions_fractions += float(share)
            insertions_fractions = round(insertions_fractions, 2)
            logger.info(f"{node}: {insertions_fractions}")

        list_of_node_insertion_maps.append(node_insertion_map)

        # create summary file that has one line per input_file and all nodes and insertions that were added
        json_dict = dict()
        with open(summary_file, "a") as file:
            nodes = []
            all_insertions = []
            all_insertions_fractions = []
            all_insertions_sums = []
            for node in sorted(node_insertion_map):
                nodes.append(node)
                insertions = [insertion[0] for insertion in node_insertion_map[node]]
                insertions_str = ",".join(insertions)
                all_insertions.append(insertions_str)
                insertions_fractions = [round(insertion[1], 2) for insertion in node_insertion_map[node]]
                insertions_fractions_str = ",".join([str(x) for x in insertions_fractions])
                all_insertions_fractions.append(insertions_fractions_str)
                all_insertions_sums.append(str(round(sum(insertions_fractions),2)))
            line = f"{input_file}\t{";".join(nodes)}\t{";".join(all_insertions_sums)}\t{";".join(all_insertions)}\t{";".join(all_insertions_fractions)}\n"
            json_dict["input_file"] = input_file
            json_dict["nodes"] = dict()
            for node_index in range(len(nodes)):
                node_dict = dict()
                #node_dict[nodes[node_index]] = {"insertion_sum":all_insertions_sums[node_index],"insertions": all_insertions[node_index],"insertions_fractions":all_insertions_fractions[node_index]}
                json_dict["nodes"][nodes[node_index]] = {"insertion_sum":all_insertions_sums[node_index],"insertions": all_insertions[node_index].split(","),"insertions_fractions":all_insertions_fractions[node_index].split(",")}

            file.write(line)
        json_summary_list.append(json_dict)

    with open(f"{summary_file}.json", "w") as f:
        json.dump(json_summary_list, f, indent=4)

        # sum node values for all input files
    final_node_insertion_map = dict()
    for node_insertion_map in list_of_node_insertion_maps:
        for node in node_insertion_map:
            if node not in final_node_insertion_map:
                final_node_insertion_map[node] = []
                final_node_insertion_map[node] += node_insertion_map[node]
            else:
                # add all mapped indels
                final_node_insertion_map[node] += node_insertion_map[node]

    labeled_tree = label_tree(tree, final_node_insertion_map, insertions_flag, output_file)

    with open(output_file, "w") as file:
        file.write(labeled_tree.write(format=1))


if __name__ == "__main__":
    main()
