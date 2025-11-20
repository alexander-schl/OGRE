import os
from snakemake.io import directory, expand
from glob import glob

configfile: "config.yaml"

import os
from glob import glob

configfile: "config.yaml"

# User-supplied project directory
PROJECT = config.get("project_dir", "results")

BATS = [b.strip() for b in open(config["bat_list"])]
OUTGROUP = config["outgroup"]
REGIONS = config["regions_path"]

rule all:
    input:
        os.path.join(PROJECT, "results/_ALL_DONE")


# ---------------------------------
# Rule 1: Link candidate TSV
# ---------------------------------
rule link_candidate_tsv:
    output:
        os.path.join(PROJECT, "{bat}/{bat}_eve_candidates.tsv")
    params:
        src=lambda w: f"{REGIONS}{w.bat}_*.tsv"
    shell:
        """
        mkdir -p {os.path.dirname(output)}
        ln -sf {params.src} {output}
        """

# ---------------------------------
# Rule 2: Split candidate TSV into chunks
# ---------------------------------
rule split_candidates:
    input:
        os.path.join(PROJECT, "{bat}/{bat}_eve_candidates.tsv")
    output:
        directory(os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/chunks"))
    params:
        size=config["split_size"]
    shell:
        """
        mkdir -p {output}
        split -l {params.size} -d -a 3 {input} {output}/virusregions_
        """

# ---------------------------------
# Rule 3: Process each chunk with Python script
# ---------------------------------
rule process_chunk:
    input:
        chunk=os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/chunks/{chunk}")
    output:
        os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/processed/{chunk}.tsv")
    params:
        chain=lambda w: (
            os.path.join(config["internal_chain_root"], w.bat, "lastz",
                         f"vs_{OUTGROUP}", "axtChain", f"{w.bat}.{OUTGROUP}.allfilled.chain.gz")
            if config["use_internal_chain"]
            else os.path.join(config["chain_dir"], f"{w.bat}_{OUTGROUP}.chain*")
        )
    log:
        os.path.join(PROJECT, "logs/{bat}_{chunk}.log")
    threads: 1
    resources:
        mem_mb=10000
    shell:
        """
        mkdir -p {os.path.dirname(output)}
        python {config[python_script]} \
            -i {input.chunk} \
            -o {output} \
            -c {params.chain} \
            > {log} 2>&1
        """

# ---------------------------------
# Rule 4: Mark completion per bat
# ---------------------------------
rule mark_done:
    input:
        # All processed chunks for the bat
        lambda w: glob(os.path.join(PROJECT, f"{w.bat}/virus_vs{OUTGROUP}_forward/chunks/virusregions_*"))
    output:
        os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/processed/_DONE")
    shell:
        "touch {output}"

# ---------------------------------
# Rule all: depends on done markers for all bats
# ---------------------------------
rule final_done:
    input:
        expand(
            os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/processed/_DONE"),
            bat=BATS
        )
    output:
        os.path.join(PROJECT, "results/_ALL_DONE")
    shell:
        "touch {output}"


