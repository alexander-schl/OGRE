from snakemake.io import directory, expand, touch
import os
import glob

configfile: "config.yaml"

# User-supplied project directory
PROJECT = config.get("project_dir")

BATS = [b.strip() for b in open(config["bat_list"])]
OUTGROUP = config["outgroup"]
REGIONS = config["regions_path"]

#rule all:
#    input:
#        os.path.join(PROJECT, "results/_ALL_DONE")

# rule all:
#     input:
#         #expand(f"{PROJECT}{{bat}}/{{bat}}_eve_candidates.tsv", bat=BATS)
#         expand(f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/virusregions_{{number}}.tsv", bat=BATS)
rule all:
    input:
        expand(f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/.all_done", bat=BATS)




# ---------------------------------
# Rule 1: Link candidate TSV
# ---------------------------------
# rule myrule:
#     input:
#         "/projects/project-aschleiter/viruses/analysis/oged_test/test1",
#     output:
#         expand("{p}/test2", p=PROJECT),
#     shell:
#         "cat {input} > {output}"

rule link_candidate_tsv:
    input:
        f"{REGIONS}{{bat}}_eve_candidates.tsv"
    output:
        f"{PROJECT}{{bat}}/{{bat}}_eve_candidates.tsv"
    shell:
        """
        mkdir -p {PROJECT}{wildcards.bat}
        ln -s {input} {output}
        """


# ---------------------------------
# Rule 2: Split candidate TSV into chunks
# ---------------------------------
# rule split_candidates:
#     input:
#         f"{PROJECT}{{bat}}/{{bat}}_eve_candidates.tsv"
#     output:
#         outdir = directory(f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward")
#     params:
#         size=config["split_size"]
#     shell:
#         """
#         mkdir -p {output.outdir}
#         split -l {params.size} -d -a 3 {input} {output.outdir}/virusregions_
#         """



checkpoint split_candidates:
    input:
        f"{PROJECT}{{bat}}/{{bat}}_eve_candidates.tsv"
    output:
        directory(f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/chunks")
    params:
        size=config["split_size"]
    shell:
        """
        mkdir -p {output}
        split -l {params.size} -d -a 3 {input} {output}/virusregions_
        """


def enumerate_regions(wildcards):
    directory = checkpoints.split_candidates.get(bat=wildcards.bat).output[0]
    return sorted(glob.glob(os.path.join(directory, "virusregions_*")))



# # ---------------------------------
# # Rule 3: Process each chunk with Python script
# # ---------------------------------
rule process_chunk:
    input:
        chunk = f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/virusregions_{{chunk}}"
    output:
        tsv = f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/virusregions_{{chunk}}.tsv"
    params:
        chain=lambda w: (
            os.path.join(config["internal_chain_root"], w.bat, "lastz",
                         f"vs_{OUTGROUP}", "axtChain",
                         f"{w.bat}.{OUTGROUP}.allfilled.chain.gz")
            if config["use_internal_chain"]
            else os.path.join(config["chain_dir"], f"{w.bat}_{OUTGROUP}.chain*")
        )
    log:
        f"{PROJECT}logs/{{bat}}_{{chunk}}.log"
    shell:
        """
        python {config[python_script]} \
            -i {input.chunk} \
            -o {output.tsv} \
            -c {params.chain} \
            > {log} 2>&1
        """





rule all_chunks:
    input:
        lambda w: enumerate_regions(w)


rule mark_done:
    input:
        lambda w: enumerate_regions(w)
    output:
        touch(f"{PROJECT}{{bat}}/virus_vs{OUTGROUP}_forward/.all_done")
    shell:
        "touch {output}"

#
# # ---------------------------------
# # Rule 4: Mark completion per bat
# # ---------------------------------
# rule mark_done:
#     input:
#         # All processed chunks for the bat
#         lambda w: glob(os.path.join(PROJECT, f"{w.bat}/virus_vs{OUTGROUP}_forward/chunks/virusregions_*"))
#     output:
#         os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/processed/_DONE")
#     shell:
#         "touch {output}"
#
# # ---------------------------------
# # Rule all: depends on done markers for all bats
# # ---------------------------------
# rule final_done:
#     input:
#         expand(
#             os.path.join(PROJECT, "{bat}/virus_vs" + OUTGROUP + "_forward/processed/_DONE"),
#             bat=BATS
#         )
#     output:
#         os.path.join(PROJECT, "results/_ALL_DONE")
#     shell:
#         "touch {output}"


