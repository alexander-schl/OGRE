# OGRE
Orthology-Guided Recognition of EVEs

# Manuscript
OGRE infers presence and phylogenetic origins of endogenous viral elements (Schleiter and Hiller, 2026)

# Installation
Create and activate the conda environment from `ogre.yml` with [mamba](https://mamba.readthedocs.io):

```bash
mamba env create -f ogre.yml
mamba activate ogre
```

Several steps submit their jobs to a Slurm cluster via the `para` wrapper. Install it from
[Parasol_LSF_Slurm](https://github.com/hillerlab/Parasol_LSF_Slurm) and make sure `para` is on your `PATH`.

# Configuration
All machine-specific settings live in one file that the scripts in `bash_scripts/` source:

```bash
cp bash_scripts/config.example.sh bash_scripts/config.sh   # then edit config.sh
```

`config.sh` is not tracked by git. It defines:

| Key | Meaning |
|---|---|
| `REFERENCE_LIST` | Species whose EVEs are investigated, one per line. The order sets the blacklist priority. |
| `QUERY_LIST` | Ingroup species in which EVE presence/absence is determined. |
| `OUTGROUP` | Designated outgroup species. |
| `REGIONS_DIR` | Directory with `{species}_eves.tsv` for every reference. |
| `TREE` | Time-scaled species tree (Newick, branch lengths in My). |
| `GENOME_2BIT`, `CHROM_SIZES` | Path templates for each species' `.2bit` assembly and `chrom.sizes`. |
| `CHAIN_REF_TO_OG` | Path template for the reference → outgroup alignment chains (step 2). |
| `CHAIN_OG_TO_SPECIES` | Path template for the outgroup → ingroup chains (steps 3, 5 and 7; steps 5 and 7 must use the same files). |
| `OUTGROUP_INCREASE`, `FLANK_SIZE`, `EVALUE` | Outgroup window padding, flank step size and e-value cutoff. |

Path templates may contain `{species}` and `{outgroup}`, e.g.
`/genomes/{species}/{species}.2bit` or `/chains/{outgroup}_to_{species}.chain.gz`.

## Test data
`test_files/` contains a test dataset of 27 Vespertilionidae bats with *Rhinolophus ferrumequinum* (`HLrhiFer5`) as outgroup:
the species list (`vesper_bats.list`), the test EVEs of every reference (`{species}_eves.tsv`) and the time-scaled species tree
(`tree21fam_vesper_time_scaled.tree`). `config.example.sh` already points `REFERENCE_LIST`, `QUERY_LIST`, `OUTGROUP`,
`REGIONS_DIR` and `TREE` to these files, so to run the test data you only have to supply the paths to the genome
assemblies and alignment chains of these species:

- `GENOME_2BIT`
- `CHROM_SIZES`
- `CHAIN_REF_TO_OG`
- `CHAIN_OG_TO_SPECIES`

# Running OGRE
Run the step scripts one after another, from step 1 to step 8, all from the same analysis directory and with the `ogre` environment activated:

```bash
bash /path/to/ogre/bash_scripts/step1.sh
bash /path/to/ogre/bash_scripts/step2.sh
# ...
bash /path/to/ogre/bash_scripts/step8.sh
```

Each step uses the output of the previous one, so start a step only after the previous step has finished successfully, including all of its `para` jobs.

# References
- The test tree (`test_files/tree21fam_vesper_time_scaled.tree`) with 27 Vespertilionidae bats and *Rhinolophus ferrumequinum*
  was pruned from the tree published in:

  Morales, A. E., Liang, Y., Thomas, W. R., Leushkin, E. V., Castellanos, F. X., Larkin, D. M., ... & Teeling, E. C. (2026).
  Reference genomes and fossils revise bat family phylogeny and biogeography. *Nature*, 1-12.
  https://www.nature.com/articles/s41586-026-11007-3

