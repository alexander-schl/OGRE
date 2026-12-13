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

# Running OGRE
Run the step scripts one after another, from step 1 to step 8, all from the same analysis directory and with the `ogre` environment activated:

```bash
bash /path/to/ogre/bash_scripts/step1.sh
bash /path/to/ogre/bash_scripts/step2.sh
# ...
bash /path/to/ogre/bash_scripts/step8.sh
```

Each step uses the output of the previous one, so start a step only after the previous step has finished successfully, including all of its `para` jobs.

