# OGRE configuration.
# Copy this file to bash_scripts/config.sh and adapt it to your system:
#   cp bash_scripts/config.example.sh bash_scripts/config.sh
# config.sh is sourced by every step script and is not tracked by git.
#
# Path templates may contain the placeholders {species} and {outgroup}.
# {species} is replaced with the reference or query species of the current job,
# {outgroup} with the value of OUTGROUP below.

# Directory containing the OGRE python scripts (derived automatically).
OGRE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Species used as reference (one per line). The order determines the blacklist
# priority in step 7: earlier references "claim" shared EVEs first.
REFERENCE_LIST="${OGRE_DIR}/test_files/vesper_bats.list"
# Ingroup species in which presence/absence of each EVE is determined (one per line). 
# It makes sense to use the same file as in REFERENCE_LIST
QUERY_LIST="${OGRE_DIR}/test_files/vesper_bats.list"
# Name of the designated outgroup species.
OUTGROUP="HLrhiFer5"

# Directory with the EVEs of every reference: ${REGIONS_DIR}{species}_eves.tsv
REGIONS_DIR="${OGRE_DIR}/test_files/"
# Time-scaled species tree (branch lengths in My).
TREE="/projects/project-aschleiter/viruses/bats/tree/tree21fam_vesper_time_scaled.tree"

# Genome assemblies (.2bit) and chromosome sizes of every species incl. the outgroup.
GENOME_2BIT="/beegfs/projects/hillerlab/genome/gbdb-HL/{species}/{species}.2bit"
CHROM_SIZES="/projects/hillerlab/genome/gbdb-HL/{species}/chrom.sizes"

# Alignment chains reference -> outgroup (reference is the target/first genome), used in step 2.
CHAIN_REF_TO_OG="/projects/hillerlab/genome/gbdb-HL/{species}/lastz/vs_{outgroup}/axtChain/{species}.{outgroup}.allfilled.chain.gz"
# Alignment chains outgroup -> ingroup species (outgroup is the target/first genome).
# Used in steps 3, 5 and 7. Steps 5 and 7 must use the same file, because step 7
# looks up the chain IDs chosen in step 5.
CHAIN_OG_TO_SPECIES="/projects/hillerlab/genome/gbdb-HL/{outgroup}/lastz/vs_{species}/axtChain/{outgroup}.{species}.allfilled.chain.gz"

# Bases by which the outgroup locus is widened in step 2; step 7 shifts the flanks back by the same amount.
OUTGROUP_INCREASE=50
# Flank step size (bp) for the flank alignments in step 7.
FLANK_SIZE=50
# Maximum e-value of EVEs mapped onto the tree in step 8.
EVALUE=1e-15

# Fill a path template: fill <template> <species>
fill() {
    local t="${1//\{species\}/$2}"
    echo "${t//\{outgroup\}/$OUTGROUP}"
}
