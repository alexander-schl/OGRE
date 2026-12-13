CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"
tree="$TREE"

mkdir -p tree

python ${OGRE_DIR}/mapping_indels_to_tree_fractions.py -i ./\*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_strict.nwk -v --mode strict --evalue ${EVALUE}
python ${OGRE_DIR}/mapping_indels_to_tree_fractions.py -i ./\*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_loose.nwk -v --mode loose --evalue ${EVALUE}


