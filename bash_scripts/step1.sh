CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
regions_path="$REGIONS_DIR"

while IFS= read -r bat; do
  {
    mkdir -p "$bat"
    python ${OGRE_DIR}/filter_eve_candidates.py -i ${regions_path}${bat}_eves.tsv -o  ${bat}/${bat}_eves.tsv --evalue ${EVALUE}

}; done < $bat_list
