CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"

while IFS= read -r bat; do
  {
    mkdir -p "$bat/virus_vs${outgroup}_forward"

    split -l 50 -d -a 3 \
      "${bat}/${bat}_eves.tsv" \
      "$bat/virus_vs${outgroup}_forward/virusregions_"

    for i in "$bat/virus_vs${outgroup}_forward"/virusregions_*; do
      echo "python ${OGRE_DIR}/find_best_chain_and_indel_coordinates.py -i $i -o ${i}.tsv -c $(fill "$CHAIN_REF_TO_OG" "$bat") --outgroup_increase ${OUTGROUP_INCREASE}"
    done > "$bat/joblist_virus_vs${outgroup}_forward.txt"

    if [[ ! -s "$bat/joblist_virus_vs${outgroup}_forward.txt" ]]; then
      echo "ERROR: empty joblist for $bat — skipping" >&2
      continue
    fi
    sleep 7 # prevent multiple processes writing simultaneously
    para make "${bat}"_vs"${outgroup}"_forward "$bat/joblist_virus_vs${outgroup}_forward.txt" -q short -numCores 1 -memoryMb 10000
  } &
done < "$bat_list"

wait
