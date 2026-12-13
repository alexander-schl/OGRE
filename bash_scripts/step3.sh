CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"

while IFS= read -r bat; do
  {
    
    for i in "$bat/virus_vs${outgroup}_forward/"*tsv; do
        python ${OGRE_DIR}/transform_find_best_chain_and_indel_coordinates_to_ref_bed.py -i $i -o ${i}.bed;
    done

    mkdir -p "$bat/virus_vs${outgroup}_reverse"
    
    for i in "$bat/virus_vs${outgroup}_forward"/virusregions_*.tsv.bed; do
      echo "python ${OGRE_DIR}/find_best_chain_and_indel_coordinates.py -i $i -o $bat/virus_vs${outgroup}_reverse/${i##*/}.tsv -c $(fill "$CHAIN_OG_TO_SPECIES" "$bat")"
    done > "$bat/joblist_virus_vs${outgroup}_reverse.txt"

    if [[ ! -s "$bat/joblist_virus_vs${outgroup}_reverse.txt" ]]; then
      echo "ERROR: empty joblist for $bat — skipping" >&2
      continue
    fi
    sleep 7 # prevent multiple processes writing simultaneously
    para make "${bat}"_vs"${outgroup}"_reverse "$bat/joblist_virus_vs${outgroup}_reverse.txt" -q short -numCores 1 -memoryMb 10000
  } &
done < "$bat_list"

wait

