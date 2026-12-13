CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"
queries="Vesper"
query_bat_list="$QUERY_LIST"

while IFS= read -r bat; do
  {
        if [[ ! -s "${bat}/reciprocal_chain_test/virusregions_passed.bed" ]]; then
                echo "WARNING: no EVEs of $bat passed the reciprocal chain test — skipping" >&2
                continue
        fi
        mkdir -p "${bat}/all_virusregions_${bat}_in_${outgroup}_vs${queries}"

        split -l 2000 -d -a 3 "${bat}/reciprocal_chain_test/virusregions_passed.bed" "${bat}/reciprocal_chain_test/virusregions_passed_"
     
        while IFS= read -r inner_bat; do
        {
                for passed in "${bat}/reciprocal_chain_test/virusregions_passed_"*; do
                        {
                        base_passed=$(basename "$passed")
                        echo python ${OGRE_DIR}/find_best_chain_and_indel_coordinates.py \
                             -i "$passed" \
                             -o "${bat}/all_virusregions_${bat}_in_${outgroup}_vs${queries}/${base_passed}_${bat}_in_${outgroup}_vs${inner_bat}.tsv" \
                             -c "$(fill "$CHAIN_OG_TO_SPECIES" "$inner_bat")"
                        }
                done
        }
        done < "$query_bat_list" > "${bat}/joblist_allvirusregions_${bat}_${outgroup}_vs${queries}.txt"

        para make allvirusregions_${bat}_${outgroup}_vs${queries} ${bat}/joblist_allvirusregions_${bat}_${outgroup}_vs${queries}.txt -q day -numCores 1 -memoryMb 10000

  } &
done < "$bat_list"

wait

