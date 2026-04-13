bat_list="vesper_bats.list"
outgroup="HLrhiFer5"
queries="Vesper"
query_bat_list="/projects/project-aschleiter/viruses/bats/vesper_bats.list"

while IFS= read -r bat; do
  {
        mkdir "${bat}/all_virusregions_${bat}_in_${outgroup}_vs${queries}"

        split -l 2000 -d -a 3 "${bat}/reciprocal_chain_test/virusregions_passed.bed" "${bat}/reciprocal_chain_test/virusregions_passed_"
     
        while IFS= read -r inner_bat; do
        {
                for passed in "${bat}/reciprocal_chain_test/virusregions_passed_"*; do
                        {
                        base_passed=$(basename "$passed")
                        echo python /projects/project-aschleiter/src/ogre/find_best_chain_and_indel_coordinates.py \
                             -i "$passed" \
                             -o "${bat}/all_virusregions_${bat}_in_${outgroup}_vs${queries}/${base_passed}_${bat}_in_${outgroup}_vs${inner_bat}.tsv" \
                             -c "/projects/project-aschleiter/viruses/bats/chains/${outgroup}_to_bat_chains/${inner_bat}.100k.chain"
                        }
                done
        }
        done < "$query_bat_list" > "${bat}/joblist_allvirusregions_${bat}_${outgroup}_vs${queries}.txt"

        para make allvirusregions_${bat}_${outgroup}_vs${queries} ${bat}/joblist_allvirusregions_${bat}_${outgroup}_vs${queries}.txt -q day -numCores 1 -memoryMb 10000

  } &
done < "$bat_list"

wait

