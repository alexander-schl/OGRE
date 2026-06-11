bat_list="vesper_bats.list"
outgroup="HLrhiFer5"

while IFS= read -r bat; do
  {
    
    for i in "$bat/virus_vs${outgroup}_forward/"*tsv; do
        python /projects/project-aschleiter/src/ogre/transform_find_best_chain_and_indel_coordinates_to_ref_bed.py -i $i -o ${i}.bed;
    done

    mkdir -p "$bat/virus_vs${outgroup}_reverse"
    
    for i in "$bat/virus_vs${outgroup}_forward"/virusregions_*.tsv.bed; do
      echo "python /projects/project-aschleiter/src/ogre/find_best_chain_and_indel_coordinates.py -i $i -o $bat/virus_vs${outgroup}_reverse/${i##*/}.tsv -c /projects/project-aschleiter/viruses/bats/chains/${outgroup}_to_bat_chains/${bat}.100k.chain"
    done > "$bat/joblist_virus_vs${outgroup}_reverse.txt"

    if [[ ! -s "$bat/joblist_virus_vs${outgroup}_reverse.txt" ]]; then
      echo "ERROR: empty joblist for $bat — skipping" >&2
      continue
    fi
    
    para make "${bat}"_vs"${outgroup}"_reverse "$bat/joblist_virus_vs${outgroup}_reverse.txt" -q short -numCores 1 -memoryMb 10000
  } &
done < "$bat_list"

wait

