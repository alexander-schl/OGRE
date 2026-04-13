bat_list="vesper_bats.list"
outgroup="HLrhiFer5"

while IFS= read -r bat; do
  {
    mkdir -p "$bat/virus_vs${outgroup}_forward"
    
    split -l 50 -d -a 3 "${bat}/${bat}_eve_candidates.tsv" "${bat}/virusregions_"
    
    mv "${bat}/virusregions_"* "$bat/virus_vs${outgroup}_forward/"
    
    for i in "$bat/virus_vs${outgroup}_forward"/virusregions_*; do
      echo "python /projects/project-aschleiter/src/ogre/find_best_chain_and_indel_coordinates.py -i $i -o ${i}.tsv -c /projects/project-aschleiter/viruses/bats/chains/bat_to_${outgroup}_chains/${bat}.100k.chain.swapped"
    done > "$bat/joblist_virus_vs${outgroup}_forward.txt"
    
    para make "${bat}"_vs"${outgroup}"_forward "$bat/joblist_virus_vs${outgroup}_forward.txt" -q short -numCores 1 -memoryMb 10000
  } &
done < "$bat_list"

wait

