bat_list="vesper_bats.list"
outgroup="HLrhiFer5"

while IFS= read -r bat; do
  {
    mkdir -p "$bat/virus_vs${outgroup}_forward"

    split -l 50 -d -a 3 \
      "${bat}/${bat}_eve_candidates.tsv" \
      "$bat/virus_vs${outgroup}_forward/virusregions_"

    for i in "$bat/virus_vs${outgroup}_forward"/virusregions_*; do
      echo "python /projects/project-aschleiter/src/ogre/find_best_chain_and_indel_coordinates.py -i $i -o ${i}.tsv -c /projects/hillerlab/genome/gbdb-HL/${bat}/lastz/vs_${outgroup}/axtChain/${bat}.${outgroup}.allfilled.chain.gz --outgroup_increase 50"
    done > "$bat/joblist_virus_vs${outgroup}_forward.txt"

    if [[ ! -s "$bat/joblist_virus_vs${outgroup}_forward.txt" ]]; then
      echo "ERROR: empty joblist for $bat — skipping" >&2
      continue
    fi
    sleep 3
    para make "${bat}"_vs"${outgroup}"_forward "$bat/joblist_virus_vs${outgroup}_forward.txt" -q short -numCores 1 -memoryMb 10000
  } &
done < "$bat_list"

wait
