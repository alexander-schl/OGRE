bat_list="vesper_bats.list"
regions_path="/projects/project-aschleiter/viruses/bats/regions_for_mapping_no_toga2/"

while IFS= read -r bat; do
  {
    mkdir -p "$bat"
    ln -s ${regions_path}${bat}_*.tsv ${bat}/${bat}_eve_candidates.tsv

}; done < $bat_list
