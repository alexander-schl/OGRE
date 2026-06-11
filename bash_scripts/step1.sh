bat_list="vesper_bats.list"
regions_path="/projects/project-aschleiter/viruses/bats/regions_for_mapping_no_toga2/"

while IFS= read -r bat; do
  {
    mkdir -p "$bat"
    python /projects/project-aschleiter/src/master_scripts/filter_eve_candidates.py -i ${regions_path}${bat}_eve_candidates.tsv -o  ${bat}/${bat}_eve_candidates.tsv

}; done < $bat_list
