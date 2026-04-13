bat_list="vesper_bats.list"
outgroup="HLrhiFer5"

while IFS= read -r bat; do
  {
	cd ${bat}/virus_vs${outgroup}_forward/
	cat virusregions_*tsv > concat.tsv
	header=$(head -1 concat.tsv)
	cat concat.tsv | grep -v "$header" > all_virusregions_forward.tsv
	sed -i "1i $header" all_virusregions_forward.tsv
	cd ../virus_vs${outgroup}_reverse/
	cat virusregions_*tsv > concat.tsv
	cat concat.tsv | grep -v "$header" > all_virusregions_reverse.tsv
	sed -i "1i $header" all_virusregions_reverse.tsv
	cd ..
	mkdir reciprocal_chain_test
	python /projects/project-aschleiter/src/ogre/reciprocal_chain_test.py -f virus_vs${outgroup}_forward/all_virusregions_forward.tsv -r virus_vs${outgroup}_reverse/all_virusregions_reverse.tsv -oc reciprocal_chain_test/virusregions_passed.tsv -ow reciprocal_chain_test/virusregions_failed.tsv
	python /projects/project-aschleiter/src/ogre/transform_find_best_chain_and_indel_coordinates_to_ref_bed.py -i reciprocal_chain_test/virusregions_passed.tsv -o reciprocal_chain_test/virusregions_passed.bed
	cd ..
}
done < "$bat_list"

