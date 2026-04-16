bat_list="vesper_bats.list"
outgroup="HLrhiFer5"
tree="/projects/project-aschleiter/viruses/bats/tree/tree21fam_vesper_time_scaled.tree"

mkdir tree

python /projects/project-aschleiter/src/ogre/mapping_indels_to_tree_fractions.py -i ./HL*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_numbers_strict.nwk -v --mode strict --evalue 1e-15
python /projects/project-aschleiter/src/ogre/mapping_indels_to_tree_fractions.py -i ./HL*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_numbers_loose.nwk -v --mode loose --evalue 1e-15
python /projects/project-aschleiter/src/ogre/mapping_indels_to_tree_fractions.py -i ./HL*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_insertions_strict.nwk -v --insertions --mode strict --evalue 1e-15
python /projects/project-aschleiter/src/ogre/mapping_indels_to_tree_fractions.py -i ./HL*/\*_evidence.updated.txt -t ${tree} -o tree/mapping_eves_${outgroup}_insertions_loose.nwk -v --insertions --mode loose --evalue 1e-15


