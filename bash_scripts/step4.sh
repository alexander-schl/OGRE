CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"

# Concatenate tsv files that each start with the same header: concat_tsv <output> <files...>
# Keeps the header of the first file once, even if the files contain no hits.
concat_tsv() {
    local out="$1"; shift
    head -n 1 "$1" > "$out"
    for f in "$@"; do
        tail -n +2 "$f"
    done >> "$out"
}

while IFS= read -r bat; do
  {
	fwd_dir="${bat}/virus_vs${outgroup}_forward"
	rev_dir="${bat}/virus_vs${outgroup}_reverse"
	if ! compgen -G "${fwd_dir}/virusregions_*tsv" > /dev/null || ! compgen -G "${rev_dir}/virusregions_*tsv" > /dev/null; then
	    echo "ERROR: no forward or reverse results for $bat — skipping" >&2
	    continue
	fi
	concat_tsv "${fwd_dir}/all_virusregions_forward.tsv" "${fwd_dir}"/virusregions_*tsv
	concat_tsv "${rev_dir}/all_virusregions_reverse.tsv" "${rev_dir}"/virusregions_*tsv
	mkdir -p "${bat}/reciprocal_chain_test"
	python ${OGRE_DIR}/reciprocal_chain_test.py -f "${fwd_dir}/all_virusregions_forward.tsv" -r "${rev_dir}/all_virusregions_reverse.tsv" -oc "${bat}/reciprocal_chain_test/virusregions_passed.tsv" -ow "${bat}/reciprocal_chain_test/virusregions_failed.tsv"
	python ${OGRE_DIR}/transform_find_best_chain_and_indel_coordinates_to_ref_bed.py -i "${bat}/reciprocal_chain_test/virusregions_passed.tsv" -o "${bat}/reciprocal_chain_test/virusregions_passed.bed"
	if [[ ! -s "${bat}/reciprocal_chain_test/virusregions_passed.bed" ]]; then
	    echo "WARNING: no EVEs of $bat passed the reciprocal chain test" >&2
	fi
  }
done < "$bat_list"
