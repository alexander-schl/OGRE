CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"
query_bat_list="$QUERY_LIST"
flank_size="$FLANK_SIZE"
para_q="day"
para_job_suffix="_indel_verification"
para_blacklisting="blacklisting"
tree="$TREE"

while IFS= read -r bat; do
  {
   	for i in ${bat}/indel_search/${outgroup}_sites_part_*tsv; do 
	{
		echo python ${OGRE_DIR}/indel_verification.py -i $i --outgroup ${outgroup} -f ${flank_size} -r ${bat} --blacklist blacklists/${bat}_blacklist.tsv -m ${bat}/${bat}_eves.tsv --output ${i}.out --tree ${tree} \
			--outgroup_increase ${OUTGROUP_INCREASE} \
			--genome_2bit "'${GENOME_2BIT}'" --chrom_sizes "'${CHROM_SIZES}'" --chain_template "'${CHAIN_OG_TO_SPECIES}'"
	}; done > ${bat}/joblist_indel_verification.txt 

para make ${bat}${para_job_suffix} ${bat}/joblist_indel_verification.txt -q ${para_q} -numCores 1 -memoryMb 10000

para check ${bat}${para_job_suffix}
if [ $? -ne 0 ]; then
    echo "ERROR: ${bat}${para_job_suffix} did not succeed. \"para check\" failed." 
    exit 1
fi
para time ${bat}${para_job_suffix} > ${bat}/${bat}${para_job_suffix}.time
if [ ! -e "${bat}/${bat}${para_job_suffix}.time" ]; then
    echo "ERROR: ${bat}${para_job_suffix}.time did not succeed. Cannot find the \"${bat}/${bat}${para_job_suffix}.time\" file"
    exit 1
fi

# sed ensures newline
head -n 1 $(ls ${bat}/indel_search/*.tsv.out | head -n 1) | sed -e '$a\' > ${bat}/${bat}_evidence.txt
for file in ${bat}/indel_search/*.tsv.out; do tail -n +2 "$file"; done >> ${bat}/${bat}_evidence.txt

python ${OGRE_DIR}/update_evalues.py -i ./${bat}/${bat}_evidence.txt

python ${OGRE_DIR}/blacklist.py -i ${bat}/${bat}_evidence.updated.txt --overlapped ${bat}/indel_search/${outgroup}_sites_part_\\*tsv.out.removed_loci -o blacklists -r ${bat} --verbose

}; done < ${bat_list}
