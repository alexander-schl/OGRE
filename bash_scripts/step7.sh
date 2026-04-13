bat_list="vesper_bats.list"
outgroup="HLrhiFer5"
query_bat_list="/projects/project-aschleiter/viruses/bats/vesper_bats.list"
flank_size=50
para_q="day"
para_job_suffix="_indel_verification"
para_blacklisting="blacklisting"
tree="/projects/project-aschleiter/viruses/bats/tree/tree21fam_vesper_time_scaled.tree"

while IFS= read -r bat; do
  {
   	for i in ${bat}/indel_search/${outgroup}_sites_part_*tsv; do 
	{
		echo python /projects/project-aschleiter/src/ogre/indel_verification.py -i $i --outgroup ${outgroup} -f ${flank_size} -r ${bat} --blacklist blacklists/${bat}_blacklist.tsv -m ${bat}/${bat}_eve_candidates.tsv --output ${i}.out --tree ${tree}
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

head -n 1 $(ls ${bat}/indel_search/*.tsv.out | head -n 1) > ${bat}/${bat}_evidence.txt
for file in ${bat}/indel_search/*.tsv.out; do tail -n +2 "$file"; done >> ${bat}/${bat}_evidence.txt

python /projects/project-aschleiter/src/ogre/update_evalues.py -i ./${bat}/${bat}_evidence.txt

python /projects/project-aschleiter/src/ogre/blacklist.py -i ${bat}/${bat}_evidence.updated.txt --overlapped ${bat}/indel_search/${outgroup}_sites_part_\\*tsv.out.removed_loci -o blacklists -r ${bat} > ${bat}/joblist_blacklisting_${bat}.txt

}; done < ${bat_list}
