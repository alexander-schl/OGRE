#!/usr/bin/env bash
set -euo pipefail

bat_list="vesper_bats.list"
outgroup="HLrhiFer5"
query_bat_list="/projects/project-aschleiter/viruses/bats/vesper_bats.list"
sites_per_file=5

while IFS= read -r bat; do
  {
    # Resolve the output directory (expand glob once)
    outdir=$(echo "${bat}"/all_virusregions_"${bat}"_in_"${outgroup}"_vs*)

    # Loop over each inner_bat from query list
    while IFS= read -r inner_bat; do
      {
        outfile="${outdir}/all_virusregions_${bat}_in_${outgroup}_vs${inner_bat}.tsv"

        # Extract header line from the first TSV
        inner_header=$(head -n 1 "${outdir}/virusregions_passed_000_${bat}_in_${outgroup}_vs${inner_bat}.tsv")

        # Write header to the combined file
        echo "$inner_header" > "$outfile"

        # Append all remaining rows (skip headers from each split file)
	for f in "${outdir}"/virusregions_passed_*_"${bat}"_in_"${outgroup}"_vs"${inner_bat}".tsv; do
    		tail -n +2 "$f" >> "$outfile"
	done
      }
    done < "$query_bat_list"

    # Prepare input file for custom algorithm
    python /projects/project-aschleiter/src/ogre/prepare_customalgo_sites.py \
      -p "${outdir}"/all_virusregions_"${bat}"_in_"${outgroup}"_vs\*.tsv \
      -q "$query_bat_list" \
      -o "${bat}/${outgroup}_sites.tsv"

    # Create output directory for split files
    mkdir -p "${bat}/indel_search"

    # Split ${outgroup}_sites.tsv into multiple parts with header retained
    awk -v outdir="${bat}/indel_search" -v outgroup="$outgroup" -v spf="$sites_per_file" '
      NR==1 {header=$0; next}
      {
        file = sprintf("%s/%s_sites_part_%04d.tsv", outdir, outgroup, int((NR-2)/spf));
        if (!(file in files)) {
          print header > file;
          files[file] = 1;
        }
        print >> file;
      }
    ' "${bat}/${outgroup}_sites.tsv"

  } &
done < "$bat_list"

wait

