#!/usr/bin/env bash
set -euo pipefail

CONFIG="$(dirname "${BASH_SOURCE[0]}")/config.sh"
[[ -f "$CONFIG" ]] || { echo "ERROR: $CONFIG not found. Copy config.example.sh to config.sh and adapt it." >&2; exit 1; }
source "$CONFIG"

bat_list="$REFERENCE_LIST"
outgroup="$OUTGROUP"
query_bat_list="$QUERY_LIST"
sites_per_file=5

while IFS= read -r bat; do
  {
    # Resolve the output directory (expand glob once)
    outdir=$(echo "${bat}"/all_virusregions_"${bat}"_in_"${outgroup}"_vs*)

    # Without this guard the glob above stays literal and the step fails further
    # down with a confusing "No such file or directory" for a path containing "*".
    if [[ ! -d "$outdir" ]]; then
      echo "ERROR: no all_virusregions_${bat}_in_${outgroup}_vs* directory for ${bat}. Did step 5 produce output for ${bat}? Skipping ${bat}..." >&2
      exit 0
    fi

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
    python ${OGRE_DIR}/prepare_customalgo_sites.py \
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

