#!/bin/bash
# Script: probe_check.sh
# Description: This script filters and validates probes based on their mapping characteristics.
#              It checks for mismatches, identity thresholds, and multimapping behavior, and
#              outputs a filtered list of probes. The script is designed to handle large datasets
#              and supports customizable thresholds for filtering.
#
# Usage: ./probe_check.sh -t <true_file> -o <output> -p <path_to_filter_py> -d <contig_table> [OPTIONS] <filter_files>
#
# Required Arguments:
#   -t <true_file>:       File containing true mappings (e.g., BLAST or alignment results).
#   -o <output>:          Output file for filtered probes.
#   -p <path_to_filter_py>: Path to the Python script for final filtering.
#   -d <contig_table>:    File mapping contigs to genome names.
#   <filter_files>:       Files containing false mappings (e.g., BLAST or alignment results for negative controls).
#
# Optional Arguments:
#   -g <algorithm>:     FISH (default) or primer, where paired hits are counted per strand.
#   -r <tmp_dir>:         Temporary directory for intermediate files (default: private temporary directory).
#   -m <max_out>:         Maximum number of probes to output (default: no limit).
#   -e <max_mismatch>:    Maximum allowed mismatches (default: 5).
#   -i <min_ident>:       Minimum identity percentage (default: 90).
#   -a <multimap_max>:    Maximum allowed multimapping occurrences (default: 1).
#   -b <negative_max>:    Maximum allowed occurrences in negative controls (default: 0).
#
# Example:
#   ./probe_check.sh -t true_mappings.txt -o filtered_probes.txt -p filter.py -d contig_table.txt -e 3 -i 95 false_mappings_1.txt false_mappings_2.txt

set -euo pipefail
export LC_ALL=C

max_mismatch=5
min_ident=90
multimap_max=1
negative_max=0
algorithm=FISH
while getopts t:o:p:d:r:m:e:i:a:b:g: flag; do
    case "$flag" in
        g) algorithm=$OPTARG ;;
        t) true_file=$OPTARG ;;
        o) output=$OPTARG ;;
        p) path_to_filter_py=$OPTARG ;;
        d) contig_table=$OPTARG ;;
        r) tmp=$OPTARG ;;
        m) max_out=$OPTARG ;;
        e) max_mismatch=$OPTARG ;;
        i) min_ident=$OPTARG ;;
        a) multimap_max=$OPTARG ;;
        b) negative_max=$OPTARG ;;
        *) exit 2 ;;
    esac
done
shift $((OPTIND - 1))

filter() {
    awk -v mm="$max_mismatch" -v ident="$min_ident" '
        NF < 7 {exit 1}
        $7+0 <= mm+0 && $6+0 >= ident+0 {print $1,$2,$3,$4,$5,$6,$7}
    ' "$1"
}

if [[ -z ${tmp:-} ]]; then
    tmp=$(mktemp -d)
    trap 'rm -rf -- "$tmp"' EXIT
else
    mkdir -p -- "$tmp"
fi

# Count across all negative databases. Exactly the allowed number is valid.
for file in "$@"; do
    filter "$file"
done | cut -d' ' -f1 | sort | uniq -c |
    awk -v limit="$negative_max" '$1 > limit+0 {print $2}' > "$tmp/remove.tmp"

filter "$true_file" | sort -k1,1 > "$tmp/sorted_1.tmp"
cut -d' ' -f1 "$tmp/sorted_1.tmp" | uniq -c |
    awk '{print $2, $1}' > "$tmp/count.tmp"
join "$tmp/sorted_1.tmp" "$tmp/count.tmp" |
    sort -k8,8nr -k1,1 > "$tmp/amount_sorted.tmp"

# A merged primer pair can map once on each strand of a genome.
# Joined columns are contig, genome, query ID, e-value, start, end, identity, mismatches.
sort -k2,2 "$tmp/sorted_1.tmp" > "$tmp/sorted_2.tmp"
sort -k2,2 "$contig_table" > "$tmp/sorted_contig.tmp"
join -1 2 -2 2 "$tmp/sorted_contig.tmp" "$tmp/sorted_2.tmp" |
    awk -v mode="$algorithm" '{print $2, $3, (mode == "primer" && $5+0 > $6+0)}' |
    sort | uniq -c |
    awk -v limit="$multimap_max" '$1 > limit+0 {print $3}' >> "$tmp/remove.tmp"

python "$path_to_filter_py" "$tmp/amount_sorted.tmp" "$tmp/remove.tmp" "$output" "${max_out:-$(wc -l < "$tmp/count.tmp")}"
