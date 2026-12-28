#!/bin/bash
# Script: prep_db.sh
# Description: This script merges multiple FASTA files into a single file, processes sequence headers,
#              and creates a BLAST database from the merged sequences. It supports gzipped FASTA files
#              and allows customization of the output database name and temporary directory.
#
# Usage: ./prep_db.sh -n <database_name> -c <contig_name> -t <tmp_dir> <fasta_files>
#
# Options:
#   -n <database_name>: Name of the output BLAST database (required).
#   -c <contig_name>:   Output file to store contig names and their corresponding sequence headers (required).
#   -t <tmp_dir>:      Temporary directory for intermediate files (optional, defaults to ./.tmp).
#   <fasta_files>:     List of input FASTA files (gzipped or uncompressed).
#
# Example:
#   ./prep_db.sh -n my_database -c contig_names.txt -t ./temp file1.fa.gz file2.fasta

set -euo pipefail

while getopts n:c:t: flag; do
    case "$flag" in
        n) database_name=$OPTARG ;;
        c) contig_name=$OPTARG ;;
        t) tmp_root=$OPTARG ;;
        *) exit 2 ;;
    esac
done
shift $((OPTIND - 1))
: "${database_name:?Missing -n}" "${contig_name:?Missing -c}"
if (( $# == 0 )); then echo "Missing FASTA files" >&2; exit 2; fi

dbdir=$(dirname -- "$database_name")
tmp_root=${tmp_root:-$dbdir}
mkdir -p -- "$dbdir" "$tmp_root" "$(dirname -- "$contig_name")"
# Only remove the private directory we created, never the caller's -t directory.
work=$(mktemp -d -- "$tmp_root/probest.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT

for fname in "$@"; do
    name=${fname##*/}
    name=${name%.gz}
    name=${name%.*}
    name=${name//[[:space:]]/_}
    if [[ $fname == *.gz ]]; then
        gzip -dc -- "$fname"
    else
        cat -- "$fname"
    fi | awk -v genome="$name" -v table="$work/contigs.tsv" '
        /^>/ {print genome "\t" substr($1, 2) >> table; print $1; seen=1; next}
        {print}
        END {if (!seen) exit 1}
    ' >> "$work/merged.fa"
done

makeblastdb -in "$work/merged.fa" -out "$database_name" -dbtype nucl > /dev/null
cat "$work/contigs.tsv" >> "$contig_name"
echo "BLAST database created successfully: $database_name"
