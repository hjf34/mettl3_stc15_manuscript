#!/usr/bin/env bash

# Exit immediately if a command exits with a non-zero status
set -e

echo "Starting exon position chunking process..."

# Loop through both chrn and chrp files present in the current working directory
for file in apos_exons_chrn_*.txt apos_exons_chrp_*.txt; do
    [ -e "$file" ] || continue

    echo "Processing $file..."

    base="${file%.txt}"
    chunk_num=0
    line_count=0
    chunk_lines=()

    # Read the file line by line safely handling internal whitespaces
    while IFS= read -r line; do
        chunk_lines+=("$line")
        ((line_count++))

        # Once we hit exactly 100 lines, flush the array buffer into a chunk file
        if (( line_count == 100 )); then
            printf "%s\n" "${chunk_lines[@]}" > "${base}_chunk_$(printf "%06d" $chunk_num).txt"
            chunk_lines=()
            line_count=0
            ((chunk_num++))
        fi
    done < "$file"

    # Write final chunk if it has leftover lines
    if (( line_count > 0 )); then
        printf "%s\n" "${chunk_lines[@]}" > "${base}_chunk_$(printf "%06d" $chunk_num).txt"
    fi

    echo "Finished $file → $(($chunk_num + 1)) chunks"
done

echo "All files successfully chunked!"