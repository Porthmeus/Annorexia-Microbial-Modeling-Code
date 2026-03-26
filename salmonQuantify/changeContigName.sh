#!/bin/bash

# File containing the list of FASTA filenames
file_list="genome_name_list.txt"

# Loop through each file in the list
while IFS= read -r fasta_file; do
    # Extract the base filename without extension
    base_name=$(basename "$fasta_file" .fa)
    
    # Initialize contig counter
    count=1

    # Modify the header lines in the FASTA file
    awk -v prefix="$base_name" -v count="$count" '
        /^>/ {
            print ">" prefix "_" count
            count++
        } 
        !/^>/ {
            print
        }
    ' "$fasta_file" > "${fasta_file}.tmp"

    # Replace the original file with the modified one
    mv "${fasta_file}.tmp" "$fasta_file"

    echo "Updated contig names in $fasta_file"
done < "$file_list"

