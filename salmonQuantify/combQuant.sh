#!/bin/bash

# To combine Salmon quant.sf into a single file

# Output file
output_file="combined_quant.tsv"

# Write header to the output file
echo -e "Sample_ID\tName\tLength\tEffectiveLength\tTPM\tNumReads" > "$output_file"

# Loop through each directory
for dir in */; do
    # Remove trailing slash from directory name
    sample_id="${dir%/}"

    # Check if quant.sf exists in the directory
    if [ -f "$dir/quant.sf" ]; then
        # Read quant.sf, add Sample_ID as the first column, and append to the output file (excluding the header)
        awk -v sample="$sample_id" 'NR>1 {print sample "\t" $0}' "$dir/quant.sf" >> "$output_file"
    else
        echo "Warning: quant.sf not found in $dir"
    fi
done

echo "Combination complete. Results saved in $output_file"

