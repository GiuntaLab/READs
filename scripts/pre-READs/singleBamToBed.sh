#!/bin/bash

# Batch script to extract mapped read information from a BAM file (single-end)
# Handles soft/hard clipping, insertions, and deletions properly

# Check for input arguments
if [ $# -ne 2 ]; then
  echo "Usage: $0 <input.bam> <output.bed>"
  exit 1
fi

# Input and output file paths
INPUT_BAM=$1
OUTPUT_BED=$2

# Process the BAM file and format the output in BED format
samtools view -F 4 "$INPUT_BAM" | awk '
BEGIN {OFS="\t"} 
{
  # Determine strand
  strand = "+"
  if ($2 % 32 >= 16) {
    strand = "-"
  }

  # Initialize variables
  match_length = 0  # Total matched + deleted bases (genomic span)
  start_pos = $4    # Read alignment start (1-based)

  # Extract CIGAR string
  cigar = $6

  # Process CIGAR string to calculate the actual aligned length
  while (match(cigar, /([0-9]+)([MIDSH])/ , arr)) {
    len = arr[1]
    type = arr[2]

    if (type == "M" || type == "D") {
      match_length += len  # Matches and deletions contribute to genomic span
    }
    
    # Remove the first matched pattern from CIGAR for the next iteration
    cigar = substr(cigar, RLENGTH + 1)
  }

  # Output in BED format: Chromosome, Start (0-based), End, Read Name, Score (0), Strand
  print $3, start_pos - 1, start_pos + match_length - 1, $1, 0, strand
}' > "$OUTPUT_BED"

echo "Processing complete. BED file saved to: $OUTPUT_BED"
