#!/bin/bash

# Batch script to extract mapped read information from a BAM file

# Check for input arguments
if [ $# -ne 2 ]; then
  echo "Usage: $0 <input.bam> <output.bed>"
  exit 1
fi

# Input and output file paths
INPUT_BAM=$1
OUTPUT_BED=$2

# Process the BAM file and format the output in BED format
samtools view -f 66 "$INPUT_BAM" | \
awk 'BEGIN {OFS="\t"} {
  strand = "+"
  if ($2 % 32 >= 16) {
    strand = "-"
  }
  if ($9 > 0) {
    print $3, $4 - 1, $4 + $9 - 1, $1, 0, strand
  } else {
    print $3, $8 - 1, $8 - $9 - 1, $1, 0, strand
  }
}' > "$OUTPUT_BED"

echo "Processing complete. BED file saved to: $OUTPUT_BED"
