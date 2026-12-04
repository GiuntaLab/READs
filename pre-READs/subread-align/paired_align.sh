#!/bin/bash

# PAIRED-END
# subread (v2.0.6)
#
# * -T 10: 10 threads.
# * -t 1: genomic DNA alignment mode.
# * --multiMapping: retains multimapping reads.
# * -B 50: reports up to 50 equally best alignments per multimapping read.
# * -i: T2T-CHM13 v2.0 reference genome index.
# * -r and -R: paired-end FASTQ files.
# * -o: output BAM file.

subread-align -T 10 -t 1 --multiMapping -B 50 \
    -i chm13_v2_fullindex \
    -r sample._1.fastq.gz \
    -R sample._2.fastq.gz \
    -o sample.bam