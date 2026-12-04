# Pre-READS
## Preprocessing steps to generate input data for READs

This folder contains the custom scripts used to generate input data for READs package. Index building and read alignment were performed using ***Subread (v2.0.6)***. We have set the parameters to align genomic DNA *(-t 1)* and report multi-mapping reads *(--multiMapping)*, retaining up to 50 equally best alignments per read *(-B 50)*. Custom scripts to align single- and/or paired-end reads are provided within the `subread-align/` folder.

The alignment step requires Subread index files for the T2T-CHM13v2.0 reference genome, which are available on Zenodo (https://doi.org/10.5281/zenodo.24831325).

The READs package requires input files in BED6 format, which can be generated using the two custom scripts provided in the `bam_to_bed/` folder.

### Requisites:
- *awk (v5.0.1)*
- *samtools (v1.3.1)*
- *Subread (v2.0.6)*

> [!NOTE]
> These preprocessing steps will be provided and implemented as a standalone pipeline, independent of the READs package.