#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J featureCounts
#SBATCH -p CPUFEE04
#SBATCH -N 1
#SBATCH -c 8

set -euo pipefail

THREADS=8

GTF=/path/to/reference/gencode.annotation.gtf
BAM_LIST=/path/to/bam_list.txt

mkdir -p counts

########################################
# Gene-level quantification
########################################

featureCounts \
    -T ${THREADS} \
    -p \
    -B \
    -C \
    -t exon \
    -g gene_id \
    -a ${GTF} \
    -o counts/gene_counts.txt \
    $(cat ${BAM_LIST})

########################################
# Transcript-level quantification
########################################

featureCounts \
    -T ${THREADS} \
    -p \
    -B \
    -C \
    -t exon \
    -g transcript_id \
    -a ${GTF} \
    -o counts/transcript_counts.txt \
    $(cat ${BAM_LIST})

echo "featureCounts finished."
