#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J star_align
#SBATCH -p FATFEE02
#SBATCH -N 1
#SBATCH -c 56

set -euo pipefail

SAMPLE_LIST=/path/to/sample_list.txt
DATA_DIR=/path/to/trimmed_fastq
GENOME_DIR=/path/to/STAR_index
OUT_DIR=/path/to/STAR_output

mkdir -p ${OUT_DIR}

while read -r sample; do
    FASTQ_R1=${DATA_DIR}/${sample}_R1.trimmed.fastq.gz
    FASTQ_R2=${DATA_DIR}/${sample}_R2.trimmed.fastq.gz
    PREFIX=${OUT_DIR}/${sample}.

    echo "Processing sample: ${sample}"
    echo "Input R1: ${FASTQ_R1}"
    echo "Input R2: ${FASTQ_R2}"
    echo "Output prefix: ${PREFIX}"

    STAR \
        --runThreadN 56 \
        --genomeDir ${GENOME_DIR} \
        --readFilesIn ${FASTQ_R1} ${FASTQ_R2} \
        --readFilesCommand zcat \
        --outSAMtype BAM SortedByCoordinate \
        --twopassMode Basic \
        --outSAMstrandField intronMotif \
        --outFilterType BySJout \
        --outFilterMultimapNmax 20 \
        --alignSJoverhangMin 8 \
        --alignSJDBoverhangMin 1 \
        --outFilterMismatchNmax 999 \
        --outFilterMismatchNoverLmax 0.04 \
        --alignIntronMin 20 \
        --alignIntronMax 1000000 \
        --alignMatesGapMax 1000000 \
        --outFileNamePrefix ${PREFIX}

done < ${SAMPLE_LIST}
