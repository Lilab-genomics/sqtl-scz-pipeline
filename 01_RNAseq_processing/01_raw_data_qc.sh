#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J fastp_qc
#SBATCH -p FATFEE02
#SBATCH -N 1
#SBATCH -c 16

set -euo pipefail

SAMPLE_LIST=/path/to/sample_list.txt
DATA_DIR=/path/to/raw_fastq
OUT_DIR=/path/to/fastp_output

mkdir -p ${OUT_DIR}

while read -r sample; do
    FASTQ_R1=${DATA_DIR}/${sample}_r1_001.fastq.gz
    FASTQ_R2=${DATA_DIR}/${sample}_r2_001.fastq.gz

    OUT_R1=${OUT_DIR}/${sample}_R1.trimmed.fastq.gz
    OUT_R2=${OUT_DIR}/${sample}_R2.trimmed.fastq.gz

    echo "Processing sample: ${sample}"
    echo "Input R1: ${FASTQ_R1}"
    echo "Input R2: ${FASTQ_R2}"

    fastp \
        -i ${FASTQ_R1} \
        -I ${FASTQ_R2} \
        -o ${OUT_R1} \
        -O ${OUT_R2} \
        --detect_adapter_for_pe \
        --cut_front \
        --cut_tail \
        --cut_window_size 4 \
        --cut_mean_quality 10 \
        --qualified_quality_phred 20 \
        --length_required 75 \
        --thread 16 \
        --html ${OUT_DIR}/${sample}_fastp.html \
        --json ${OUT_DIR}/${sample}_fastp.json

done < ${SAMPLE_LIST}
