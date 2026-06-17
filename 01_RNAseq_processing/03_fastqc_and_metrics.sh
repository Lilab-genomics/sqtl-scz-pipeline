#!/bin/bash
#
# This script performs three QC steps for aligned RNA-seq data:
#   1. FastQC on raw reads
#   2. Picard CollectAlignmentSummaryMetrics
#   3. RNA-SeQC metrics
#
# Each section can be submitted independently as a separate SLURM job.
#

####################### 1. FastQC on raw reads #######################
#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J fastqc_raw
#SBATCH -p FATFEE02
#SBATCH -N 1
#SBATCH -c 56

set -euo pipefail

SAMPLE_LIST=/path/to/sample_list.txt
DATA_DIR=/path/to/raw_fastq
OUT_DIR=/path/to/fastqc_output

mkdir -p "$OUT_DIR"

while read -r sample; do
    FASTQ_R1="${DATA_DIR}/${sample}_r1_001.fastq.gz"
    FASTQ_R2="${DATA_DIR}/${sample}_r2_001.fastq.gz"

    echo "Processing sample: ${sample}"
    echo "R1: ${FASTQ_R1}"
    echo "R2: ${FASTQ_R2}"

    fastqc \
        -t 56 \
        -o "$OUT_DIR" \
        "$FASTQ_R1" "$FASTQ_R2"

done < "$SAMPLE_LIST"

####################### 2. Picard alignment metrics #######################
#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J picard_metrics
#SBATCH -p CPUFEE04
#SBATCH -N 1
#SBATCH -c 1

set -euo pipefail

BAM_LIST=/path/to/bam_list.txt
INPUT_DIR=/path/to/STAR_output
REFERENCE=/path/to/reference/GRCh38.primary_assembly.genome.fa
OUT_DIR=/path/to/picard_output

mkdir -p "$OUT_DIR"

while read -r sample; do
    INPUT_BAM="${INPUT_DIR}/${sample}Aligned.sortedByCoord.out.bam"
    OUT_FILE="${OUT_DIR}/${sample}_alignment_metrics.txt"

    echo "Processing sample: ${sample}"
    echo "Input BAM: ${INPUT_BAM}"

    picard CollectAlignmentSummaryMetrics \
        I="$INPUT_BAM" \
        O="$OUT_FILE" \
        R="$REFERENCE"

    echo "${sample} finished"

done < "$BAM_LIST"

####################### 3. RNA-SeQC metrics #######################
#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J rnaseqc
#SBATCH -p FATFEE01
#SBATCH -N 1
#SBATCH -c 16

set -euo pipefail

BAM_LIST=/path/to/bam_list.txt
INPUT_DIR=/path/to/STAR_output
GTF=/path/to/reference/unique_exon_ID.gtf
OUT_DIR=/path/to/rnaseqc_output
RNASEQC=/path/to/rnaseqc/rnaseqc.v2.4.2.linux

mkdir -p "$OUT_DIR"

while read -r sample; do
    INPUT_BAM="${INPUT_DIR}/${sample}Aligned.sortedByCoord.out.bam"
    SAMPLE_OUT="${OUT_DIR}/${sample}"

    mkdir -p "$SAMPLE_OUT"

    echo "Processing sample: ${sample}"
    echo "Input BAM: ${INPUT_BAM}"

    "$RNASEQC" \
        "$GTF" \
        "$INPUT_BAM" \
        "$SAMPLE_OUT"

    echo "${sample} finished"

done < "$BAM_LIST"
