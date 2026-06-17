#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J leafcutter_sqtl
#SBATCH -p CPUFEE04
#SBATCH -N 1
#SBATCH -c 8

set -euo pipefail

############################################
# User-defined paths
############################################

LEAFCUTTER_DIR=/path/to/leafcutter_scripts
FASTQTL=/path/to/fastQTL.static

BAM_LIST=/path/to/bam_list.txt
BAM_DIR=/path/to/STAR_output

WORK_DIR=/path/to/leafcutter_sQTL
JUNC_DIR=${WORK_DIR}/01_junc
CLUSTER_DIR=${WORK_DIR}/02_cluster
PHENO_DIR=${WORK_DIR}/03_phenotype
FASTQTL_DIR=${WORK_DIR}/04_fastqtl

COV_FILE=/path/to/covariates.txt

CHR=11
VCF=/path/to/genotypes/chr${CHR}_hg38.sorted.vcf.gz

mkdir -p ${JUNC_DIR} ${CLUSTER_DIR} ${PHENO_DIR} ${FASTQTL_DIR}

JUNC_LIST=${JUNC_DIR}/juncfiles.txt
> ${JUNC_LIST}


############################################
# 1. Convert BAM to junction files
############################################

while read -r sample; do
    BAM=${BAM_DIR}/${sample}Aligned.sortedByCoord.out.bam
    BED=${JUNC_DIR}/${sample}.bed
    JUNC=${JUNC_DIR}/${sample}.junc

    echo "Converting BAM to junction file: ${sample}"

    samtools view ${BAM} | \
        python ${LEAFCUTTER_DIR}/filter_cs.py | \
        perl ${LEAFCUTTER_DIR}/sam2bed.pl --use-RNA-strand - ${BED}

    perl ${LEAFCUTTER_DIR}/bed2junc.pl ${BED} ${JUNC}

    rm -f ${BED}

    echo ${JUNC} >> ${JUNC_LIST}

done < ${BAM_LIST}


############################################
# 2. LeafCutter intron clustering
############################################

cd ${CLUSTER_DIR}

python /path/to/leafcutter_cluster.py \
    -j ${JUNC_LIST} \
    -m 50 \
    -o POP_leafcutter \
    -l 500000


############################################
# 3. Prepare phenotype table for FastQTL
############################################

cd ${WORK_DIR}

python scripts/prepare_phenotype_table.py \
    ${CLUSTER_DIR}/POP_leafcutter_perind.counts.gz \
    -p 50

mv POP_leafcutter_perind.counts.gz.qqnorm_chr*.gz ${PHENO_DIR}/


############################################
# 4. Run FastQTL permutation test
############################################

source $(conda info --base)/etc/profile.d/conda.sh
conda activate fastqtl_env
export LD_LIBRARY_PATH="${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH}"

BED=${PHENO_DIR}/POP_leafcutter_perind.counts.gz.qqnorm_chr${CHR}.gz
OUT=${FASTQTL_DIR}/POP_chr${CHR}_sqtl_permutation.txt

${FASTQTL} \
    --vcf ${VCF} \
    --bed ${BED} \
    --cov ${COV_FILE} \
    --permute 1000 \
    --out ${OUT} \
    --window 1000000 \
    --region ${CHR}:1-250000000

echo "LeafCutter sQTL mapping finished."
