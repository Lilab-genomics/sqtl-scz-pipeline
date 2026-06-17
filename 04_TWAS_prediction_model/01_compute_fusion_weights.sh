#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J fusion_weights
#SBATCH -p CPUFEE03
#SBATCH -N 1
#SBATCH -c 8

set -euo pipefail

GCTA="/path/to/gcta_nr_robust"
PLINK="/path/to/plink"
GEMMA="/path/to/gemma"

LDREF="/path/to/LD_reference"
PRE_GEXP="expression_data.txt"
PRE_GENO="chr"

OUT_DIR="./WEIGHTS"
TMP_DIR="/path/to/fusion_twas/tmp"
HSQ_DIR="/path/to/fusion_twas/hsq"

BATCH_START=1
BATCH_END=19596
NR="${BATCH_START}_${BATCH_END}"

mkdir -p "${OUT_DIR}"
mkdir -p "${TMP_DIR}/${NR}"
mkdir -p "${HSQ_DIR}/${NR}"

HSQ_OUT="${HSQ_DIR}/${NR}.hsq"
> "${HSQ_OUT}"

awk -v s="${BATCH_START}" -v e="${BATCH_END}" 'NR > s && NR <= e' "${PRE_GEXP}" | while read -r PARAM; do

    CHR=$(echo "${PARAM}" | awk '{print $3}')
    POS=$(echo "${PARAM}" | awk '{print $4}')
    GNAME=$(echo "${PARAM}" | awk '{print $1}')

    P0_RAW=$(awk -v pos="${POS}" 'BEGIN{print pos - 500000}')
    P0=$(awk -v p="${P0_RAW}" 'BEGIN{if(p < 0) print 0; else print p}')
    P1=$(awk -v pos="${POS}" 'BEGIN{print pos + 500000}')

    OUT="${TMP_DIR}/${NR}/${PRE_GEXP}.${GNAME}"
    FINAL_OUT="${OUT_DIR}/CHR${CHR}.${GNAME}"

    echo "Processing gene: ${GNAME}"
    echo "CHR=${CHR}, START=${P0}, END=${P1}"

    echo "${PARAM}" | tr ' ' '\n' | tail -n +5 | paste "${PRE_GEXP}.ID" - > "${OUT}.pheno"

    "${PLINK}" \
        --bfile "${LDREF}/${PRE_GENO}.${CHR}" \
        --pheno "${OUT}.pheno" \
        --make-bed \
        --out "${OUT}" \
        --keep "${OUT}.pheno" \
        --chr "${CHR}" \
        --from-bp "${P0}" \
        --to-bp "${P1}" \
        --extract "${LDREF}/chr.${CHR}.bim" \
        --allow-no-sex \
        --double-id

    Rscript FUSION.compute_weights.R \
        --bfile "${OUT}" \
        --tmp "${OUT}.all.tmp" \
        --out "${FINAL_OUT}" \
        --verbose 0 \
        --save_hsq \
        --PATH_gcta "${GCTA}" \
        --PATH_plink "${PLINK}" \
        --PATH_gemma "${GEMMA}" \
        --models top1,enet,lasso,blup

    if [ -f "${FINAL_OUT}.hsq" ]; then
        cat "${FINAL_OUT}.hsq" >> "${HSQ_OUT}"
        rm -f "${FINAL_OUT}.hsq"
    fi

    rm -f "${OUT}.tmp."*

done

echo "FUSION weight training finished."
