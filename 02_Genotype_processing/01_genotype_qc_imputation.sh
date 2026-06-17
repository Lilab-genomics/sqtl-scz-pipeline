#!/bin/bash
#SBATCH --constraint=Vasp
#SBATCH -J genotype_qc_impute
#SBATCH -p CPUFEE04
#SBATCH -N 1
#SBATCH -c 8

set -euo pipefail

PLINK=/path/to/plink
PLINK2=/path/to/plink2
REFERENCE_LEGEND=/path/to/reference/1000GP_Phase3_combined.legend
CHAIN=/path/to/reference/hg19ToHg38.over.chain.gz
REF_FA=/path/to/reference/GRCh38_no_alt.fna
G1000_VCF=/path/to/reference/1000G_merged.norm.vcf.gz

CHR=11

COHORTS=("COHORT1" "COHORT2" "COHORT3")

RAW_BFILES=(
"COHORT1_chr${CHR}"
"COHORT2_chr${CHR}"
"COHORT3_chr${CHR}"
)

mkdir -p genotype_qc
cd genotype_qc


############################################
# 1. Per-cohort initial QC
############################################

for idx in ${!COHORTS[@]}; do
    cohort=${COHORTS[$idx]}
    raw_bfile=${RAW_BFILES[$idx]}

    mkdir -p ${cohort}/01_initial_qc

    $PLINK2 \
        --bfile ../${raw_bfile} \
        --geno 0.1 \
        --maf 0.05 \
        --rm-dup force-first \
        --make-bed \
        --out ${cohort}/01_initial_qc/${cohort}_chr${CHR}_qc
done


############################################
# 2. Standardize genome build / SNP ID / REF ALT
#    If data is already hg38, CrossMap can be skipped.
#    Convert to VCF first, then unify SNP IDs.
############################################

for cohort in ${COHORTS[@]}; do
    mkdir -p ${cohort}/02_standardize

    $PLINK \
        --bfile ${cohort}/01_initial_qc/${cohort}_chr${CHR}_qc \
        --recode vcf-fid \
        --out ${cohort}/02_standardize/${cohort}_chr${CHR}_qc

    bgzip -f ${cohort}/02_standardize/${cohort}_chr${CHR}_qc.vcf
    tabix -f -p vcf ${cohort}/02_standardize/${cohort}_chr${CHR}_qc.vcf.gz

    $PLINK2 \
        --vcf ${cohort}/02_standardize/${cohort}_chr${CHR}_qc.vcf.gz \
        --max-alleles 2 \
        --set-missing-var-ids @:#:\$1:\$2 \
        --new-id-max-allele-len 662 \
        --make-pgen \
        --out ${cohort}/02_standardize/${cohort}_chr${CHR}_std

    $PLINK2 \
        --pfile ${cohort}/02_standardize/${cohort}_chr${CHR}_std \
        --make-bed \
        --out ${cohort}/02_standardize/${cohort}_chr${CHR}_std
done


############################################
# 3. Remove duplicate, low-quality, and ambiguous SNPs
############################################

for cohort in ${COHORTS[@]}; do
    mkdir -p ${cohort}/03_remove_ambiguous

    awk '($5=="A" && $6=="T") || ($5=="T" && $6=="A") || ($5=="C" && $6=="G") || ($5=="G" && $6=="C") {print $2}' \
        ${cohort}/02_standardize/${cohort}_chr${CHR}_std.bim \
        > ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_ambiguous_snps.txt

    $PLINK \
        --bfile ${cohort}/02_standardize/${cohort}_chr${CHR}_std \
        --exclude ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_ambiguous_snps.txt \
        --make-bed \
        --out ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_noamb

    $PLINK \
        --bfile ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_noamb \
        --freq \
        --out ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_noamb
done


############################################
# 4. Prepare 1000G reference
############################################

mkdir -p 1000G

$PLINK2 \
    --vcf ${G1000_VCF} \
    --make-pgen \
    --out 1000G/1000G_merged \
    --max-alleles 2 \
    --new-id-max-allele-len 662 \
    --set-missing-var-ids @:#:\$1:\$2

$PLINK2 \
    --pfile 1000G/1000G_merged \
    --geno 0.1 \
    --maf 0.05 \
    --hwe 1e-6 \
    --make-pgen \
    --out 1000G/1000G_QC


############################################
# 5. PCA with 1000G reference per cohort
############################################

for cohort in ${COHORTS[@]}; do
    mkdir -p ${cohort}/04_ancestry_pca

    $PLINK2 \
        --bfile ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_noamb \
        --make-pgen \
        --out ${cohort}/04_ancestry_pca/${cohort}_forPCA_raw

    $PLINK2 \
        --pfile ${cohort}/04_ancestry_pca/${cohort}_forPCA_raw \
        --geno 0.05 \
        --maf 0.05 \
        --hwe 1e-6 \
        --make-pgen \
        --out ${cohort}/04_ancestry_pca/${cohort}_forPCA_QC

    awk 'NR>1{print $3}' 1000G/1000G_QC.pvar | sort > ${cohort}/04_ancestry_pca/1000G_snps.sorted.txt
    awk 'NR>1{print $3}' ${cohort}/04_ancestry_pca/${cohort}_forPCA_QC.pvar | sort > ${cohort}/04_ancestry_pca/${cohort}_snps.sorted.txt

    comm -12 \
        ${cohort}/04_ancestry_pca/1000G_snps.sorted.txt \
        ${cohort}/04_ancestry_pca/${cohort}_snps.sorted.txt \
        > ${cohort}/04_ancestry_pca/snps_common.txt

    $PLINK2 \
        --pfile 1000G/1000G_QC \
        --extract ${cohort}/04_ancestry_pca/snps_common.txt \
        --make-bed \
        --out ${cohort}/04_ancestry_pca/1000G_common

    $PLINK2 \
        --pfile ${cohort}/04_ancestry_pca/${cohort}_forPCA_QC \
        --extract ${cohort}/04_ancestry_pca/snps_common.txt \
        --make-bed \
        --out ${cohort}/04_ancestry_pca/${cohort}_common

    echo "${cohort}/04_ancestry_pca/${cohort}_common" > ${cohort}/04_ancestry_pca/merge_list_plink1.txt

    $PLINK \
        --bfile ${cohort}/04_ancestry_pca/1000G_common \
        --merge-list ${cohort}/04_ancestry_pca/merge_list_plink1.txt \
        --make-bed \
        --out ${cohort}/04_ancestry_pca/merged_1000G_${cohort}

    $PLINK2 \
        --bfile ${cohort}/04_ancestry_pca/merged_1000G_${cohort} \
        --make-pgen \
        --out ${cohort}/04_ancestry_pca/merged_1000G_${cohort}_pgen

    $PLINK2 \
        --pfile ${cohort}/04_ancestry_pca/merged_1000G_${cohort}_pgen \
        --indep-pairwise 50 5 0.5 \
        --out ${cohort}/04_ancestry_pca/prune

    $PLINK2 \
        --pfile ${cohort}/04_ancestry_pca/merged_1000G_${cohort}_pgen \
        --extract ${cohort}/04_ancestry_pca/prune.prune.in \
        --make-pgen \
        --out ${cohort}/04_ancestry_pca/merged_1000G_${cohort}_forPCA

    $PLINK2 \
        --pfile ${cohort}/04_ancestry_pca/merged_1000G_${cohort}_forPCA \
        --pca 20 \
        --out ${cohort}/04_ancestry_pca/${cohort}_PCA_results

    python ../scripts/pca_ancestry.py \
        --eigenvec ${cohort}/04_ancestry_pca/${cohort}_PCA_results.eigenvec \
        --popfile ../reference/1000G_popinfo.txt \
        --out-prefix ${cohort}/04_ancestry_pca/${cohort}
done


############################################
# 6. Identify samples with same ancestry
#    After manually reviewing PCA plots, generate per-cohort keep files:
#    COHORT1_keep_same_ancestry.txt
#    COHORT2_keep_same_ancestry.txt
#    COHORT3_keep_same_ancestry.txt
############################################

for cohort in ${COHORTS[@]}; do
    mkdir -p ${cohort}/05_same_ancestry

    $PLINK \
        --bfile ${cohort}/03_remove_ambiguous/${cohort}_chr${CHR}_noamb \
        --keep ../${cohort}_keep_same_ancestry.txt \
        --make-bed \
        --out ${cohort}/05_same_ancestry/${cohort}_chr${CHR}_same_ancestry
done


############################################
# 7. Merge cohorts with same ancestry
############################################

mkdir -p 06_merge_same_ancestry

echo "COHORT2/05_same_ancestry/COHORT2_chr${CHR}_same_ancestry" > 06_merge_same_ancestry/merge_list.txt
echo "COHORT3/05_same_ancestry/COHORT3_chr${CHR}_same_ancestry" >> 06_merge_same_ancestry/merge_list.txt

$PLINK \
    --bfile COHORT1/05_same_ancestry/COHORT1_chr${CHR}_same_ancestry \
    --merge-list 06_merge_same_ancestry/merge_list.txt \
    --make-bed \
    --out 06_merge_same_ancestry/merged_same_ancestry_chr${CHR}


############################################
# 8. Post-merge QC
############################################

mkdir -p 07_merged_qc

$PLINK2 \
    --bfile 06_merge_same_ancestry/merged_same_ancestry_chr${CHR} \
    --geno 0.1 \
    --maf 0.05 \
    --rm-dup force-first \
    --make-bed \
    --out 07_merged_qc/merged_same_ancestry_chr${CHR}_qc

$PLINK \
    --bfile 07_merged_qc/merged_same_ancestry_chr${CHR}_qc \
    --freq \
    --out 07_merged_qc/merged_same_ancestry_chr${CHR}_qc


############################################
# 9. Strand check against reference
############################################

mkdir -p 08_strand_check
cd 08_strand_check

ln -sf ../07_merged_qc/merged_same_ancestry_chr${CHR}_qc.bed .
ln -sf ../07_merged_qc/merged_same_ancestry_chr${CHR}_qc.bim .
ln -sf ../07_merged_qc/merged_same_ancestry_chr${CHR}_qc.fam .
ln -sf ../07_merged_qc/merged_same_ancestry_chr${CHR}_qc.frq .

perl ../scripts/HRC-1000G-check-bim.pl \
    -b merged_same_ancestry_chr${CHR}_qc.bim \
    -f merged_same_ancestry_chr${CHR}_qc.frq \
    -r ${REFERENCE_LEGEND} \
    -g \
    -c ${CHR} \
    --1000g

bash Run-plink.sh

cd ..


############################################
# 10. Phasing and imputation (local or Michigan Imputation Server)

eagle \
--vcf input.vcf.gz \
--geneticMapFile genetic_map.txt.gz \
--outPrefix phased \
--numThreads 8

minimac4 \
--refHaps reference.m3vcf.gz \
--haps phased.vcf.gz \
--prefix output \
--cpus 8


############################################
#mkdir -p 09_for_michigan
#
#$PLINK \
#    --bfile 08_strand_check/merged_same_ancestry_chr${CHR}_qc-updated-chr${CHR} \
#    --recode vcf-fid \
#    --out 09_for_michigan/merged_same_ancestry_chr${CHR}_for_MIS
#
#bgzip -f 09_for_michigan/merged_same_ancestry_chr${CHR}_for_MIS.vcf
#tabix -f -p vcf 09_for_michigan/merged_same_ancestry_chr${CHR}_for_MIS.vcf.gz
#
#echo "Upload this file to Michigan Imputation Server:"
#echo "09_for_michigan/merged_same_ancestry_chr${CHR}_for_MIS.vcf.gz"


############################################
# 11. Post-imputation filtering
############################################

mkdir -p 10_post_imputation

INPUT_IMPUTED_VCF=10_post_imputation/chr${CHR}.dose.vcf.gz
FILTERED_VCF=10_post_imputation/chr${CHR}.imputed.R2_MAF.vcf

zcat ${INPUT_IMPUTED_VCF} | \
awk '{
    if($1 ~ /^#/) {
        print;
        next
    }
    split($8, a, ";")
    r2 = 0
    maf = 0
    for (i in a) {
        if (a[i] ~ /^R2=/)  r2  = substr(a[i], 4)
        if (a[i] ~ /^MAF=/) maf = substr(a[i], 5)
    }
    if (r2 >= 0.3 && maf >= 0.05) print
}' > ${FILTERED_VCF}

vcftools \
    --vcf ${FILTERED_VCF} \
    --plink \
    --out 10_post_imputation/chr${CHR}.impute

$PLINK \
    --file 10_post_imputation/chr${CHR}.impute \
    --make-bed \
    --out 10_post_imputation/chr${CHR}.impute

$PLINK \
    --bfile 10_post_imputation/chr${CHR}.impute \
    --freq \
    --out 10_post_imputation/chr${CHR}.impute

$PLINK \
    --bfile 10_post_imputation/chr${CHR}.impute \
    --hwe 0.000001 \
    --maf 0.05 \
    --make-bed \
    --out 10_post_imputation/merged_same_ancestry_chr${CHR}_impute_filter

$PLINK \
    --bfile 10_post_imputation/merged_same_ancestry_chr${CHR}_impute_filter \
    --recode vcf-fid \
    --out 10_post_imputation/merged_same_ancestry_chr${CHR}_final

echo "Genotype QC and imputation filtering finished."
