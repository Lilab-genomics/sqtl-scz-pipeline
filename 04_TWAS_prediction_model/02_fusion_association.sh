Rscript FUSION.assoc_test.R \
    --sumstats /path/to/GWAS_sumstats.txt \
    --weights ./posfile/chr{i}.pos \
    --weights_dir ./WEIGHTS{i} \
    --ref_ld_chr /path/to/LDREF/1000G.EUR. \
    --chr {i} \
    --GWASN 130644 \
    --coloc_P \
    --out /path/to/output/PGC.SCZ.chr{i}.dat
