############################################################
# sQTL meta-analysis across cohorts (fixed-effect model)
# Method: inverse-variance weighted meta-analysis (METAL)
############################################################

SCHEME STDERR

############################################################
# Column mapping
# (Ensure identical column names across cohorts)
############################################################

MARKER chr_pos_gene
ALLELE effect_allele other_allele
EFFECT slope
STDERR slope_se
PVALUE pval
WEIGHT N

############################################################
# Input files (harmonized summary statistics)
# Each file must contain:
# chr_pos_gene, ffect_allele other_allele, slope, slope_se, pval_beta
############################################################

PROCESS AFR_Marker.txt
PROCESS EUR_Marker.txt

############################################################
# Output
############################################################

OUTFILE sQTL_META.tbl

############################################################
# Heterogeneity analysis
############################################################

ANALYZE HETEROGENEITY

QUIT
