# Population Comparative QTL & TWAS Pipeline

Analysis pipelines for cross-population QTL discovery, TWAS prediction model construction, and GWAS signal interpretation. This repository contains scripts for processing RNA-seq data, genotype QC and imputation, sQTL mapping, TWAS weight training, and gene co-expression network analysis (WGCNA).

## Pipeline Overview

```
┌─────────────────────────────────────────────────────────────────┐
│                   01_RNAseq_processing                          │
│  Raw FASTQ → fastp QC → STAR alignment → Quality metrics       │
│  → featureCounts quantification (gene & transcript level)       │
└────────────────────────────┬────────────────────────────────────┘
                             │
┌────────────────────────────▼────────────────────────────────────┐
│                  02_Genotype_processing                         │
│  Per-cohort QC → Standardize SNP IDs → Remove ambiguous SNPs   │
│  → PCA with 1000G reference → Ancestry inference               │
│  → Cohort merge → Post-merge QC → Strand check                 │
│  → Phasing → Imputation → Post-imputation filtering            │
└────────────────────────────┬────────────────────────────────────┘
                             │
┌────────────────────────────▼────────────────────────────────────┐
│                     03_QTL_mapping                              │
│  BAM → LeafCutter junction extraction → Intron clustering      │
│  → Phenotype table preparation → FastQTL permutation test       │
│  → Cross-cohort meta-analysis (METAL)                           │
└────────────────────────────┬────────────────────────────────────┘
                             │
┌────────────────────────────▼────────────────────────────────────┐
│                04_TWAS_prediction_model                         │
│  Expression + Genotype → FUSION weight training                 │
│  (top1, elastic net, LASSO, BLUP) → S-PrediXcan association    │
└────────────────────────────┬────────────────────────────────────┘
                             │
┌────────────────────────────▼────────────────────────────────────┐
│                   05_Network_analysis                           │
│  Expression matrix → WGCNA → Module detection                   │
│  → Module-trait correlation → Gene module export               │
└─────────────────────────────────────────────────────────────────┘
```

## Directory Structure

```
population-compare-pipeline/
├── README.md
├── LICENSE
├── 01_RNAseq_processing/
│   ├── 01_raw_data_qc.sh              # fastp adapter trimming & QC
│   ├── 02_star_align.sh               # STAR two-pass alignment
│   ├── 03_fastqc_and_metrics.sh       # FastQC, Picard, RNA-SeQC
│   └── 04_featurecount_quantification.sh  # Gene/transcript quantification
├── 02_Genotype_processing/
│   ├── 01_genotype_qc_imputation.sh   # Genotype QC, PCA, imputation
│   └── 02_pca_ancestry.py             # KNN-based ancestry inference
├── 03_QTL_mapping/
│   ├── 01_sqtl_mapping.sh             # LeafCutter + FastQTL sQTL mapping
│   └── 02_meta_analysis.sh            # METAL cross-cohort meta-analysis
├── 04_TWAS_prediction_model/
│   ├── 01_compute_fusion_weights.sh   # FUSION TWAS model training
│   └── 02_fusion_association.sh   # FUSION GWAS association
└── 05_Network_analysis/
    └── 01_WGCNA.R                     # WGCNA co-expression network
```

## Dependencies

### RNA-seq processing
- [fastp](https://github.com/OpenGene/fastp) (>= 0.23)
- [STAR](https://github.com/alexdobin/STAR) (>= 2.7)
- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/)
- [Picard Tools](https://broadinstitute.github.io/picard/) (>= 2.27)
- [RNA-SeQC](https://github.com/getzlab/rnaseqc) (>= 2.4)
- [featureCounts](http://subread.sourceforge.net/) (>= 2.0)

### Genotype processing
- [PLINK 1.9](https://www.cog-genomics.org/plink/)
- [PLINK 2.0](https://www.cog-genomics.org/plink/2.0/)
- [Eagle](https://data.broadinstitute.org/alkesgroup/Eagle/) (>= 2.4)
- [Minimac4](https://github.com/statgen/Minimac4)
- [VCFtools](https://vcftools.github.io/)
- Python 3 with: numpy, pandas, matplotlib, scikit-learn

### QTL mapping
- [LeafCutter](https://github.com/davidaknowles/leafcutter)
- [FastQTL](https://github.com/francois-a/fastqtl)
- [METAL](https://genome.sph.umich.edu/wiki/METAL_Documentation)
- [samtools](http://www.htslib.org/) (>= 1.9)

### TWAS / Prediction model
- [FUSION-TWAS](http://gusevlab.org/projects/fusion/)
- [GCTA](https://yanglab.westlake.edu.cn/software/gcta/)
- [GEMMA](https://github.com/genetics-statistics/GEMMA)
- R with FUSION.compute_weights.R and FUSION.assoc_test.R

### Network analysis
- R (>= 3.6) with: [WGCNA](https://cran.r-project.org/web/packages/WGCNA/)

## Usage

Each script is designed to run as a **SLURM** job (though the `#SBATCH` directives can be removed for local execution). All file paths use placeholder `/path/to/` prefixes — users must replace these with actual data locations.

### Step 1: RNA-seq raw data QC
```bash
sbatch 01_RNAseq_processing/01_raw_data_qc.sh
```

### Step 2: STAR alignment
```bash
sbatch 01_RNAseq_processing/02_star_align.sh
```

### Step 3: Post-alignment QC metrics
```bash
sbatch 01_RNAseq_processing/03_fastqc_and_metrics.sh
```

### Step 4: Gene & transcript quantification
```bash
sbatch 01_RNAseq_processing/04_featurecount_quantification.sh
```

### Step 5: Genotype QC, PCA, and imputation
```bash
sbatch 02_Genotype_processing/01_genotype_qc_imputation.sh
```

### Step 6: Ancestry inference
```bash
python 02_Genotype_processing/02_pca_ancestry.py \
    --eigenvec cohort_PCA_results.eigenvec \
    --popfile 1000G_popinfo.txt \
    --out-prefix cohort_ancestry
```

### Step 7: sQTL mapping
```bash
sbatch 03_QTL_mapping/01_sqtl_mapping.sh
```

### Step 8: sQTL cross-cohort meta-analysis
```bash
metal 03_QTL_mapping/02_meta_analysis.sh
```

### Step 9: TWAS weight training
```bash
sbatch 04_TWAS_prediction_model/01_compute_fusion_weights.sh
```

### Step 10: TWAS association testing
```bash
bash 04_TWAS_prediction_model/02_fusion_association.sh
```

### Step 11: WGCNA network analysis
```bash
Rscript 05_Network_analysis/01_WGCNA.R
```

## Study Populations

The pipeline supports multiple cohorts. The example scripts use three placeholder cohort names (`COHORT1`, `COHORT2`, `COHORT3`). Replace these with the actual cohort identifiers used in your study.

## Reference Data

Before running the pipeline, prepare the following reference files:

| Reference | Description |
|-----------|-------------|
| STAR index | Genome index for STAR aligner (e.g., GRCh38) |
| GTF annotation | Gene annotation in GTF format |
| 1000 Genomes VCF | Reference panel for PCA and imputation |
| 1000G population file | TSV with columns IID, POP for ancestry labels |
| LD reference panel | LD reference for TWAS (e.g., 1000G EUR) |
| GWAS summary statistics | For downstream TWAS association testing |
| HRC/1000G legend | For strand check script |

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.
