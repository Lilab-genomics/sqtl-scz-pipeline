#!/usr/bin/env Rscript

# =========================
# WGCNA pipeline
# =========================

library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# =========================
# 1. Load expression data
# =========================

setwd("/path/to/wgcna_workdir")

expr <- read.csv("expression_data.csv", header = TRUE, sep = ",")

# Use first column as rownames (gene ID)
rownames(expr) <- expr[, 1]

# Transpose: samples x genes
datExpr0 <- as.data.frame(t(expr[, -1]))

# =========================
# 2. Load trait data
# =========================

traitData <- read.table(
  "trait_info.txt",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  row.names = 1
)

traitData <- as.data.frame(traitData)

# =========================
# 3. Sample clustering (outlier check)
# =========================

sampleTree <- hclust(dist(datExpr0), method = "average")

pdf("01_sample_clustering.pdf", width = 10, height = 6)
plot(sampleTree,
     main = "Sample clustering to detect outliers",
     xlab = "",
     sub = "")
dev.off()

# =========================
# 4. Trait heatmap
# =========================

traitColors <- numbers2colors(traitData, signed = FALSE)

pdf("02_trait_heatmap.pdf", width = 10, height = 6)
plotDendroAndColors(
  sampleTree,
  traitColors,
  groupLabels = names(traitData),
  main = "Sample dendrogram and trait heatmap"
)
dev.off()

save(datExpr0, traitData, file = "WGCNA_input.RData")

# =========================
# 5. Soft threshold selection
# =========================

powers <- c(1:10, seq(12, 20, by = 2))

sft <- pickSoftThreshold(datExpr0, powerVector = powers, verbose = 5)

pdf("03_soft_threshold.pdf", width = 10, height = 5)
par(mfrow = c(1, 2))

plot(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  xlab = "Soft threshold (power)",
  ylab = "Scale-free topology fit (R^2)",
  type = "n"
)
text(
  sft$fitIndices[, 1],
  -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
  labels = powers,
  col = "red"
)
abline(h = 0.85, col = "red")

plot(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  xlab = "Soft threshold (power)",
  ylab = "Mean connectivity",
  type = "n"
)
text(
  sft$fitIndices[, 1],
  sft$fitIndices[, 5],
  labels = powers,
  col = "red"
)

dev.off()

# =========================
# 6. Network construction
# =========================

softPower <- 6

net <- blockwiseModules(
  datExpr0,
  power = softPower,
  TOMType = "unsigned",
  minModuleSize = 50,
  maxBlockSize = 6000,
  deepSplit = 4,
  reassignThreshold = 0,
  mergeCutHeight = 0.20,
  numericLabels = TRUE,
  pamRespectsDendro = FALSE,
  saveTOMs = TRUE,
  saveTOMFileBase = "WGCNA_TOM",
  verbose = 3
)

# Convert labels to colors
moduleColors <- labels2colors(net$colors)
MEs <- net$MEs
geneTree <- net$dendrograms[[1]]

table(moduleColors)

# =========================
# 7. Save network results
# =========================

save(
  MEs,
  moduleColors,
  geneTree,
  file = "WGCNA_network.RData"
)

# =========================
# 8. Module-trait correlation
# =========================

nSamples <- nrow(datExpr0)

MEs0 <- moduleEigengenes(datExpr0, moduleColors)$eigengenes
MEs <- orderMEs(MEs0)

moduleTraitCor <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nSamples)

textMatrix <- paste(
  signif(moduleTraitCor, 2),
  "\n(",
  signif(moduleTraitPvalue, 1),
  ")",
  sep = ""
)

pdf("04_module_trait_heatmap.pdf", width = 10, height = 6)

labeledHeatmap(
  Matrix = moduleTraitCor,
  xLabels = names(traitData),
  yLabels = names(MEs),
  ySymbols = names(MEs),
  colorLabels = FALSE,
  colors = blueWhiteRed(50),
  textMatrix = textMatrix,
  zlim = c(-1, 1),
  main = "Module-trait relationships"
)

dev.off()

# =========================
# 9. Export genes in grey module
# =========================

geneNames <- colnames(datExpr0)

greyGenes <- geneNames[moduleColors == "grey"]

write.table(
  greyGenes,
  file = "grey_module_genes.txt",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)
