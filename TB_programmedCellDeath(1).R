rm(list=ls())
options(stringsAsFactors = F)

# Load count data with genes as rows and samples as columns
exprset <- read.table('GSE107994/GeneCount.txt', sep = '\t', header = T, row.names = 1, check.names = F)

# Load sample metadata containing group information
pdata <- read.table('GSE107994/Group.txt', sep = '\t', header = T, check.names = F)

# Extract the group factor from metadata
group <- pdata$Group

# Load the edgeR package for differential expression analysis
library(edgeR)

# Create a DGEList object containing counts and group information
dge <- DGEList(counts = exprset, group = group)

# Calculate normalization factors for library size
dge <- calcNormFactors(dge)

# Estimate common dispersion across all genes
dge <- estimateCommonDisp(dge)

# Estimate gene-specific (tagwise) dispersions
dge <- estimateTagwiseDisp(dge)

# Perform exact test for differential expression
et <- exactTest(dge)

# Display top differentially expressed genes
topTags(et)

# Extract all genes sorted by significance
order_tags <- topTags(et, n = 100000)
order_tags <- data.frame(order_tags)

# Load gene annotation file mapping gene IDs to symbols
annotion <- read.table('GSE107994/Geneid2Symbol.114.xls', sep = '\t', header = T, check.names = F)

# Prepare results dataframe and merge with annotation
df <- data.frame(order_tags)
df$gene_id <- row.names(df)
df <- merge(df, annotion, by = "gene_id")

# Save differential expression results to file
write.table(df, file = "GSE107994_Result.xls", sep = '\t')

# Create normalized expression matrix (log2-transformed pseudo-counts)
normal_df <- data.frame(log2(dge$pseudo.counts + 1))
normal_df$gene_id <- row.names(normal_df)
normal_df <- merge(normal_df, annotion, by = "gene_id")

# Save normalized expression data to file
write.table(normal_df, file = "GSE107994_Normal.xls", sep = '\t')

# Load ggplot2 for visualization
library(ggplot2)

# Read differential expression results for plotting
data <- read.table('GSE107994_Result.xls', sep = '\t', header = T)

# Rename columns for clarity
colnames(data) <- c("Gene_id", "logFC", "CPM", "P.Value", "FDR", "Symbol", "Type")

# Count significantly up- and down-regulated genes
upregulated <- sum(data$P.Value < 0.05 & data$logFC > 0, na.rm = TRUE)
downregulated <- sum(data$P.Value < 0.05 & data$logFC < -0, na.rm = TRUE)

# Create volcano plot
p <- ggplot(data, aes(logFC, -log10(P.Value))) +
  # Add significance threshold line
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = '#999999') +
  # Add vertical line at logFC = 0
  geom_vline(xintercept = c(0), linetype = 'dashed', color = '#999999') +
  # Add points colored and sized by significance
  geom_point(aes(size = -log10(P.Value), color = -log10(P.Value))) +
  # Define color gradient from blue to red
  scale_color_gradientn(values = seq(0, 1, 0.2), colors = c('#39489f', '#39bbec', '#f9ed36', "#f38466", '#b81f25')) +
  # Set point size range
  scale_size_continuous(range = c(1, 3)) +
  # Use black-and-white theme
  theme_bw() +
  # Remove grid lines
  theme(panel.grid = element_blank())

# Load ggrepel for text labeling
library(ggrepel)

# Add annotation with counts of up/down-regulated genes
p +
  annotate(
    "text", x = -Inf, y = Inf,
    label = paste0("Down: ", downregulated),
    hjust = -0.1, vjust = 1.5,
    size = 4, color = "#39489f"  # Blue for down-regulated
  ) +
  annotate(
    "text", x = Inf, y = Inf,
    label = paste0("Up: ", upregulated),
    hjust = 1.1, vjust = 1.5,
    size = 4, color = "#b81f25"  # Red for up-regulated
  )

# Load oligo and affy packages for microarray data processing
library(oligo)
library(affy)

# List all CEL files in the specified directory
celfile = list.celfiles('GSE19491/', full.name = T)
celfile

# Read CEL files into an ExpressionFeatureSet object
raw.cell = oligo::read.celfiles(celfile)

# Optional: display microarray image (commented out)
#image(raw.cell)

# Create a copy of the raw data
rawData <- raw.cell

# Display first 6 rows and columns of expression data
exprs(rawData)[1:6, 1:6]

# Plot distribution of raw intensities
boxplot(rawData)

# Perform RMA normalization (background correction, normalization, summarization)
normData <- oligo::rma(rawData, background = T, normalize = T)
normData

# Plot distribution of normalized intensities
boxplot(normData)

# Display first few rows of normalized expression data
head(exprs(normData))

# Convert normalized expression matrix to dataframe
data <- data.frame(exprs(normData))

# Load annotation file mapping probe IDs to gene symbols
annotion <- read.table('GPL570-Annotion.txt', sep = '\t', header = T)

# Add probe ID as a column and merge with annotation
data$ID <- row.names(data)
data <- merge(data, annotion, by = "ID")
head(data)

# Load packages for data manipulation
library(dplyr)
library(tidyr)

# Process data to handle multiple gene symbols per probe
processed_data <- data %>%
  # Split multiple gene symbols separated by " /// "
  separate_rows(Symbol, sep = " /// ") %>%
  # Remove empty or missing symbols
  filter(Symbol != "" & !is.na(Symbol)) %>%
  # Group by symbol and calculate mean expression across samples
  group_by(Symbol) %>%
  summarise(across(where(is.numeric), mean, na.rm = TRUE)) %>%
  ungroup()

# View processed data
head(processed_data)

# Convert to final format with gene symbols as row names
final_data <- as.data.frame(processed_data)
rownames(final_data) <- final_data$Symbol
final_data <- final_data[, -1]  # Remove Symbol column (now as row names)

# Check dimensions and preview final data
dim(final_data)
head(final_data)

# Save normalized expression matrix to file
write.table(final_data, 'GSE19491_Normalize.xls', sep = '\t')

# Read normalized expression data
exprset <- read.table('GSE19491_Normalize.xls', sep = '\t', header = T, row.names = 1, check.names = F)

# Read sample group information
pdata <- read.table('GSE19491_Group.txt', sep = '\t', header = T, check.names = F)

# Load limma package for differential expression analysis
library(limma)

# Create design matrix for linear modeling
group <- as.factor(pdata$Group)
design <- model.matrix(~ 0 + group)  
colnames(design) <- levels(group)  

# Fit linear model
fit <- lmFit(exprset, design)

# Create contrast matrix for comparison (TB vs Ctrl)
contrast_matrix <- makeContrasts(TB_vs_Ctrl = TB - Ctrl, levels = design)

# Apply contrasts and perform empirical Bayes moderation
fit2 <- contrasts.fit(fit, contrast_matrix)
fit2 <- eBayes(fit2)

# Extract differential expression results
de_results <- topTable(fit2, coef = "TB_vs_Ctrl", number = Inf, adjust.method = "fdr")

# Save results to file
write.table(de_results, "GSE19491_results.xls", row.names = TRUE, sep = '\t')

# Load ggplot2 for visualization
library(ggplot2)

# Read differential expression results
data <- read.table('GSE19491_results.xls', sep = '\t', header = T)

# Rename columns for clarity
colnames(data) <- c("logFC", "Mean", "t", "P.Value", "FDR", "B")

# Count significantly up- and down-regulated genes 
# (using |logFC| > 1 and P < 0.05 criteria)
upregulated <- sum(data$P.Value < 0.05 & data$logFC > 1, na.rm = TRUE)
downregulated <- sum(data$P.Value < 0.05 & data$logFC < -1, na.rm = TRUE)

# Create volcano plot
p <- ggplot(data, aes(logFC, -log10(P.Value))) +
  # Add significance threshold line (P = 0.05)
  geom_hline(yintercept = -log10(0.05), linetype = 'dashed', color = '#999999') +
  # Add vertical line at logFC = 0
  geom_vline(xintercept = c(0), linetype = 'dashed', color = '#999999') +
  # Add points colored and sized by significance
  geom_point(aes(size = -log10(P.Value), color = -log10(P.Value))) +
  # Define color gradient from blue to red
  scale_color_gradientn(values = seq(0, 1, 0.2), colors = c('#39489f', '#39bbec', '#f9ed36', "#f38466", '#b81f25')) +
  # Set point size range
  scale_size_continuous(range = c(1, 3)) +
  # Use black-and-white theme
  theme_bw() +
  # Remove grid lines
  theme(panel.grid = element_blank())

# Load ggrepel for text labeling
library(ggrepel)

# Add annotation with counts of up/down-regulated genes
p +
  annotate(
    "text", x = -Inf, y = Inf,
    label = paste0("Down: ", downregulated),
    hjust = -0.1, vjust = 1.5,  # Adjust text position
    size = 4, color = "#39489f"  # Blue for down-regulated genes
  ) +
  annotate(
    "text", x = Inf, y = Inf,
    label = paste0("Up: ", upregulated),
    hjust = 1.1, vjust = 1.5,
    size = 4, color = "#b81f25"  # Red for up-regulated genes
  )


library(limma)
# Load count data with genes as rows and samples as columns
exprset <- read.table('GSE19491_Normalized.csv', sep = ',', header = T, row.names = 1, check.names = F)

# Load sample metadata containing group information
pdata <- read.table('GSE19491_Group.txt', sep = '\t', header = T, check.names = F)

# Extract the group factor from metadata
group <- pdata$Group

design_all <- model.matrix(~ Group + 
                             B_cell_naive + B_cell_memory + B_cell_plasma +
                             T_cell_CD8 + T_cell_CD4_naive + T_cell_CD4_memory_resting +
                             T_cell_CD4_memory_activated + T_cell_follicular_helper +
                             T_cell_regulatory_Tregs + T_cell_gamma_delta +
                             NK_cell_resting + NK_cell_activated + Monocyte +
                             Macrophage_M0 + Macrophage_M1 + Macrophage_M2 +
                             Myeloid_dendritic_cell_resting + Myeloid_dendritic_cell_activated +
                             Mast_cell_activated + Mast_cell_resting +
                             Eosinophil + Neutrophil,
                           data = pdata_combined)

# 方法2：显式设置因子水平和对比（推荐）
# 确保Group因子水平正确
pdata_combined$Group <- factor(pdata_combined$Group, levels = c("Ctrl", "TB"))

# 使用0+编码，这样系数名称更清晰
design_all_clean <- model.matrix(~ 0 + Group + 
                                   B_cell_naive + B_cell_memory + B_cell_plasma +
                                   T_cell_CD8 + T_cell_CD4_naive + T_cell_CD4_memory_resting +
                                   T_cell_CD4_memory_activated + T_cell_follicular_helper +
                                   T_cell_regulatory_Tregs + T_cell_gamma_delta +
                                   NK_cell_resting + NK_cell_activated + Monocyte +
                                   Macrophage_M0 + Macrophage_M1 + Macrophage_M2 +
                                   Myeloid_dendritic_cell_resting + Myeloid_dendritic_cell_activated +
                                   Mast_cell_activated + Mast_cell_resting +
                                   Eosinophil + Neutrophil,
                                 data = pdata_combined)

colnames(design_all_clean)[1:2] <- c("Ctrl", "TB")  # 重命名为更清晰的名称

# 使用makeContrasts
contrast_matrix <- makeContrasts(
  TB_vs_Ctrl = TB - Ctrl,
  levels = design_all_clean
)

fit_all_clean <- lmFit(exprset, design_all_clean)
fit_contrasts <- contrasts.fit(fit_all_clean, contrast_matrix)
fit_contrasts <- eBayes(fit_contrasts)
results_all <- topTable(fit_contrasts, coef = "TB_vs_Ctrl", number = Inf, adjust.method = "fdr")

library(limma)
# Load count data with genes as rows and samples as columns
exprset <- read.table('GSE107994_Normalized.csv', sep = ',', header = T, row.names = 1, check.names = F)

# Load sample metadata containing group information
pdata <- read.table('GSE107994_Group.txt', sep = '\t', header = T, check.names = F)

# Extract the group factor from metadata
group <- pdata$Group

design_all <- model.matrix(~ Group + 
                             B_cell_naive + B_cell_memory + B_cell_plasma +
                             T_cell_CD8 + T_cell_CD4_naive + T_cell_CD4_memory_resting +
                             T_cell_CD4_memory_activated + T_cell_follicular_helper +
                             T_cell_regulatory_Tregs + T_cell_gamma_delta +
                             NK_cell_resting + NK_cell_activated + Monocyte +
                             Macrophage_M0 + Macrophage_M1 + Macrophage_M2 +
                             Myeloid_dendritic_cell_resting + Myeloid_dendritic_cell_activated +
                             Mast_cell_activated + Mast_cell_resting +
                             Eosinophil + Neutrophil,
                           data = pdata_combined)

# 方法2：显式设置因子水平和对比（推荐）
# 确保Group因子水平正确
pdata_combined$Group <- factor(pdata_combined$Group, levels = c("Ctrl", "TB"))

# 使用0+编码，这样系数名称更清晰
design_all_clean <- model.matrix(~ 0 + Group + 
                                   B_cell_naive + B_cell_memory + B_cell_plasma +
                                   T_cell_CD8 + T_cell_CD4_naive + T_cell_CD4_memory_resting +
                                   T_cell_CD4_memory_activated + T_cell_follicular_helper +
                                   T_cell_regulatory_Tregs + T_cell_gamma_delta +
                                   NK_cell_resting + NK_cell_activated + Monocyte +
                                   Macrophage_M0 + Macrophage_M1 + Macrophage_M2 +
                                   Myeloid_dendritic_cell_resting + Myeloid_dendritic_cell_activated +
                                   Mast_cell_activated + Mast_cell_resting +
                                   Eosinophil + Neutrophil,
                                 data = pdata_combined)

colnames(design_all_clean)[1:2] <- c("Ctrl", "TB")  # 重命名为更清晰的名称

# 使用makeContrasts
contrast_matrix <- makeContrasts(
  TB_vs_Ctrl = TB - Ctrl,
  levels = design_all_clean
)

fit_all_clean <- lmFit(exprset, design_all_clean)
fit_contrasts <- contrasts.fit(fit_all_clean, contrast_matrix)
fit_contrasts <- eBayes(fit_contrasts)
results_all <- topTable(fit_contrasts, coef = "TB_vs_Ctrl", number = Inf, adjust.method = "fdr")


# Load gene expression matrix from file
# Data contains samples in columns and genes in rows
expr <- read.table('C:/Myproject/20221105_TB_CellDeath/GSE19491_ATBvsCon_Immune.txt',
                   sep = '\t', header = T, row.names = 1, check.names = F)

# Load GSVA and GSEABase packages for gene set variation analysis
library(GSVA)
library(GSEABase)

# Read gene set file (mmc3.csv) containing gene symbols and their corresponding pathway names
# Only read first two columns: gene symbols and pathway names
gene_set <- read.csv("mmc3.csv")[, 1:2]
head(gene_set)

# Convert gene set data into a list format required by GSVA
# Split gene symbols by their pathway names
# as.matrix(gene_set)[,1] extracts gene symbols (first column)
# gene_set[,2] extracts pathway names (second column)
list <- split(as.matrix(gene_set)[,1], gene_set[,2])

# Perform single sample GSEA (ssGSEA) analysis
# Parameters:
# - as.matrix(expr): Convert expression matrix to matrix format
# - list: Gene sets list
# - method='ssgsea': Use ssGSEA method
# - kcdf='Gaussian': Use Gaussian kernel for continuous expression data (microarray)
# - abs.ranking=TRUE: Use absolute values for ranking
ssgsea <- gsva(as.matrix(expr), list, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

# Save ssGSEA results to CSV file
write.csv(ssgsea, 'C:/Myproject/20221105_TB_CellDeath/GSE19491_ATBvsCon_ssGSEA_result.csv')

# Load pre-defined gene set from GMT file format (Gene Matrix Transposed)
keggSet <- getGmt("C:/Myproject/20221105_TB_CellDeath/Celldeath_genes.gmt")

# Perform GSVA analysis using standard GSVA method
# Parameters:
# - expr=as.matrix(expr): Expression data as matrix
# - gset.idx.list=keggSet: Gene sets from GMT file
# - kcdf="Poisson": Use Poisson distribution for count data (if using read counts)
# - parallel.sz=8: Use 8 cores for parallel computation
keggEs <- gsva(expr=as.matrix(expr), gset.idx.list=keggSet, kcdf="Poisson", parallel.sz=8)

# Save GSVA results to CSV file
write.csv(keggEs, 'C:/Myproject/20221105_TB_CellDeath/GSE19491_ATBvsCon_GSVA_result.csv')

# ============================================================================
# Repeat the same analysis for the second dataset (GSE107994)
# ============================================================================

# Load expression data for second dataset (RNA-seq normalized counts)
expr <- read.table('C:/Myproject/20221105_TB_CellDeath/GSE107994_ATBvsCon_nomolization.txt',
                   sep = '\t', header = T, row.names = 1, check.names = F)

# Load required packages (already loaded above, but shown for completeness)
library(GSVA)
library(GSEABase)

# Read the same gene set file
gene_set <- read.csv("mmc3.csv")[, 1:2]
head(gene_set)

# Convert to list format
list <- split(as.matrix(gene_set)[,1], gene_set[,2])

# Perform ssGSEA analysis on second dataset
# Note: Using Gaussian kernel which is appropriate for normalized continuous data
ssgsea <- gsva(as.matrix(expr), list, method='ssgsea', kcdf='Gaussian', abs.ranking=TRUE)

# Save ssGSEA results for second dataset
write.csv(ssgsea, 'C:/Myproject/20221105_TB_CellDeath/GSE107994_ATBvsCon_ssGSEA_result.csv')

# Load the same GMT file for cell death genes
keggSet <- getGmt("C:/Myproject/20221105_TB_CellDeath/Celldeath_genes.gmt")

# Perform GSVA analysis on second dataset
# Note: Using Poisson distribution which is appropriate for count data
# If data is normalized (e.g., TPM, FPKM), consider using 'Gaussian' instead
keggEs <- gsva(expr=as.matrix(expr), gset.idx.list=keggSet, kcdf="Poisson", parallel.sz=8)

# Save GSVA results for second dataset
write.csv(keggEs, 'C:/Myproject/20221105_TB_CellDeath/GSE107994_ATBvsCon_GSVA_result.csv')

# Load expression matrix for WGCNA analysis
exprset <- read.table('GSE107994_WGCNA.txt', sep = '\t', header = T, row.names = 1, check.names = F)

# Load phenotype/group data for sample information
pdata <- read.table('GSE107994_WGCNA_Group.txt', sep = '\t', header = T, row.names = 1, check.names = F)

# Load required packages for WGCNA and visualization
library(WGCNA)       # Weighted Gene Co-expression Network Analysis
library(tidyverse)   # Data manipulation and visualization
library(corrplot)    # Correlation visualization
library(pheatmap)    # Heatmap plotting

# Enable multi-threading for faster computation (if supported by system)
enableWGCNAThreads()

# Set global option to prevent strings from being converted to factors
options(stringsAsFactors = FALSE)

# ============================================================================
# 1. Data Preparation and Preprocessing
# ============================================================================

# Check dimensions of input data
print(paste("Expression matrix dimensions:", paste(dim(exprset), collapse = " x ")))
print(paste("Group information dimensions:", paste(dim(pdata), collapse = " x ")))

# Transpose expression matrix for WGCNA (genes in columns, samples in rows)
datExpr <- t(exprset)
print(paste("Transposed expression matrix dimensions:", paste(dim(datExpr), collapse = " x ")))

# Check for missing values and poor quality genes/samples
gsg <- goodSamplesGenes(datExpr, verbose = 3)

# Remove low-quality genes and samples if necessary
if (!gsg$allOK) {
  # Remove genes with too many missing values or low expression
  if (sum(!gsg$goodGenes) > 0) {
    print(paste("Removing", sum(!gsg$goodGenes), "low-quality genes"))
    datExpr <- datExpr[, gsg$goodGenes]
  }
  # Remove samples with too many missing values
  if (sum(!gsg$goodSamples) > 0) {
    print(paste("Removing", sum(!gsg$goodSamples), "low-quality samples"))
    datExpr <- datExpr[gsg$goodSamples, ]
  }
}

# ============================================================================
# 2. Sample Clustering to Detect Outliers
# ============================================================================

# Perform hierarchical clustering of samples
sampleTree <- hclust(dist(datExpr), method = "average")

# Plot sample clustering dendrogram to identify outliers
pdf("WGCNA_sample_clustering.pdf", width = 12, height = 8)
par(cex = 0.6)
par(mar = c(0, 4, 2, 0))
plot(sampleTree, main = "Sample clustering to detect outliers", 
     sub = "", xlab = "", cex.lab = 1.5, cex.axis = 1.5, cex.main = 2)
dev.off()

# ============================================================================
# 3. Soft Threshold Power Selection
# ============================================================================

# Define a range of soft threshold powers to test
powers <- c(c(1:10), seq(from = 12, to = 30, by = 2))

# Analyze network topology to select appropriate soft threshold power
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

# Plot soft threshold selection analysis
pdf("WGCNA_soft_threshold_selection.pdf", width = 10, height = 6)
par(mfrow = c(1, 2))
cex1 <- 0.9

# Plot scale-free topology fit index vs. soft threshold power
plot(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     xlab = "Soft Threshold (power)", ylab = "Scale Free Topology Model Fit, signed R^2",
     type = "n", main = paste("Scale independence"))
text(sft$fitIndices[,1], -sign(sft$fitIndices[,3]) * sft$fitIndices[,2],
     labels = powers, cex = cex1, col = "red")
# Add reference line at R^2 = 0.9 (commonly used threshold)
abline(h = 0.90, col = "red")

# Plot mean connectivity vs. soft threshold power
plot(sft$fitIndices[,1], sft$fitIndices[,5],
     xlab = "Soft Threshold (power)", ylab = "Mean Connectivity",
     type = "n", main = paste("Mean connectivity"))
text(sft$fitIndices[,1], sft$fitIndices[,5], labels = powers, cex = cex1, col = "red")

dev.off()

# Determine optimal soft threshold power
# Usually choose the lowest power where R^2 > 0.9
softPower <- sft$powerEstimate
if (is.na(softPower)) {
  softPower <- 6  # Default to 6 if no automatic selection
}
print(paste("Selected soft threshold power:", softPower))

# ============================================================================
# 4. Co-expression Network Construction and Module Identification
# ============================================================================

# Construct co-expression network and identify gene modules
net <- blockwiseModules(
  datExpr,
  power = softPower,
  TOMType = "unsigned",  # Use unsigned topological overlap matrix
  minModuleSize = 30,           # Minimum number of genes per module
  deepSplit = 2,                # Module detection sensitivity (0-4)
  pamRespectsDendro = FALSE,    # Whether to respect dendrogram in PAM stage
  mergeCutHeight = 0.25,        # Threshold for merging similar modules
  numericLabels = TRUE,         # Use numeric module labels initially
  saveTOMs = TRUE,              # Save topological overlap matrix
  saveTOMFileBase = "WGCNATOM", # Base name for TOM files
  verbose = 3                   # Verbosity level
)

# Convert numeric module labels to colors for visualization
moduleColors <- labels2colors(net$colors)

# ============================================================================
# 5. Module Visualization
# ============================================================================

# Plot module dendrogram with color annotations
pdf("WGCNA_module_dendrogram.pdf", width = 12, height = 9)
plotDendroAndColors(
  net$dendrograms[[1]], 
  moduleColors[net$blockGenes[[1]]],
  "Module colors",
  dendroLabels = FALSE, 
  hang = 0.03,
  addGuide = TRUE, 
  guideHang = 0.05
)
dev.off()

# Extract module eigengenes (first principal components of each module)
MEs <- net$MEs
MEs <- orderMEs(MEs)  # Order modules by hierarchical clustering

# ============================================================================
# 6. Module-Trait Association Analysis
# ============================================================================

# Prepare phenotype data for correlation analysis
# Convert categorical Group variable to binary indicators
pdata$TB <- ifelse(pdata$Group == "TB", 1, 0)
pdata$Ctrl <- ifelse(pdata$Group == "Ctrl", 1, 0)

# Select numeric phenotype variables for correlation analysis
traits <- pdata %>% 
  select(where(is.numeric))  # Select all numeric columns

# Calculate module-trait correlations
moduleTraitCor <- cor(MEs, traits, use = "p")  # Pearson correlation
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# Visualize module-trait relationships
pdf("WGCNA_module_trait_relationships.pdf", width = 8, height = 6)

# Create text matrix with correlation coefficients and p-values
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(",
                    signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

# Create labeled heatmap of module-trait correlations
par(mar = c(6, 8.5, 3, 3))
labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traits),
               yLabels = names(MEs),
               ySymbols = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),  # Color gradient
               textMatrix = textMatrix,    # Overlay text
               setStdMargins = FALSE,
               cex.text = 0.5,
               zlim = c(-1, 1),
               main = paste("Module-trait relationships"))

dev.off()

# ============================================================================
# 7. Gene Significance (GS) and Module Membership (MM) Analysis
# ============================================================================

# Select phenotype of interest (using first trait column as example)
trait <- traits[,1]
traitName <- colnames(traits)[1]

# Calculate gene significance (correlation with phenotype)
GS <- as.numeric(cor(datExpr, trait, use = "p"))
GeneSignificance <- abs(GS)

# Calculate module membership (correlation with module eigengene)
modNames <- substring(names(MEs), 3)  # Remove "ME" prefix
geneModuleMembership <- as.data.frame(cor(datExpr, MEs, use = "p"))
MMPvalue <- as.data.frame(corPvalueStudent(as.matrix(geneModuleMembership), nrow(datExpr)))

# Rename columns for clarity
names(geneModuleMembership) <- paste("MM", modNames, sep = "")
names(MMPvalue) <- paste("p.MM", modNames, sep = "")

# Create comprehensive gene information data frame
geneInfo <- data.frame(
  Gene = colnames(datExpr),
  Module = moduleColors,
  GeneSignificance = GS,
  stringsAsFactors = FALSE
)

# Add module membership information for each module
for (mod in modNames) {
  geneInfo[[paste0("MM.", mod)]] <- geneModuleMembership[[paste0("MM", mod)]]
  geneInfo[[paste0("p.MM.", mod)]] <- MMPvalue[[paste0("p.MM", mod)]]
}

# Sort genes by absolute gene significance
geneInfo <- geneInfo[order(-abs(geneInfo$GeneSignificance)), ]

# ============================================================================
# 8. Save Results
# ============================================================================

# Create module summary information
moduleInfo <- data.frame(
  Module = unique(moduleColors),
  Size = as.numeric(table(moduleColors)),  # Number of genes in each module
  stringsAsFactors = FALSE
)

# Save all results to files
write.csv(geneInfo, "WGCNA_gene_info.csv", row.names = FALSE)
write.csv(moduleInfo, "WGCNA_module_info.csv", row.names = FALSE)
write.csv(moduleTraitCor, "WGCNA_module_trait_correlation.csv")
write.csv(moduleTraitPvalue, "WGCNA_module_trait_pvalue.csv")

# ============================================================================
# 9. Visualization of Key Modules
# ============================================================================

# Define thresholds for identifying significant modules
corThreshold <- 0.5   # Minimum absolute correlation coefficient
pvalThreshold <- 0.05 # Maximum p-value

# Identify modules significantly associated with traits
significantModules <- which(apply(moduleTraitPvalue < pvalThreshold & 
                                    abs(moduleTraitCor) > corThreshold, 1, any))

# Process and visualize significant modules
if (length(significantModules) > 0) {
  for (i in significantModules) {
    module <- modNames[i]
    moduleColor <- moduleColors[net$colors == as.numeric(module)]
    
    # Extract genes in the module
    moduleGenes <- colnames(datExpr)[moduleColors == moduleColor]
    
    # Save module gene list
    write.table(moduleGenes, 
                paste0("module_", moduleColor, "_genes.txt"),
                row.names = FALSE, col.names = FALSE, quote = FALSE)
    
    # Plot module membership distribution
    pdf(paste0("module_", moduleColor, "_connectivity.pdf"), width = 8, height = 6)
    verboseBarplot(geneModuleMembership[[paste0("MM", module)]],
                   moduleColors,
                   main = paste("Module membership in", moduleColor, "module"),
                   xlab = "", ylab = "Module Membership")
    dev.off()
  }
}

# ============================================================================
# 10. Export Network for Cytoscape Visualization
# ============================================================================

# Export most significant module for network visualization in Cytoscape
if (length(significantModules) > 0) {
  module <- modNames[significantModules[1]]
  moduleColor <- labels2colors(as.numeric(module))
  
  # Extract genes in the selected module
  probes <- colnames(datExpr)
  inModule <- (moduleColors == moduleColor)
  modProbes <- probes[inModule]
  
  # Extract topological overlap matrix for the module
  # Note: TOM should be loaded from saved file if using blockwiseModules
  # load("WGCNATOM-block.1.RData") # Load saved TOM if needed
  # modTOM <- TOM[inModule, inModule]
  # dimnames(modTOM) <- list(modProbes, modProbes)
  
  # Export network to Cytoscape format
  # Note: This requires TOM to be available in the environment
  # cyt <- exportNetworkToCytoscape(
  #   modTOM,
  #   edgeFile = paste("CytoscapeInput-edges-", moduleColor, ".txt", sep = ""),
  #   nodeFile = paste("CytoscapeInput-nodes-", moduleColor, ".txt", sep = ""),
  #   weighted = TRUE,
  #   threshold = 0.02,
  #   nodeNames = modProbes,
  #   nodeAttr = moduleColors[inModule]
  # )
}

# ============================================================================
# 11. Enhanced Heatmap Visualization using pheatmap
# ============================================================================

# Load additional packages for enhanced visualization
library(pheatmap)
library(RColorBrewer)
library(viridis)

# Prepare heatmap data using module-trait correlations
heatmap_data <- moduleTraitCor

# Create mapping between ME numbers and module colors
module_color_mapping <- data.frame(
  ME_number = paste0("ME", 1:length(unique(moduleColors))),
  Module_color = unique(moduleColors)
)

print("Module color mapping:")
print(module_color_mapping)

# Create named vector for ME number to color mapping
me_to_color <- setNames(module_color_mapping$Module_color, module_color_mapping$ME_number)

# Replace ME numbers with module colors in heatmap row names
if (all(rownames(heatmap_data) %in% names(me_to_color))) {
  rownames(heatmap_data) <- me_to_color[rownames(heatmap_data)]
  rownames(moduleTraitPvalue) <- me_to_color[rownames(moduleTraitPvalue)]
} else {
  warning("Some ME numbers not found in mapping table")
  # Apply mapping only to matching rows
  matching_rows <- rownames(heatmap_data) %in% names(me_to_color)
  rownames(heatmap_data)[matching_rows] <- me_to_color[rownames(heatmap_data)[matching_rows]]
  rownames(moduleTraitPvalue)[matching_rows] <- me_to_color[rownames(moduleTraitPvalue)[matching_rows]]
}

# Create annotation matrix for significance stars
annotation_matrix <- matrix("", nrow = nrow(heatmap_data), ncol = 3)
rownames(annotation_matrix) <- rownames(heatmap_data)
colnames(annotation_matrix) <- colnames(heatmap_data)

# Add significance stars based on p-values
for (i in 1:nrow(heatmap_data)) {
  pval <- moduleTraitPvalue[i, 1]
  if (pval < 0.001) {
    annotation_matrix[i, 1] <- "***"
  } else if (pval < 0.01) {
    annotation_matrix[i, 1] <- "**"
  } else if (pval < 0.05) {
    annotation_matrix[i, 1] <- "*"
  }
}

# Create enhanced heatmap using pheatmap
pdf("WGCNA_module_COPD_correlation_heatmap.pdf", width = 6, height = 8)

pheatmap(heatmap_data,
         color = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100), # Blue-white-red color palette
         breaks = seq(-1, 1, length.out = 101), # Color scale from -1 to 1
         cluster_rows = TRUE,    # Cluster modules
         cluster_cols = FALSE,   # Do not cluster traits
         display_numbers = annotation_matrix, # Show significance stars
         number_color = "white", # White text for better contrast
         number_format = "%.2f", # Format numbers to 2 decimal places
         fontsize_number = 9,    # Font size for numbers
         fontsize_row = 10,      # Font size for row labels
         fontsize_col = 11,      # Font size for column labels
         angle_col = 45,         # Rotate column labels 45 degrees
         main = "Module-Trait Correlation: COPD Status",
         border_color = NA,      # No cell borders
         cellwidth = 45,         # Cell width in points
         cellheight = 16,        # Cell height in points
         legend = TRUE,          # Show color legend
         show_rownames = TRUE,   # Show row names (module colors)
         gaps_col = NULL,        # No gaps between columns
         treeheight_row = 30,    # Height of row dendrogram
         treeheight_col = 0)     # No column dendrogram

dev.off()

# Load required packages for functional enrichment analysis
library(clusterProfiler)  # For GO and KEGG enrichment analysis
library(org.Hs.eg.db)     # Human genome annotation database
library(ggplot2)          # For data visualization
library(dplyr)            # For data manipulation
library(writexl)          # For exporting results to Excel format

# ============================================================================
# 1. Data Loading
# ============================================================================

# Read hub gene information from WGCNA analysis
# Expected columns: Gene (gene symbols), Module, GeneSignificance, etc.
data <- read.table("WGCNA_Hubgene_info.csv", header = TRUE, sep = ",")
head(data)  # Display first few rows to verify data structure

# ============================================================================
# 2. Gene Selection and ID Conversion
# ============================================================================

# Extract all differential/hub genes (without distinguishing up/down regulation)
deg_genes <- data$Gene
deg_genes <- na.omit(deg_genes)  # Remove any NA values

# Convert gene symbols to Entrez IDs (required for enrichment analysis)
# bitr: Bio-convertor for ID conversion
deg_entrez <- bitr(deg_genes, 
                   fromType = "SYMBOL",       # Input ID type: gene symbols
                   toType = "ENTREZID",       # Output ID type: Entrez IDs
                   OrgDb = org.Hs.eg.db)      # Human organism database

# ============================================================================
# 3. GO (Gene Ontology) Enrichment Analysis
# ============================================================================

# Biological Process (BP) enrichment analysis
ego_bp <- enrichGO(gene          = deg_entrez$ENTREZID,  # Input gene list (Entrez IDs)
                   OrgDb         = org.Hs.eg.db,         # Human annotation database
                   keyType       = 'ENTREZID',           # Input gene ID type
                   ont           = "BP",                 # GO ontology: Biological Process
                   pAdjustMethod = "BH",                 # Multiple testing correction: Benjamini-Hochberg
                   pvalueCutoff  = 0.05,                 # Significance threshold for p-value
                   qvalueCutoff  = 0.05,                 # Significance threshold for adjusted p-value
                   readable      = TRUE)                 # Convert Entrez IDs back to gene symbols in results

# Cellular Component (CC) enrichment analysis
ego_cc <- enrichGO(gene          = deg_entrez$ENTREZID,
                   OrgDb         = org.Hs.eg.db,
                   keyType       = 'ENTREZID',
                   ont           = "CC",                 # GO ontology: Cellular Component
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.05,
                   readable      = TRUE)

# Molecular Function (MF) enrichment analysis
ego_mf <- enrichGO(gene          = deg_entrez$ENTREZID,
                   OrgDb         = org.Hs.eg.db,
                   keyType       = 'ENTREZID',
                   ont           = "MF",                 # GO ontology: Molecular Function
                   pAdjustMethod = "BH",
                   pvalueCutoff  = 0.05,
                   qvalueCutoff  = 0.05,
                   readable      = TRUE)

# ============================================================================
# 4. KEGG (Kyoto Encyclopedia of Genes and Genomes) Pathway Analysis
# ============================================================================

# KEGG pathway enrichment analysis
kk <- enrichKEGG(gene         = deg_entrez$ENTREZID,  # Input gene list (Entrez IDs)
                 organism     = 'hsa',                # Human KEGG organism code
                 keyType      = 'kegg',               # KEGG gene ID type
                 pvalueCutoff = 0.2,                  # Less stringent cutoff for KEGG
                 qvalueCutoff = 0.5)                  # Less stringent adjusted p-value cutoff

# ============================================================================
# 5. Visualization Function: Transposed Bar Plot
# ============================================================================

# Custom function to create transposed bar plots for GO results
# Transposed: Terms on y-axis, gene counts on x-axis (better readability)
create_transposed_barplot <- function(bp_result, cc_result, mf_result, title, top_n = 15) {
  
  # Helper function to extract top N terms from each ontology
  extract_top_terms <- function(result, ontology, top_n) {
    if (is.null(result) || nrow(result) == 0) {
      return(data.frame())  # Return empty dataframe if no results
    }
    df <- as.data.frame(result)  # Convert enrichment result to dataframe
    if (nrow(df) > top_n) {
      df <- df[1:top_n, ]  # Keep only top N terms
    }
    df$Ontology <- ontology  # Add ontology type column
    # Select relevant columns
    df <- df[, c("Description", "Count", "pvalue", "p.adjust", "Ontology")]
    return(df)
  }
  
  # Extract top terms from each ontology
  bp_df <- extract_top_terms(bp_result, "BP", top_n)
  cc_df <- extract_top_terms(cc_result, "CC", top_n)
  mf_df <- extract_top_terms(mf_result, "MF", top_n)
  
  # Combine all ontology results
  combined_df <- rbind(bp_df, cc_df, mf_df)
  
  # Check if there are any results
  if (nrow(combined_df) == 0) {
    return(NULL)  # Return NULL if no enrichment results
  }
  
  # Sort data by ontology and gene count
  combined_df <- combined_df %>%
    arrange(Ontology, desc(Count)) %>%  # Sort within each ontology by count
    mutate(Description = factor(Description, levels = rev(unique(Description))))
  
  # Create transposed bar plot using ggplot2
  p <- ggplot(combined_df, aes(x = Description, y = Count, fill = Ontology)) +
    geom_bar(stat = "identity", width = 0.7) +  # Create bars
    # Set color scheme for different ontologies
    scale_fill_manual(values = c("BP" = "#E41A1C", "CC" = "#377EB8", "MF" = "#4DAF4A")) +
    labs(title = title,
         x = "GO Terms",      # Terms on x-axis (will be flipped to y-axis)
         y = "Gene Count",    # Count on y-axis (will be flipped to x-axis)
         fill = "Ontology") + # Legend title
    theme_minimal() +         # Use minimal ggplot theme
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),  # X-axis text formatting
          axis.text.y = element_text(size = 10),                         # Y-axis text formatting
          axis.title = element_text(size = 12, face = "bold"),           # Axis title formatting
          plot.title = element_text(hjust = 0.5, face = "bold", size = 14),  # Title formatting
          legend.position = "top") +                                     # Legend position
    coord_flip()  # Flip coordinates: terms on y-axis, counts on x-axis
  
  return(list(plot = p, data = combined_df))
}

# ============================================================================
# 6. Create and Save GO Visualization
# ============================================================================

# Generate transposed bar plot for GO enrichment results
go_result <- create_transposed_barplot(ego_bp, ego_cc, ego_mf, 
                                       "GO Enrichment Analysis - All DEGs", 15)

# Display the plot in R (if not in batch mode)
if (!is.null(go_result$plot)) {
  print(go_result$plot)  # Display plot in R graphics device
  
  # Save plot as PDF file
  ggsave("all_DEGs_GO_transposed.pdf", 
         go_result$plot, 
         width = 14,   # Width in inches
         height = 12)  # Height in inches
}

# ============================================================================
# 7. Export Function for Enrichment Results
# ============================================================================

# Function to export enrichment results to multiple formats
export_enrichment_results <- function(bp_result, cc_result, mf_result, kegg_result, filename_prefix) {
  
  # Helper function to convert GO results to dataframe with ontology info
  convert_go_to_df <- function(result, ontology) {
    if (is.null(result) || nrow(result) == 0) {
      return(data.frame())  # Return empty dataframe if no results
    }
    df <- as.data.frame(result)
    df$Ontology <- ontology  # Add ontology column
    return(df)
  }
  
  # Convert each ontology's results to dataframe
  bp_df <- convert_go_to_df(bp_result, "BP")
  cc_df <- convert_go_to_df(cc_result, "CC")
  mf_df <- convert_go_to_df(mf_result, "MF")
  kegg_df <- if (!is.null(kegg_result)) as.data.frame(kegg_result) else data.frame()
  
  # Combine all GO results into one dataframe
  all_go_results <- rbind(bp_df, cc_df, mf_df)
  
  # Prepare list of dataframes for Excel export
  sheets <- list()
  if (nrow(all_go_results) > 0) sheets$All_GO_Results <- all_go_results
  if (nrow(bp_df) > 0) sheets$BP_Results <- bp_df
  if (nrow(cc_df) > 0) sheets$CC_Results <- cc_df
  if (nrow(mf_df) > 0) sheets$MF_Results <- mf_df
  if (nrow(kegg_df) > 0) sheets$KEGG_Results <- kegg_df
  
  # Export to Excel (multiple sheets in one file)
  if (length(sheets) > 0) {
    write_xlsx(sheets, path = paste0(filename_prefix, "_enrichment_results.xlsx"))
  }
  
  # Export to CSV files (separate files for each ontology)
  if (nrow(all_go_results) > 0) write.csv(all_go_results, paste0(filename_prefix, "_GO_all_results.csv"), row.names = FALSE)
  if (nrow(bp_df) > 0) write.csv(bp_df, paste0(filename_prefix, "_GO_BP_results.csv"), row.names = FALSE)
  if (nrow(cc_df) > 0) write.csv(cc_df, paste0(filename_prefix, "_GO_CC_results.csv"), row.names = FALSE)
  if (nrow(mf_df) > 0) write.csv(mf_df, paste0(filename_prefix, "_GO_MF_results.csv"), row.names = FALSE)
  if (nrow(kegg_df) > 0) write.csv(kegg_df, paste0(filename_prefix, "_KEGG_results.csv"), row.names = FALSE)
  
  # Return results for further analysis
  return(list(go_results = all_go_results, kegg_results = kegg_df))
}

# ============================================================================
# 8. Export All Enrichment Results
# ============================================================================

# Export GO and KEGG results to files
enrichment_results <- export_enrichment_results(ego_bp, ego_cc, ego_mf, kk, "all_DEGs")


