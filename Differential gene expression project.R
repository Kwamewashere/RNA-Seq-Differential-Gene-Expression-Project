# ==========================================================================
# RNA-Seq Differential gene expression project: 

# Project uses experimental data on MCT8 deficiency,brain microvascular endothelial cells (BMECs) 
# and Neural cells from the EBI's Expression Atlas. The project also follows along
# a online tutorial on RNA sequencing and changes some parameters to better align with
# the project's aims.


# ==========================================================================
# Setup
# ==========================================================================

if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install("DESeq2")
library(DESeq2)

# ==========================================================================
# Downloading the relevant data
# ==========================================================================

counts = read.delim("https://www.ebi.ac.uk/gxa/experiments-content/E-GEOD-97324/resources/DifferentialSecondaryDataFiles.RnaSeq/raw-counts")
head(counts)
# Returns the first few elements of the dataset, as this is
# a rather large dataset we only want to temporarily print a portion of it

# Download metadata
metadata = read.delim("https://www.ebi.ac.uk/gxa/experiments-content/E-GEOD-97324/resources/ExperimentDesignFile.RnaSeq/experiment-design")
head(metadata)

# ==========================================================================
# Data wrangling
# ==========================================================================

# Setting row names as gene IDs for DESeq
rownames(counts) = counts$Gene.ID
head(counts)

# Removing unused columns (Gene ID and gene name)
# Before removal, keep a copy of the columns in new variable genes
genes = counts[, c("Gene.ID", "Gene.Name")]
counts = counts[, -c(1, 2)] # Removes columns 1 and 2 (Gene.ID and Gene.Name)
head(counts)

# Metadata needs sample ID as the row name
head(metadata)
rownames(metadata) = metadata$Run
head(metadata)

# Only keeping columns of interest
View(metadata)
metadata = metadata[, c("Sample.Characteristic.genotype.", "Sample.Characteristic.cell.type."), drop = FALSE]
metadata

# Renaming metadata column to genotype
colnames(metadata) = c("genotype", "cell")

# Turn genotype into a factor (Important for categorical data)
metadata$genotype = factor(metadata$genotype, levels = c("wild type genotype", "MCT8[P321L]", "MCT8[A404fs416X]", "induced MCT8 mutation", "correction to MCT8[wt]"))
metadata$genotype
metadata$cell

table(Genotype = metadata$genotype, Cell = metadata$cell)


# ==========================================================================
# Running in DESeq
# ==========================================================================

dds <- DESeqDataSetFromMatrix(countData = counts, colData=metadata, design=~cell + genotype)
dds <- DESeq(dds)

# compare expressions: comparing MCT8[P321L] vs. wild type genotype
resP321L = results(dds, contrast = c("genotype",
                                     "MCT8[P321L]",
                                     "wild type genotype"), alpha= 1e-5)
resP321L

# ==========================================================================
# Merging and comparing results with the initial dataframe
# ==========================================================================

res_df = as.data.frame(resP321L)
head(res_df)
head(genes)

# merging the dataframes by the row names
res_df = merge(res_df, genes, by="row.names")
head(res_df)

# ==========================================================================
# Visualising
# ==========================================================================

plotMA(resP321L, main = "MCT8[P321L] vs wild type")

