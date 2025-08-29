Bulk RNA-Seq Analysis: TCGA-COAD Dataset
================

### Project Overview

This repository contains a comprehensive bulk RNA-seq analysis pipeline
applied to the TCGA-COAD (The Cancer Genome Atlas - Colon
Adenocarcinoma) dataset. The study investigates gene expression
differences between tumor and normal colon tissue samples to identify
differentially expressed genes associated with colon adenocarcinoma.

**Source:** The Cancer Genome Atlas (TCGA) - COAD project  
**Samples:** - Tumor samples: Primary colon adenocarcinoma tissues -
Normal samples: Solid tissue normal controls **Platform:** RNA-Seq
(STAR - Counts workflow) - TCGA data download via TCGAbiolinks.

``` r
# Load required libraries
library(TCGAbiolinks)
library(dplyr)
library(tidyr)
library(ggplot2)
library(SummarizedExperiment)
library(DESeq2)
library(apeglm)
library(tibble)
library(patchwork)
library(cowplot)
library(pheatmap)
library(RColorBrewer)
```

### GDC Project Exploration

``` r
# List available GDC projects
GDCprojects <- getGDCprojects()
head(GDCprojects[c("project_id", "name")])
which(GDCprojects$id == "TCGA-COAD")
GDCprojects[61,]

# Get summary for TCGA-COAD project
project_summary <- getProjectSummary("TCGA-COAD")
project_summary$data_categories
```

### Query Definition

``` r
# Define Query for RNA-Seq Counts
query <- GDCquery(
  project = "TCGA-COAD",
  data.category = "Transcriptome Profiling", 
  data.type = "Gene Expression Quantification",
  experimental.strategy = "RNA-Seq",
  workflow.type = "STAR - Counts"
)
```

### Query Results and Barcode Selection

``` r
# Get the results table from query
query_res <- getResults(query)
table(query_res$sample_type, useNA = "ifany")
```

``` r
normal <- subset(query_res, sample_type == "Solid Tissue Normal" & access == "open")
tumor <- subset(query_res, sample_type == "Primary Tumor" & access == "open")
barcode <- c(normal$case_id, tumor$case_id) 
```

### Final Query and Download

``` r
# query search for normal and Tumor barcodes
query <- GDCquery(
  project = 'TCGA-COAD',
  data.category = "Transcriptome Profiling", 
  data.type = "Gene Expression Quantification",
  experimental.strategy = 'RNA-Seq',
  workflow.type = "STAR - Counts",
  barcode = barcode)

GDCdownload(query)

tcga_coad <- GDCprepare(
  query = query,
  save = T, 
  save.filename = "data/tcga-coad.rda")
```

### Load Data

``` r
load("data/tcga-coad.rda")

expData <- as.data.frame(assay(data))
metaData <- as.data.frame(data@colData)
```

### Metadata Processing

``` r
meta <- metaData %>% 
  select(barcode, tissue_type, gender, 
         vital_status) %>% 
  mutate(shortname = case_when(
    tissue_type == "Normal" ~ "N",
    tissue_type == "Tumor" ~ "T",
    TRUE ~ tissue_type
  )) %>%
  group_by(shortname) %>%
  mutate(patient = paste0(shortname, sprintf("%02d", row_number()))) %>%
  ungroup() 
meta <- meta %>% column_to_rownames(var = "barcode")
```

``` r
all(colnames(expData) %in% rownames(meta))
```

    ## [1] TRUE

``` r
all(colnames(expData) == rownames(meta))
```

    ## [1] TRUE

### Fetching Ensembl Gene Annotation from AnnotationHub

``` r
ah <- AnnotationHub::AnnotationHub()
ahDb <- query(ah, pattern = c("Homo sapiens", "EnsDb"), ignore.case = TRUE)
id <- ahDb %>% mcols() %>% rownames() %>% tail(n = 1)
edb <- ah[[id]]
annotation_Hub <- genes(edb, return.type = "data.frame")
annotation <- annotation_Hub %>%
  select(gene_id, gene_name, seq_name, gene_biotype, description)
```

### Filter Low-Count Genes (Protein Coding)

``` r
protein_coding <- expData %>% 
  rownames_to_column("gene_id") %>% 
  mutate(gene_id = stringr::str_remove(gene_id, "\\..*")) %>% 
  filter(rowSums(across(where(is.numeric))) > 10) %>% 
  left_join(unique(annotation[, c("gene_id", "gene_name", "gene_biotype")]), by = "gene_id") %>% 
  filter(gene_biotype == "protein_coding")

cnts_df <- protein_coding %>% 
  select(!c("gene_name", "gene_biotype")) %>% 
  column_to_rownames("gene_id")

cnts_df <- round(cnts_df)
meta$condition <- as.factor(meta$tissue_type)
meta[] <- lapply(meta, as.factor)

meta$condition <- relevel(meta$condition, ref = "Normal")
```

## Step 1: DESeq2 Analysis

``` r
dds <- DESeq2::DESeqDataSetFromMatrix(countData = cnts_df, 
                                      colData = meta, 
                                      design = ~ condition)
dds <- DESeq2::DESeq(dds, quiet = FALSE)
```

### Data exploration and quality assessment (QC)

### transformations

``` r
dds.vst <- vst(dds, blind = FALSE) 

vst_mx <- assay(dds.vst)
vst_df <- vst_mx %>% as.data.frame() %>% rownames_to_column(var = "gene_id")
```

### Principal components analysis (PCA)

``` r
ntop <- 500
vst_top <- assay(dds.vst)[order(-rowVars(assay(dds.vst)))[1:ntop], ]
pca <- prcomp(t(vst_top), center = TRUE, scale = TRUE)
pca_df <- data.frame(meta, pca$x)
ggplot(pca_df, aes(PC1, PC2, color = condition)) + 
  geom_point(size = 2) + 
  theme_minimal()
```

![](README_files/figure-gfm/PC1vsPC2-1.png)<!-- -->

### Dispersion and Size Factors

The dispersion estimates are critical for modeling variance in RNA-seq
data.

``` r
plotDispEsts(dds)
```

![](README_files/figure-gfm/unnamed-chunk-16-1.png)<!-- -->

``` r
dds_SizeFactors <- data.frame(SizeFactors = sizeFactors(dds), LibSizes = colSums(counts(dds)))
```

``` r
ggplot(dds_SizeFactors, aes(x = SizeFactors, y = LibSizes)) +
  geom_point(size = 3, color = "#1f77b4") + 
  geom_smooth(method = "lm", formula = y ~ x + 0, color = "red", se = TRUE) +  
  labs(x = "Size Factors",
       y = "Library Size (Total Counts)",
       title = "Relationship Between Size Factors and Library Size") +
  theme_minimal(base_size = 14) +
  theme(
    axis.title.x = element_text(size = 12, face = "bold"),
    axis.title.y = element_text(size = 12, face = "bold"),
    plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 12, hjust = 0.5),
    panel.grid.major = element_line(color = "gray90"),
    panel.grid.minor = element_blank()
  )
```

![](README_files/figure-gfm/unnamed-chunk-17-1.png)<!-- -->

### Normalized Counts

``` r
norm_counts <- counts(dds, normalized = TRUE) %>% 
  as.data.frame() %>%
  rownames_to_column(var = 'gene_id')
```

### Sample Correlation Heatmap for Quality Assessment

``` r
library(pheatmap)

vst_matrix <- assay(dds.vst)
colnames(vst_matrix) <- meta$patient

normal_samples <- which(meta$condition == "Normal")
tumor_samples <- which(meta$condition == "Tumor")
selected_samples <- c(sample(normal_samples, min(20, length(normal_samples))),
                     sample(tumor_samples, min(91, length(tumor_samples))))
vst_matrix <- vst_matrix[, selected_samples]

group_df <- data.frame(condition = meta$condition[selected_samples], gender = meta$gender[selected_samples])
rownames(group_df) <- meta$patient[selected_samples]
ann_colors <- list(condition = c(Normal = "springgreen4", Tumor = "slateblue4"))

# Compute Pearson correlation between samples
sample_cor <- cor(vst_matrix, method = "pearson")

#  heatmap of sample correlation
pheatmap((sample_cor),
         annotation_col = group_df,
         annotation_colors = ann_colors,
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         fontsize = 8,
         fontsize_row = 6,
         fontsize_col = 8,
         show_colnames = TRUE,
         show_rownames = TRUE,
         main = "Sample Correlation Heatmap (Pearson)",
         legend = TRUE,
         annotation_legend = TRUE,
         border_color = NA)
```

![](README_files/figure-gfm/heatmap_sample_correlation-1.png)<!-- -->

``` r
# to ensure that the fold change will be calculated using the Normal as the base line
dds@design
```

    ## ~condition

``` r
table(dds$condition)
```

    ## 
    ## Normal  Tumor 
    ##     41    481

## Step 2. Obtaining Results

``` r
# Step 3: extract the results ####
res <- results(dds,
               contrast = c("condition", "Tumor", "Normal"),
               independentFiltering = TRUE, 
               pAdjustMethod = "BH",
               alpha = 0.05)
summary(res)
```

    ## 
    ## out of 19266 with nonzero total read count
    ## adjusted p-value < 0.05
    ## LFC > 0 (up)       : 7298, 38%
    ## LFC < 0 (down)     : 5804, 30%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 0, 0%
    ## (mean count < 0)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

``` r
resultsNames(dds) # lists the coefficients
```

    ## [1] "Intercept"                 "condition_Tumor_vs_Normal"

``` r
res <- lfcShrink(dds, 
                 coef = "condition_Tumor_vs_Normal", 
                 type = "apeglm", 
                 res = res)

res %>% data.frame() %>% head(., 5)
```

    ##                   baseMean log2FoldChange      lfcSE       pvalue         padj
    ## ENSG00000000003 5172.28840      0.4426479 0.14378230 1.951476e-03 3.412337e-03
    ## ENSG00000000005   42.47331      0.3899330 0.29384851 1.561807e-01 2.034880e-01
    ## ENSG00000000419 1735.70725      0.8372290 0.11299884 9.187427e-14 4.256974e-13
    ## ENSG00000000457  463.66497     -0.2588312 0.06937382 1.663832e-04 3.339798e-04
    ## ENSG00000000460  328.81937      1.2673723 0.09432658 1.047763e-41 3.012458e-40

``` r
summary(res)
```

    ## 
    ## out of 19266 with nonzero total read count
    ## adjusted p-value < 0.05
    ## LFC > 0 (up)       : 7273, 38%
    ## LFC < 0 (down)     : 5829, 30%
    ## outliers [1]       : 0, 0%
    ## low counts [2]     : 0, 0%
    ## (mean count < 0)
    ## [1] see 'cooksCutoff' argument of ?results
    ## [2] see 'independentFiltering' argument of ?results

### Count plots

Count plots are created for the top 5 DE genes

``` r
# Plot the counts of some of the top differentially expressed genes

d <- plotCounts(dds, gene="ENSG00000137673", intgroup="condition", returnData=TRUE)

ggplot(d, aes(x = condition, y = count, color = condition)) + 
  geom_point(position=position_jitter(w = 0.1,h = 0)) +
  ggrepel::geom_text_repel(aes(label = rownames(d))) + 
  theme_bw() +
  ggtitle("MMP7") +
  theme(plot.title = element_text(hjust = 0.5))
```

![](README_files/figure-gfm/Count_plot-1.png)<!-- -->

``` r
# Create a tibble of results
res_df <- res %>% 
  data.frame() %>% 
  tibble::rownames_to_column(var="gene_id")

res_df <- res_df[!is.na(res_df$gene_id) & res_df$gene_id != "", ]

# Subset the tibble to keep only significant genes
res_df <- res_df %>% dplyr::filter(padj < 0.05)
```

### MA plot

An MA plot (log ratio vs. mean average) visualizes the overall changes
in gene expression across the normalize count quartiles.

``` r
plotMA(res, ylim = c(-5,5), alpha = 0.05, main = "MA Plot: Tumor vs. Normal")
abline(h = c(1.5,-1.5), col = c("red", "red"), lty = c(1,1), lwd = c(2, 2))
legend("topright", legend = c("LFC > 1.5", "LFC < -1.5"),  col = "red", 
       lty = 1, lwd = 2, bty = "n")
```

![](README_files/figure-gfm/MA_plot-1.png)<!-- -->

### Volcano Plot

A Volcano plot (log2 fold change vs -log10 p-value) helps identify genes
that display large magnitude changes and high significance.

``` r
res_tb <- res_df %>% 
  left_join(unique(annotation[, c("gene_id", "gene_name", "description")]), by = "gene_id") %>%
  mutate(genelabels = "", 
         Significance = case_when(
           padj < 0.05 & abs(log2FoldChange) > 1.5 ~ "FC_FDR",
           padj < 0.05 ~ "FDR",
           abs(log2FoldChange) > 1.5 ~ "FC",
           TRUE ~ "NS"
         )) %>%
  arrange(padj)

res_tb$genelabels[1:50] <- as.character(res_tb$gene_name[1:50])
res_tb$Significance <- factor(res_tb$Significance, levels = c("NS", "FC", "FDR", "FC_FDR"))


AdjustedCutoff = 0.05
LabellingCutoff = 0.05 
FCCutoff = 1.5

ggplot(res_tb, aes(x = log2FoldChange, y = -log10(padj))) +
  geom_point(aes(color=factor(Significance)), alpha=0.6, size=1) +
  scale_color_manual(values = c(NS="grey30", FC="#2E8B57", FDR="cornflowerblue", 
                              FC_FDR="#DC143C"), 
                     labels=c(NS="NS", 
                              FC=paste("LogFC>|", FCCutoff, "|", sep=""), 
                              FDR=paste("FDR Q<", AdjustedCutoff, sep=""), 
                              FC_FDR=paste("FDR Q<", AdjustedCutoff, " & LogFC>|", 
                                           FCCutoff, "|", sep=""))) +
  
 
  theme_classic() +
  theme(legend.background=element_rect(),
        panel.grid.major=element_blank(), 
        panel.grid.minor=element_blank(), 
        
        axis.text.x=element_text(angle=0, size=12, vjust=1),
        axis.text.y=element_text(angle=0, size=12, vjust=1),
        axis.title=element_text(size=12),
        
        #Legend
        legend.position="top",            
        legend.key=element_blank(),       
        legend.key.size=unit(0.5, "cm"),  
        legend.text=element_text(size=8), 
        title=element_text(size=8),      
        legend.title=element_blank()) +   
  
  guides(colour = guide_legend(override.aes=list(linewidth=3))) +
  xlab(bquote(~Log[2]~ "fold change")) +
  ylab(bquote(~-Log[10]~adjusted~italic(P))) +

  
  ggrepel::geom_text_repel(aes(label = genelabels),
                           box.padding = 0.5, point.padding = 0.5,
                           max.overlaps = Inf, direction = "both", max.iter = 50000) +
  
  geom_vline(xintercept=c(-FCCutoff, FCCutoff), linetype="longdash", 
             colour="grey28", 
             size=0.4) +
  
  geom_hline(yintercept=-log10(AdjustedCutoff), linetype="longdash", 
             colour="grey30", linewidth = 0.4)
```

<img src="README_files/figure-gfm/volcano_plot-1.png" style="display: block; margin: auto;" />

### Visualization of Normalized Counts for the Top 50 Most Significant Differentially Expressed Genes

``` r
top50_sig <- res_tb[order(res_df$padj),]
top50_sig <- top50_sig[1:50, ]
top50_sig <- top50_sig[!is.na(top50_sig$gene_name) & top50_sig$gene_name != "",]
top50_sig <- top50_sig$gene_name

norm_tb <- norm_counts %>% 
  left_join(unique(annotation[, c("gene_id", "gene_name", "description")]), by = "gene_id")
top50_sig_norm <- norm_tb %>% 
  filter(gene_name %in% top50_sig) 
dim(top50_sig_norm)
```

    ## [1]  49 525

``` r
top50_sig_norm <- top50_sig_norm[!duplicated(top50_sig_norm$gene_name ), -2]
gathered_50_sig <- top50_sig_norm %>%
  gather(-gene_name, key = "barcode", value = "counts")
gathered_50_sig2 <- inner_join(rownames_to_column(meta, var = "barcode"), 
                               gathered_50_sig)
```

    ## Joining with `by = join_by(barcode)`

``` r
# Add a pseudocount (+1) to counts before applying the log10 scale:
gathered_50_sig2 <- gathered_50_sig2 %>%
  mutate(counts = as.numeric(as.character(counts)))
gathered_50_sig2 <- gathered_50_sig2 %>%
  mutate(counts = counts + 1) 

ggplot(gathered_50_sig2) + 
  geom_point(aes(x = gene_name, y = counts, color = condition)) +
  scale_y_log10() +
  xlab("") +
  ylab("log10 Normalized Counts") +
  ggtitle("Top 50 Significant DE Genes") +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) + 
  theme(plot.title = element_text(hjust = 0.5))
```

![](README_files/figure-gfm/ScatterPlot_Top50_DEGs_Exp-1.png)<!-- -->

### Heatmap: Top 50 DEGs by \|log2FC\| \> 3 and padj \< 0.05

``` r
vst_tb <- vst_df %>% 
  left_join(unique(annotation[, c("gene_id", "gene_name")]), by = "gene_id") %>% 
  select("gene_name", starts_with("TCGA"))


res.sorted <- res_tb[res_tb$baseMean > 10 & res_tb$padj < 0.05 & abs(res_tb$log2FoldChange) > 3, ]


# top DEGs
DGEgenes <- res.sorted$gene_name

# Select top 50 most significant DEGs
top_50_degs <- res.sorted %>% 
  arrange(padj) %>% 
  head(50) %>% 
  pull(gene_name)



# Subset vst matrix to include only top 50 DEGs
vst_top50 <- vst_tb %>% 
  filter(gene_name %in% top_50_degs) %>% 
  tibble::column_to_rownames(var = "gene_name")

vst_top50 <- as.matrix(vst_top50)

# Prepare annotation data
group_df <- data.frame(Groups = as.factor(meta$condition[1:ncol(vst_top50)]))
rownames(group_df) <- colnames(vst_top50)
levels(group_df$Groups) <- c("normal", "tumor")


ann_colors <- list(Groups = c(normal = "springgreen4", tumor = "slateblue4"))


heatmap_colors <- colorRampPalette(rev(brewer.pal(11, "RdBu")))(256)


p <- pheatmap(
  vst_top50,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  scale = "row", 
  annotation_col = group_df,
  annotation_colors = ann_colors,
  fontsize = 8,
  fontsize_row = 6, 
  fontsize_col = 8,
  show_colnames = FALSE,
  show_rownames = TRUE,
  color = heatmap_colors,
  main = "Top 50 Differentially Expressed Genes (vst)",
  legend = TRUE,
  annotation_legend = TRUE, 
  clustering_method = 'ward.D', 
  border_color = NA, 
  treeheight_col = 50,
  treeheight_row = 50
)
```

![](README_files/figure-gfm/Heatmap_Top50_DEGs_padj0.05_LFC3_vst-1.png)<!-- -->

### Visualization of Top 50 DEG Expression in Tumor Tissue

``` r
# top 50 most significant genes
top_50_genes <- res_tb %>% 
  filter(padj < 0.05) %>%  
  arrange(padj) %>% 
  head(50) %>% 
  pull(gene_id)

gene_names <- res_tb %>% 
  filter(gene_id %in% top_50_genes) %>% 
  select(gene_id, gene_name) %>% 
  distinct()


lista <- list()

# count data for each top gene
for (i in 1:length(top_50_genes)) {
  gene_id <- top_50_genes[i]
  gene_name <- gene_names$gene_name[gene_names$gene_id == gene_id]
  

  plot_data <- plotCounts(dds, gene = gene_id, intgroup = "condition", returnData = TRUE)
  plot_data$gene_name <- gene_name
  plot_data$gene_id <- gene_id
  
  lista[[i]] <- plot_data
}

all_plot_data <- do.call(rbind, lista)

# TUMOR samples 
tumorda <- all_plot_data %>% 
  filter(condition == "Tumor") %>% 
  mutate(count = count+1)

# the box plot for TUMOR samples only
ggplot(tumorda, aes(reorder(gene_name, count, median), count, fill = gene_name)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  #geom_jitter(position = position_jitter(width = 0.2), size = 1.5, alpha = 0.2, color = "#BdB") +
  scale_y_log10() +
  scale_fill_viridis_d() +
  labs(title = "Expression of Top 50 Genes in Tumor Samples",
       x = "",
       y = "Normalized Counts (log10 scale)") +
  theme_classic() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    legend.position = "none"
  )
```

![](README_files/figure-gfm/boxplot_top50_genes-1.png)<!-- -->

``` r
sessionInfo()
```

    ## R version 4.5.1 (2025-06-13 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26100)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: Asia/Tehran
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats4    stats     graphics  grDevices utils     datasets  methods  
    ## [8] base     
    ## 
    ## other attached packages:
    ##  [1] RColorBrewer_1.1-3          pheatmap_1.0.13            
    ##  [3] cowplot_1.2.0               patchwork_1.3.1            
    ##  [5] tibble_3.3.0                apeglm_1.30.0              
    ##  [7] DESeq2_1.48.1               SummarizedExperiment_1.38.1
    ##  [9] Biobase_2.68.0              GenomicRanges_1.60.0       
    ## [11] GenomeInfoDb_1.44.1         IRanges_2.42.0             
    ## [13] S4Vectors_0.46.0            BiocGenerics_0.54.0        
    ## [15] generics_0.1.4              MatrixGenerics_1.20.0      
    ## [17] matrixStats_1.5.0           ggplot2_3.5.2              
    ## [19] tidyr_1.3.1                 dplyr_1.1.4                
    ## [21] TCGAbiolinks_2.36.0        
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] DBI_1.2.3                   httr2_1.2.1                
    ##  [3] biomaRt_2.64.0              rlang_1.1.6                
    ##  [5] magrittr_2.0.3              compiler_4.5.1             
    ##  [7] RSQLite_2.4.3               mgcv_1.9-3                 
    ##  [9] png_0.1-8                   vctrs_0.6.5                
    ## [11] rvest_1.0.4                 stringr_1.5.1              
    ## [13] pkgconfig_2.0.3             crayon_1.5.3               
    ## [15] fastmap_1.2.0               dbplyr_2.5.0               
    ## [17] XVector_0.48.0              labeling_0.4.3             
    ## [19] rmarkdown_2.29              tzdb_0.5.0                 
    ## [21] UCSC.utils_1.4.0            purrr_1.1.0                
    ## [23] bit_4.6.0                   xfun_0.53                  
    ## [25] cachem_1.1.0                jsonlite_2.0.0             
    ## [27] progress_1.2.3              blob_1.2.4                 
    ## [29] DelayedArray_0.34.1         BiocParallel_1.42.1        
    ## [31] parallel_4.5.1              prettyunits_1.2.0          
    ## [33] R6_2.6.1                    stringi_1.8.7              
    ## [35] numDeriv_2016.8-1.1         Rcpp_1.1.0                 
    ## [37] knitr_1.50                  downloader_0.4.1           
    ## [39] readr_2.1.5                 splines_4.5.1              
    ## [41] Matrix_1.7-3                tidyselect_1.2.1           
    ## [43] rstudioapi_0.17.1           abind_1.4-8                
    ## [45] yaml_2.3.10                 codetools_0.2-20           
    ## [47] curl_7.0.0                  lattice_0.22-7             
    ## [49] plyr_1.8.9                  withr_3.0.2                
    ## [51] KEGGREST_1.48.1             coda_0.19-4.1              
    ## [53] evaluate_1.0.4              BiocFileCache_2.16.1       
    ## [55] xml2_1.4.0                  Biostrings_2.76.0          
    ## [57] pillar_1.11.0               filelock_1.0.3             
    ## [59] vroom_1.6.5                 emdbook_1.3.14             
    ## [61] hms_1.1.3                   scales_1.4.0               
    ## [63] glue_1.8.0                  tools_4.5.1                
    ## [65] data.table_1.17.8           locfit_1.5-9.12            
    ## [67] mvtnorm_1.3-3               XML_3.99-0.18              
    ## [69] grid_4.5.1                  bbmle_1.0.25.1             
    ## [71] bdsmatrix_1.3-7             AnnotationDbi_1.70.0       
    ## [73] nlme_3.1-168                GenomeInfoDbData_1.2.14    
    ## [75] cli_3.6.5                   rappdirs_0.3.3             
    ## [77] viridisLite_0.4.2           S4Arrays_1.8.1             
    ## [79] gtable_0.3.6                TCGAbiolinksGUI.data_1.28.0
    ## [81] digest_0.6.37               ggrepel_0.9.6              
    ## [83] SparseArray_1.8.1           farver_2.1.2               
    ## [85] memoise_2.0.1               htmltools_0.5.8.1          
    ## [87] lifecycle_1.0.4             httr_1.4.7                 
    ## [89] bit64_4.6.0-1               MASS_7.3-65
