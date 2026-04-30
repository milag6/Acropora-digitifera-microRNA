03 — mRNA differential expression heatmap
================

# Step 03 — mRNA differential expression heatmap

This step used the RNA-seq count table and RNA sample metadata to fit
the mRNA limma-voom model and generate the final RNA heatmap used in the
paper.

For model-fitting details, see the [edgeR
documentation](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
and the [limma
documentation](https://bioconductor.org/packages/release/bioc/html/limma.html).
For the heatmap layout, see the [ComplexHeatmap
documentation](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Main inputs

- `acropora_STAR_gene_counts.rn.tsv`
- `samples.tsv`

## 1. Load the RNA-seq count matrix and metadata

``` r
library(tidyverse)
library(edgeR)
library(limma)
library(matrixStats)
library(ComplexHeatmap)
library(circlize)
library(readxl)
library(grid)

acropora_STAR_gene_counts <- read.delim("acropora_STAR_gene_counts.rn.tsv")
RNA_SEQ_metadata <- read.delim("samples.tsv")

AD_RNA_SEQ_counts <- acropora_STAR_gene_counts[, -(1:4)]
rownames(AD_RNA_SEQ_counts) <- acropora_STAR_gene_counts$Geneid
RNA_SEQ_metadata$st_num <- as.factor(RNA_SEQ_metadata$st_num)
```

## 2. Fit the base RNA-seq model

This first model created the expression object used as the base for the
final heatmap.

``` r
design_rnaseq <- model.matrix(~0 + st_num, data = RNA_SEQ_metadata)
colnames(design_rnaseq) <- make.names(colnames(design_rnaseq))

dge <- DGEList(counts = AD_RNA_SEQ_counts)
keep <- filterByExpr(dge, design_rnaseq)
dge_kept <- dge[keep, , keep.lib.sizes = FALSE]
dge_norm <- calcNormFactors(dge_kept)

voom_obj <- voom(dge_norm, design_rnaseq, plot = FALSE)
fit <- lmFit(voom_obj, design_rnaseq)
efit_all_RNASEQ <- eBayes(fit)
```

## 3. Fit the stage-contrast model with tank as the blocking factor

``` r
design_all2 <- model.matrix(~0 + st_num, data = RNA_SEQ_metadata)
colnames(design_all2) <- make.names(colnames(design_all2))

dge <- DGEList(counts = AD_RNA_SEQ_counts)
keep <- filterByExpr(dge, design_all2)
dge_kept <- dge[keep, , keep.lib.sizes = FALSE]
dge_norm <- calcNormFactors(dge_kept)

contr.matrix <- makeContrasts(
  st0_2 = st_num0 - st_num2,
  st2_3 = st_num2 - st_num3,
  st3_4 = st_num3 - st_num4,
  st4_5 = st_num4 - st_num5,
  st5_6 = st_num5 - st_num6,
  st6_7 = st_num6 - st_num7,
  st7_8 = st_num7 - st_num8,
  st8_9 = st_num8 - st_num9,
  st9_10 = st_num9 - st_num10,
  st10_11 = st_num10 - st_num11,
  st11_12 = st_num11 - st_num12,
  st12_13 = st_num12 - st_num13,
  st13_21 = st_num13 - st_num21,
  st21_22 = st_num21 - st_num22,
  st22_23 = st_num22 - st_num23,
  st23_24 = st_num23 - st_num24,
  st24_25 = st_num24 - st_num25,
  st25_26 = st_num25 - st_num26,
  st26_27 = st_num26 - st_num27,
  st27_28 = st_num27 - st_num28,
  st28_29 = st_num28 - st_num29,
  st29_30 = st_num29 - st_num30,
  levels = colnames(design_all2)
)

v2 <- voom(dge_norm, design_all2, plot = FALSE)
# Tank was again used as the blocking factor so the RNA stage contrasts were
# estimated after accounting for within-tank correlation.
dupCor <- duplicateCorrelation(v2, design_all2, block = RNA_SEQ_metadata$tank)

vfit2 <- lmFit(
  v2,
  design_all2,
  block = RNA_SEQ_metadata$tank,
  correlation = dupCor$consensus
)

vfit2 <- contrasts.fit(vfit2, contrasts = contr.matrix)
efit2 <- eBayes(vfit2)
```

## 4. Extract the significant mRNA set used for the heatmap

``` r
ttcols_df_rnaseq <- function(tt) {
  tt |> rownames_to_column("mRNA") |>
    dplyr::select(mRNA, P.Value, adj.P.Val) |>
    data.frame()
}

efit_colnames <- colnames(efit_all_RNASEQ)
mRNA_efit <- topTable(efit_all_RNASEQ, number = 28000) |> dplyr::select(efit_colnames)

F_test_sig <- topTable(efit2, number = 24298) |> ttcols_df_rnaseq()

f_test_sigfor_heatmap <- subset(mRNA_efit, rownames(mRNA_efit) %in% F_test_sig$mRNA)
f_test_sigfor_heatmap_mRNA <- f_test_sigfor_heatmap

f_test_sigfor_heatmap_z <- (f_test_sigfor_heatmap - rowMeans(f_test_sigfor_heatmap)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap)))[row(f_test_sigfor_heatmap)]
f_test_sigfor_heatmap_z_mat <- as.matrix(f_test_sigfor_heatmap_z)
```

## 5. Keep the gene set plotted in the final RNA heatmap

``` r
genes_to_plot <- c(
  "XM_015921219.1", "XM_015913746.1", "XM_015897818.1", "XM_015903342.1",
  "XM_015922795.1", "XM_015909063.1", "XM_015908676.1", "XM_015896338.1",
  "XM_015918615.1", "XM_015916478.1", "XM_015916991.1", "XM_015921370.1",
  "XM_015895004.1", "XM_015911723.1", "XM_015901513.1", "XM_015912628.1",
  "XM_015910739.1", "XM_015924586.1", "XM_015901051.1", "XM_015897374.1",
  "XM_015911912.1"
)

# The published RNA heatmap used this final hand-picked gene subset rather than
# every significant transcript from the model output.
subset_mat <- f_test_sigfor_heatmap_z_mat[rownames(f_test_sigfor_heatmap_z_mat) %in% genes_to_plot, , drop = FALSE]
```

## 6. Draw the final RNA heatmap

``` r
splitRNA <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 10))

un_tpfRNA <- c(
  "0 h", "2 h", "5 h", "13 h", "23 h", "45 h", "69 h", "96 h", "102 h",
  "108 h", "114 h", "120 h", "126 h", "10 m", "25 m", "40 m", "53 m",
  "68 m", "90 m", "120 m", "4 h", "12 h", "24 h"
)

un_stageRNA <- c(
  "UO", "4C", "64C", "PC", "D", "EP", "LP", rep("SP", 2), rep("CSP", 4),
  rep("No set.", 2), rep("Some set.", 2), rep("Only set.", 6)
)

col_funRNA <- colorRamp2(c(0, 22), c("white", "Purple"))

haRNAtop <- HeatmapAnnotation(
  block_name = anno_block(
    gp = gpar(fill = 1:6),
    labels = c("Development", "PL", "Swimming Planulae", "Introduced CCA", "Adult"),
    labels_gp = gpar(col = "white", fontsize = 8)
  ),
  border = c(block_name = TRUE),
  show_legend = c(FALSE, TRUE)
)

ha4botRNA <- HeatmapAnnotation(
  hpf = 1:length(un_tpfRNA),
  labels = anno_text(un_tpfRNA, gp = gpar(fontsize = 10, fontface = "bold")),
  stage = anno_text(un_stageRNA, gp = gpar(fontsize = 12)),
  col = list(hpf = col_funRNA),
  show_legend = c(FALSE, FALSE, FALSE),
  show_annotation_name = c(hpf = FALSE, stage = FALSE)
)

selected_genes_with_prot_name_and_gene_name <- Heatmap(
  subset_mat,
  use_raster = FALSE,
  name = " ",
  clustering_distance_rows = "pearson",
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_labels = rownames(subset_mat),
  row_names_gp = gpar(fontsize = 10),
  row_names_max_width = unit(15, "cm"),
  column_split = splitRNA,
  top_annotation = haRNAtop,
  show_column_names = FALSE,
  column_title = " ",
  row_title = " ",
  column_title_side = "bottom",
  row_title_rot = 90,
  bottom_annotation = ha4botRNA
)

draw(selected_genes_with_prot_name_and_gene_name)
```

![](record_only_files/figure-gfm/figure_01_rna_heatmap.png)
