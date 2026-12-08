04 — mRNA differential expression heatmap
================

This step used the RNA-seq count table and RNA sample metadata to fit
the mRNA limma-voom model and plot the *A. digitifera* expression
profiles in Figure 1A.

For model-fitting details, see the [edgeR
documentation](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
and the [limma
documentation](https://bioconductor.org/packages/release/bioc/html/limma.html).
For the heatmap layout, see the [ComplexHeatmap
documentation](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Main inputs

- `acropora_STAR_gene_counts.rn.tsv`
- `samples.tsv`
- `amil2.sqlite` for Figure 1B, from `shiny_data/amil2.sqlite` in the `shiny_data.tgz` archive listed by the [Brunner et al. DEView repository](https://github.com/iracooke/amil2_dev).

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
# Tank was again used as a blocking factor so samples from the same tank were
# not treated as independent in the RNA stage-contrast model.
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

F_test_all <- topTable(efit2, number = Inf) |> ttcols_df_rnaseq()
F_test_sig <- F_test_all[F_test_all$adj.P.Val < 0.05, , drop = FALSE]
F_test_sig_adj05 <- F_test_sig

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

![](figures/figure_01_rna_heatmap.png)

## 7. Save the mRNA objects for the correlation analyses

``` r
saveRDS(
  list(
    f_test_sigfor_heatmap_mRNA = f_test_sigfor_heatmap_mRNA,
    F_test_sig = F_test_sig,
    F_test_sig_adj05 = F_test_sig_adj05
  ),
  file = "codex_stage2_objects.rds"
)
```

## Figure 1B. Compare *A. millepora* expression

Figure 1B used the variance-stabilised expression values available in
the Brunner et al. (2026) DEView application for the sequence-supported
*A. millepora* counterparts (Table S6). We averaged the samples
available at each time point (2–6 samples) and z-transformed each
transcript across the 26 time points. Both panels used the same colour
scale for relative expression within each transcript.

``` r
library(DBI)
library(RSQLite)
library(ComplexHeatmap)
library(circlize)
library(matrixStats)

pdf_path <- "Figure_1_panel_B_Brunner_all_Figure1_matches.pdf"

# Rows follow the submitted A. digitifera Figure 1 from top to bottom. Where
# Brunner et al. plotted more than one A. millepora member of the same family,
# those members are placed next to the corresponding A. digitifera row.
genes <- data.frame(
  label = c(
    "LOC114956698 | GW182",
    "LOC114946992 | TET2",
    "LOC114962905 | DNMT1",
    "LOC114948306 | Pumilio 1a",
    "LOC114948306 | Pumilio 1b",
    "LOC114976911 | DDX4 1",
    "LOC114974405 | DDX4 2",
    "LOC114955106 | PIWI 1",
    "LOC114977349 | DNMT3A",
    "LOC114962366 | Dicer1",
    "LOC114951948 | Maelstrom",
    "LOC114975592 | DMSP lyase",
    "LOC114963790 | Trim71 A / LIN41",
    "LOC114959356 | Homeobrain / ARX",
    "LOC114961100 | Arylsulfatase*",
    "LOC114962603 | SMAUG",
    "LOC114967848 | TRIM56*",
    "LOC114957338 | Snail 1",
    "LOC114960121 | DGCR8",
    "LOC114957493 | Piwi 2",
    "LOC114953754 | Snail 2",
    "LOC114965961 | SRRT 1",
    "LOC114965961 | SRRT 2",
    "LOC114971880 | Pumilio 2 (PUM3)"
  ),
  accession = c(
    "XP_029189718.2", "XP_029179484.2", "XP_029197815.2",
    "XP_029180703.2", "XP_029180704.2", "XP_044164157.1",
    "XP_044168427.1", "XP_029187700.2", "XP_029213858.1",
    "XP_029197160.2", "XP_044166539.1", "XP_029211599.2",
    "XP_029198843.2", "XP_029193169.1", "XP_044173215.1",
    "XP_029197445.1", "XP_029203736.2", "XP_029190577.2",
    "XP_029194207.2", "XP_044168784.1", "XP_029185944.1",
    "XP_044181962.1", "XP_044181963.1", "XP_044164192.1"
  ),
  stringsAsFactors = FALSE
)

con <- dbConnect(SQLite(), "amil2.sqlite")
samples <- dbGetQuery(
  con,
  "SELECT sample, time_code, time, time_label FROM samples ORDER BY time, sample"
)
time_codes <- unique(samples$time_code)
time_labels <- vapply(
  time_codes,
  function(code) samples$time_label[samples$time_code == code][1],
  character(1)
)
values <- matrix(NA_real_, nrow = nrow(genes), ncol = length(time_codes))

for (gene_index in seq_len(nrow(genes))) {
  accession <- genes$accession[gene_index]
  record <- dbGetQuery(con, sprintf("SELECT * FROM vst_counts WHERE gene = '%s'", accession))
  if (nrow(record) != 1) stop(sprintf("Missing DEView transcript: %s", accession))
  for (time_index in seq_along(time_codes)) {
    sample_names <- as.character(samples$sample[samples$time_code == time_codes[time_index]])
    values[gene_index, time_index] <- mean(as.numeric(record[1, sample_names]), na.rm = TRUE)
  }
}
dbDisconnect(con)

# Row-wise z-transformation makes the colour scale comparable to panel A while
# retaining only the within-transcript temporal pattern.
z <- (values - rowMeans(values)) / rowSds(values)[row(values)]
rownames(z) <- genes$label
colnames(z) <- time_labels

column_split <- factor(
  c(rep("Development", 10), rep("Planula", 4), rep("Introduced CCA", 12)),
  levels = c("Development", "Planula", "Introduced CCA")
)

phase_colors <- c(
  "Development" = "#2B95DF",
  "Planula" = "#4CAF50",
  "Introduced CCA" = "#E57373"
)

top_annotation <- HeatmapAnnotation(
  phase = anno_block(
    gp = gpar(fill = phase_colors, col = "#222222"),
    labels = names(phase_colors),
    labels_gp = gpar(col = "white", fontsize = 10.5)
  ),
  show_legend = FALSE,
  annotation_height = unit(10, "mm")
)

bottom_annotation <- HeatmapAnnotation(
  time = anno_text(
    time_labels,
    rot = 90,
    gp = gpar(fontsize = 8.5),
    just = "right"
  ),
  show_annotation_name = FALSE,
  annotation_height = unit(19, "mm")
)

colour_scale <- colorRamp2(c(-4, 0, 4), c("#0000FF", "#FFFFFF", "#FF0000"))

panel_b <- Heatmap(
  z,
  name = "Row Z-score",
  col = colour_scale,
  use_raster = FALSE,
  cluster_rows = TRUE,
  clustering_distance_rows = "pearson",
  clustering_method_rows = "complete",
  row_dend_side = "left",
  row_dend_width = unit(11, "mm"),
  cluster_columns = FALSE,
  show_row_names = TRUE,
  row_names_side = "right",
  row_names_gp = gpar(fontsize = 7.2),
  row_names_max_width = unit(50, "mm"),
  column_split = column_split,
  column_gap = unit(1.2, "mm"),
  top_annotation = top_annotation,
  bottom_annotation = bottom_annotation,
  show_column_names = FALSE,
  column_title = "Acropora millepora - Brunner et al. (2026) DEView",
  column_title_gp = gpar(fontsize = 12, fontface = "bold"),
  row_title = NULL,
  width = unit(212, "mm"),
  height = unit(101, "mm"),
  rect_gp = gpar(col = "#F7F7F7", lwd = 0.35),
  heatmap_legend_param = list(
    at = c(-4, -2, 0, 2, 4),
    labels = c("-4", "-2", "0", "2", "4"),
    title_gp = gpar(fontsize = 8),
    labels_gp = gpar(fontsize = 8),
    grid_width = unit(3.5, "mm"),
    legend_height = unit(28, "mm")
  )
)

pdf(pdf_path, width = 841 / 72, height = 500 / 72, useDingbats = FALSE)
draw(
  panel_b,
  heatmap_legend_side = "right",
  padding = unit(c(5, 3, 4, 8), "mm")
)
dev.off()
```
