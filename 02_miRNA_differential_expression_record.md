02 — miRNA differential expression and final plots
================

# Step 02 — miRNA differential expression and final plots

This step used the renamed miRNA table from Step 01, the simplified
miRNA count matrix, and the sample metadata to fit the final miRNA
limma-voom model. The same file also produced:

- Figure 3: miRNA MDS plot
- Figure 4: miRNA heatmap
- Figure S1: miRNA MDS plot including the removed outlier sample

For model-fitting details, see the [edgeR
documentation](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
and the [limma
documentation](https://bioconductor.org/packages/release/bioc/html/limma.html).
For the heatmap layout, see the [ComplexHeatmap
documentation](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Main inputs

- `miRdeep_clean.xlsx`
- `miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
- `metadataAD.csv`

## 1. Load counts and metadata

``` r
library(tidyverse)
library(readxl)
library(matrixStats)
library(ComplexHeatmap)
library(circlize)
library(edgeR)
library(limma)
library(ggrepel)
library(grid)
library(scales)
library(cowplot)

AD_data_all <- read_excel("miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx") |>
  column_to_rownames("miRNA") |>
  as.data.frame()

metaDataAD_all <- read_csv("metadataAD.csv", col_types = cols())
metaDataAD_all$st_num <- as.factor(metaDataAD_all$st_num)

metaDataAD_all1 <- as.data.frame(metaDataAD_all[, -1])
rownames(metaDataAD_all1) <- metaDataAD_all$new_name
metaDataAD_all <- metaDataAD_all1

idx <- match(colnames(AD_data_all), metaDataAD_all$names_on_HPC)
colnames(AD_data_all) <- rownames(metaDataAD_all)[idx]
```

## 2. Replace provisional miRDeep identifiers with the final names from Step 01

``` r
miRdeep_clean <- read_xlsx("miRdeep_clean.xlsx")

id_to_new <- setNames(
  miRdeep_clean$NewNameFinal,
  miRdeep_clean$`provisional id`
)

old_rn <- rownames(AD_data_all)
parts <- strsplit(old_rn, "_", fixed = TRUE)
# The count matrix keeps extra suffixes in the row names, so the first three fields
# are pulled out to recover the provisional miRDeep identifier used in Step 01.
base_id <- vapply(parts, function(x) paste(x[1:3], collapse = "_"), character(1))

keep <- base_id %in% names(id_to_new)
AD_data_all <- AD_data_all[keep, , drop = FALSE]
base_id <- base_id[keep]

new_rn <- unname(id_to_new[base_id])
new_rn <- make.unique(new_rn, sep = ".")
rownames(AD_data_all) <- new_rn
```

## 3. Remove the outlier sample from the final heatmap model

The final miRNA heatmap workflow removed sample `st_num24` before
fitting the final model.

``` r
metaDataAD_all_no24 <- dplyr::filter(metaDataAD_all, st_num != "24") |> droplevels()
# The final miRNA model was fit after removing sample 24, so the count matrix is
# reduced here before the limma workflow is run.
AD_data_all_no24 <- AD_data_all |> dplyr::select(rownames(metaDataAD_all_no24))
```

## 4. Fit the main miRNA model

``` r
design_all <- model.matrix(~0 + st_num, data = metaDataAD_all_no24)
colnames(design_all) <- make.names(colnames(design_all))

dge <- DGEList(counts = AD_data_all_no24)
keep <- filterByExpr(dge, design_all)
dge_kept <- dge[keep, , keep.lib.sizes = FALSE]
dge_norm <- calcNormFactors(dge_kept)

voom_obj <- voom(dge_norm, design_all, plot = FALSE)
fit <- lmFit(voom_obj, design_all)
efit <- eBayes(fit)
```

## 5. Fit the stage-to-stage contrasts with tank as the blocking factor

``` r
design_all2 <- model.matrix(~0 + st_num, data = metaDataAD_all_no24)
colnames(design_all2) <- make.names(colnames(design_all2))

dge <- DGEList(counts = AD_data_all_no24)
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
  st23_25 = st_num23 - st_num25,
  st25_26 = st_num25 - st_num26,
  st26_27 = st_num26 - st_num27,
  st27_29 = st_num27 - st_num29,
  st29_30 = st_num29 - st_num30,
  st30_31 = st_num30 - st_num31,
  st_31_0 = st_num31 - st_num0,
  levels = colnames(design_all2)
)

v2 <- voom(dge_norm, design_all2, plot = FALSE)
# Tank is treated as the blocking factor so stage contrasts are estimated after
# accounting for within-tank correlation.
dupCor <- duplicateCorrelation(v2, design_all2, block = metaDataAD_all_no24$tank)

vfit2 <- lmFit(
  v2,
  design_all2,
  block = metaDataAD_all_no24$tank,
  correlation = dupCor$consensus
)

contr.matrix <- -contr.matrix
vfit2 <- contrasts.fit(vfit2, contrasts = contr.matrix)
efit2 <- eBayes(vfit2)
```

## 6. Extract the significant set used for the final heatmap

``` r
ttcols_df <- function(tt) {
  tt |> rownames_to_column("miRNA") |>
    dplyr::select(miRNA, P.Value, adj.P.Val) |>
    data.frame()
}

efit_colnames <- colnames(efit)
miRNA_efit <- topTable(efit, number = 500) |> dplyr::select(efit_colnames)

F_test_sig <- topTable(efit2, number = Inf) |> ttcols_df()

# This F-test set is the shared significant miRNA set used for the final heatmap
# and then carried forward into the correlation analyses.
f_test_sigfor_heatmap <- subset(miRNA_efit, rownames(miRNA_efit) %in% F_test_sig$miRNA)
f_test_sigfor_heatmap_miRNA <- f_test_sigfor_heatmap

f_test_sigfor_heatmap_z <- (f_test_sigfor_heatmap - rowMeans(f_test_sigfor_heatmap)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap)))[row(f_test_sigfor_heatmap)]
```

## 7. Build the final miRNA heatmap

The code below keeps the main layout logic from the analysis file: stage
blocks, row-count annotation, row-label coloring for known versus novel
names, and manual row-group labeling.

``` r
AD_total_counts <- as.data.frame(rowSums(AD_data_all_no24))
total_counts_F_test_sig <- subset(AD_total_counts, rownames(AD_total_counts) %in% F_test_sig$miRNA)

total_counts_F_test_sig.sorted <- total_counts_F_test_sig[order(rownames(total_counts_F_test_sig)), , drop = FALSE]
f_test_sigfor_heatmap_z.sorted <- f_test_sigfor_heatmap_z[order(rownames(f_test_sigfor_heatmap_z)), , drop = FALSE]

un_tpf <- c(
  "0 h", "2 h", "5 h", "13 h", "23 h", "45 h", "69 h", "96 h", "102 h",
  "108 h", "114 h", "120 h", "126 h", "10 m", "25 m", "40 m", "70 m",
  "90 m", "120 m", "12 h", "24 h", "A"
)

un_stage <- c(
  "UO", "4C", "64C", "PC", "D", "EP", "LP", rep("SP", 2), rep("CSP", 4),
  rep("No set.", 2), rep("Some set. ", 2), rep("Only set.", 4), "Adult "
)

mat7 <- as.matrix(f_test_sigfor_heatmap_z.sorted)
split47 <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 8), "F")

row_cluster_colors7 <- c(
  "HI DEV" = "#2196F3",
  "HI SET" = "#E57373",
  "HI PLAN" = "#4CAF50"
)

top_cluster_colors7 <- c(
  "Development" = "#2196F3",
  "PL" = "#81C784",
  "Swimming Planulae" = "#4CAF50",
  "Introduced CCA 310 hpf" = "#E57373",
  "Ad" = "#D32F2F"
)

ha7top <- HeatmapAnnotation(
  block_name = anno_block(
    gp = gpar(fill = top_cluster_colors7),
    labels = c("Development", "PL", "Swimming Planulae", "Introduced CCA 310 hpf", "Ad"),
    labels_gp = gpar(col = "black", fontsize = 8)
  ),
  border = c(block_name = TRUE),
  show_legend = c(FALSE, TRUE)
)

ha7bot <- HeatmapAnnotation(
  hpf = 1:22,
  labels = anno_text(un_tpf, gp = gpar(fontsize = 8, fontface = "bold")),
  stage = anno_text(un_stage, gp = gpar(fontsize = 6)),
  col = list(hpf = colorRamp2(c(0, 22), c("white", "Purple"))),
  show_legend = c(FALSE, FALSE, FALSE),
  show_annotation_name = c(hpf = FALSE)
)

ha7right <- rowAnnotation(
  Reads = anno_barplot(total_counts_F_test_sig.sorted, subsetable = TRUE),
  gp = gpar(fontsize = 7)
)

row_names_vec7 <- rownames(mat7)
row_name_colors7 <- ifelse(grepl("mir_novel_7", row_names_vec7, fixed = TRUE), "black", "darkred")

set.seed(123)

heatmap6_capture_for7 <- Heatmap(
  mat7,
  name = "miRNA\nExpression",
  rect_gp = gpar(col = "white", lwd = 1),
  clustering_distance_rows = "pearson",
  cluster_columns = FALSE,
  show_row_names = TRUE,
  column_split = split47,
  top_annotation = ha7top,
  right_annotation = ha7right,
  row_km = 3,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7.5, col = row_name_colors7),
  row_names_max_width = max_text_width(rownames(mat7)),
  bottom_annotation = ha7bot
)

grDevices::pdf(NULL)
ht7_current <- draw(heatmap6_capture_for7)
grDevices::dev.off()

current_slices7 <- row_order(ht7_current)

# The first draw is used only to capture the row groups, which are then relabelled
# so the final heatmap keeps the same biological grouping each time it is rendered.
row_split_manual7 <- rep(NA_character_, nrow(mat7))
row_split_manual7[current_slices7[[1]]] <- "HI DEV"
row_split_manual7[current_slices7[[2]]] <- "HI SET"
row_split_manual7[current_slices7[[3]]] <- "HI PLAN"
row_split_manual7 <- factor(row_split_manual7, levels = c("HI DEV", "HI PLAN", "HI SET"))

ha7left <- rowAnnotation(
  block_name = anno_block(
    gp = gpar(fill = row_cluster_colors7[c("HI DEV", "HI PLAN", "HI SET")]),
    labels = c("HI DEV", "HI PLAN", "HI SET"),
    labels_gp = gpar(col = "black", fontsize = 10)
  )
)

heatmap7 <- Heatmap(
  mat7,
  name = "miRNA\nExpression",
  rect_gp = gpar(col = "white", lwd = 1),
  cluster_columns = FALSE,
  cluster_row_slices = FALSE,
  show_row_names = TRUE,
  column_split = split47,
  row_split = row_split_manual7,
  top_annotation = ha7top,
  left_annotation = ha7left,
  right_annotation = ha7right,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7.5, col = row_name_colors7),
  row_names_max_width = max_text_width(rownames(mat7)),
  bottom_annotation = ha7bot
)

draw(heatmap7)
```

![](record_only_files/figure-gfm/figure_04_miRNA_heatmap.png)

## 8. Build the MDS plots

The same workflow file also generated the MDS plots with and without the
removed outlier sample.

``` r
design_all_full <- model.matrix(~0 + st_num, data = metaDataAD_all)
colnames(design_all_full) <- make.names(colnames(design_all_full))

dge <- DGEList(counts = AD_data_all)
keep <- filterByExpr(dge, design_all_full)
dge_kept <- dge[keep, , keep.lib.sizes = FALSE]
dge_norm <- calcNormFactors(dge_kept)

voom_all <- voom(dge_norm, design_all_full, plot = FALSE)
voo_removed_batch_all <- removeBatchEffect(voom_all, metaDataAD_all$tank)

meta_plot <- data.frame(sample_id = rownames(metaDataAD_all), metaDataAD_all, check.names = FALSE) |>
  mutate(st_num_chr = as.character(st_num))

time_map <- c(
  "0" = "0 hpf", "2" = "2 hpf", "3" = "5 hpf", "4" = "13 hpf", "5" = "23 hpf",
  "6" = "45 hpf", "7" = "69 hpf", "8" = "96 hpf", "9" = "102 hpf", "10" = "108 hpf",
  "11" = "114 hpf", "12" = "120 hpf", "13" = "126 hpf", "21" = "10 m", "22" = "25 m",
  "23" = "40 m", "24" = "53 m", "25" = "68 m", "26" = "90 m", "27" = "120 m",
  "28" = "4 h", "29" = "12 h", "30" = "24 h", "31" = "AD"
)

mds_obj <- plotMDS(voo_removed_batch_all, plot = FALSE)

miRNA_mds_data <- data.frame(
  sample_id = colnames(voo_removed_batch_all),
  x = mds_obj$x,
  y = mds_obj$y,
  check.names = FALSE
) |>
  left_join(meta_plot, by = "sample_id") |>
  mutate(
    time_label = unname(time_map[st_num_chr]),
    cluster = case_when(
      st_num_chr %in% c("0", "2", "3", "4", "5") ~ "Dev",
      st_num_chr %in% c("6", "7") ~ "PL",
      st_num_chr %in% c("8", "9", "10", "11", "12", "13") ~ "Swim PL",
      st_num_chr %in% c("21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "31") ~ "Set",
      TRUE ~ NA_character_
    )
  )

ggplot(miRNA_mds_data, aes(x = x, y = y, color = time_label)) +
  geom_point(size = 3.6, show.legend = FALSE) +
  stat_ellipse(
    data = miRNA_mds_data |> filter(!is.na(cluster)),
    aes(group = cluster),
    colour = "grey50",
    level = 0.95,
    linewidth = 1,
    type = "norm",
    show.legend = FALSE
  ) +
  theme_bw()
```

![](record_only_files/figure-gfm/figure_03_miRNA_mds.png)

![](record_only_files/figure-gfm/figure_s01_miRNA_mds_with_outlier.png)
