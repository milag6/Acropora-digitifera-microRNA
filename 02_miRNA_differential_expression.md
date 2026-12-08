# 02 — miRNA differential expression and final plots

This step used the final miRNA names from Step 01, the updated miRNA
count matrix, and the sample metadata to fit the miRNA limma-voom model.

- Figure 3: miRNA MDS plot
- Figure 4: miRNA heatmap
- Figure S2: miRNA MDS plot including the 53-minute sample
- Table S5: differential-expression status and adjusted p-value for each
  miRNA

For model-fitting details, see the [edgeR
documentation](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
and the [limma
documentation](https://bioconductor.org/packages/release/bioc/html/limma.html).
For the heatmap layout, see the [ComplexHeatmap
documentation](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Main inputs

- `dependencies/codex_miRdeep_clean_Ashley.xlsx`
- `dependencies/codex_miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
- `dependencies/codex_metadataAD.csv`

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

AD_data_all <- read_excel("dependencies/codex_miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx") |>
  column_to_rownames("miRNA") |>
  as.data.frame()

metaDataAD_all <- read_csv("dependencies/codex_metadataAD.csv", col_types = cols())
metaDataAD_all$st_num <- as.factor(metaDataAD_all$st_num)

metaDataAD_all1 <- as.data.frame(metaDataAD_all[, -1])
rownames(metaDataAD_all1) <- metaDataAD_all$new_name
metaDataAD_all <- metaDataAD_all1

idx <- match(colnames(AD_data_all), metaDataAD_all$names_on_HPC)
colnames(AD_data_all) <- rownames(metaDataAD_all)[idx]
```

## 2. Replace provisional miRDeep identifiers with the final names from Step 01

``` r
miRdeep_clean <- read_xlsx("dependencies/codex_miRdeep_clean_Ashley.xlsx")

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

The 53-minute settlement sample (`st_num24`) was excluded from the
differential-expression model.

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
# Tank is used as a blocking factor so samples from the same tank are not
# treated as independent in the stage-contrast model.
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

## 6. Test differential expression

Of 159 miRNAs, 133 passed the expression filter and were retained in the
heatmap. Of those tested, 99 were significant at a Benjamini–Hochberg
adjusted p-value below 0.05.

``` r
ttcols_df <- function(tt) {
  tt |> rownames_to_column("miRNA") |>
    dplyr::select(miRNA, P.Value, adj.P.Val) |>
    data.frame()
}

efit_colnames <- colnames(efit)
miRNA_efit <- topTable(efit, number = 500) |> dplyr::select(efit_colnames)

F_test_sig <- topTable(efit2, number = Inf) |> ttcols_df()
F_test_sig_adj05 <- F_test_sig[F_test_sig$adj.P.Val < 0.05, , drop = FALSE]

f_test_sigfor_heatmap <- subset(miRNA_efit, rownames(miRNA_efit) %in% F_test_sig$miRNA)
f_test_sigfor_heatmap_miRNA <- f_test_sigfor_heatmap

f_test_sigfor_heatmap_z <- (f_test_sigfor_heatmap - rowMeans(f_test_sigfor_heatmap)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap)))[row(f_test_sigfor_heatmap)]
```

### Table S5

The submitted workbook is in [dependencies/Table
S5.xlsx](dependencies/Table%20S5.xlsx).

``` r
all_ids <- rownames(AD_data_all)
tested <- F_test_sig
significant <- F_test_sig_adj05$miRNA

p_lookup <- setNames(tested$adj.P.Val, tested$miRNA)
status <- ifelse(
  all_ids %in% significant,
  "Differentially_expressed",
  ifelse(all_ids %in% tested$miRNA,
         "Not_differentially_expressed",
         "Filtered_out_low_counts")
)
adj <- unname(p_lookup[all_ids])
adj[status == "Filtered_out_low_counts"] <- NA_real_
s5_new <- data.frame(miRNA = all_ids, status = status, adj.P.Val = adj,
                     check.names = FALSE)
```

## 7. Build the final miRNA heatmap

Figure 4 shows all tested miRNAs. Black triangles mark the 99 miRNAs
with a Benjamini–Hochberg adjusted p-value below 0.05.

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

row_names_vec7 <- rownames(mat7)

de_marker7 <- row_names_vec7 %in% F_test_sig_adj05$miRNA
de_marker_plot7 <- ifelse(de_marker7, 1, NA)

ha7right <- rowAnnotation(
  Reads = anno_barplot(total_counts_F_test_sig.sorted, subsetable = TRUE),
  DE = anno_points(
    de_marker_plot7,
    pch = 17,
    size = unit(1.8, "mm"),
    gp = gpar(col = "black"),
    axis = FALSE,
    ylim = c(0, 1)
  ),
  gp = gpar(fontsize = 7),
  annotation_width = unit.c(unit(12, "mm"), unit(3, "mm")),
  show_annotation_name = c(Reads = TRUE, DE = FALSE)
)

row_name_colors7 <- ifelse(
  grepl("mir_novel_7", row_names_vec7, fixed = TRUE),
  "black",
  "darkred"
)

set.seed(123)

heatmap6_capture_for7 <- Heatmap(
  mat7,
  name = "miRNA\nRow Z-score",
  rect_gp = gpar(col = "white", lwd = 1),
  clustering_distance_rows = "pearson",
  column_title = "Stages",
  row_title = "Expression Level",
  column_title_side = "bottom",
  row_title_rot = 90,
  cluster_column_slices = FALSE,
  cluster_columns = FALSE,
  show_row_names = TRUE,
  column_split = split47,
  top_annotation = ha7top,
  right_annotation = ha7right,
  row_km = 3,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7, col = row_name_colors7),
  row_names_max_width = max_text_width(rownames(mat7)),
  bottom_annotation = ha7bot
)

grDevices::pdf(NULL)
ht7_current <- draw(heatmap6_capture_for7)
grDevices::dev.off()

current_slices7 <- row_order(ht7_current)

stage_group7 <- c(
  rep("DEV", 5),
  rep("PLAN", 8),
  rep("SET", 9)
)

slice_scores7 <- data.frame(
  slice = seq_along(current_slices7),
  HI_DEV = sapply(current_slices7, function(x) mean(mat7[x, stage_group7 == "DEV", drop = FALSE])),
  HI_PLAN = sapply(current_slices7, function(x) mean(mat7[x, stage_group7 == "PLAN", drop = FALSE])),
  HI_SET = sapply(current_slices7, function(x) mean(mat7[x, stage_group7 == "SET", drop = FALSE]))
)

label_permutations7 <- rbind(
  c("HI DEV", "HI PLAN", "HI SET"),
  c("HI DEV", "HI SET", "HI PLAN"),
  c("HI PLAN", "HI DEV", "HI SET"),
  c("HI PLAN", "HI SET", "HI DEV"),
  c("HI SET", "HI DEV", "HI PLAN"),
  c("HI SET", "HI PLAN", "HI DEV")
)

permutation_scores7 <- rep(NA_real_, nrow(label_permutations7))

for (p in seq_len(nrow(label_permutations7))) {
  this_score <- 0

  for (slice_i in seq_along(current_slices7)) {
    this_label <- label_permutations7[p, slice_i]
    this_col <- c("HI DEV" = "HI_DEV", "HI PLAN" = "HI_PLAN", "HI SET" = "HI_SET")[this_label]
    this_score <- this_score + slice_scores7[slice_i, this_col]
  }

  permutation_scores7[p] <- this_score
}

slice_labels7 <- label_permutations7[which.max(permutation_scores7), ]

row_split_manual7 <- rep(NA_character_, nrow(mat7))

for (slice_i in seq_along(current_slices7)) {
  row_split_manual7[current_slices7[[slice_i]]] <- slice_labels7[slice_i]
}

row_split_manual7 <- factor(
  row_split_manual7,
  levels = c("HI DEV", "HI PLAN", "HI SET")
)

ha7left <- rowAnnotation(
  block_name = anno_block(
    gp = gpar(fill = row_cluster_colors7[c("HI DEV", "HI PLAN", "HI SET")]),
    labels = c("HI DEV", "HI PLAN", "HI SET"),
    labels_gp = gpar(col = "black", fontsize = 10)
  )
)

heatmap7 <- Heatmap(
  mat7,
  name = "miRNA\nRow Z-score",
  rect_gp = gpar(col = "white", lwd = 1),
  column_title = "Stages",
  row_title = "Expression Level",
  column_title_side = "bottom",
  row_title_rot = 90,
  cluster_column_slices = FALSE,
  cluster_columns = FALSE,
  cluster_row_slices = FALSE,
  show_row_names = TRUE,
  column_split = split47,
  row_split = row_split_manual7,
  top_annotation = ha7top,
  left_annotation = ha7left,
  right_annotation = ha7right,
  show_column_names = FALSE,
  row_names_gp = gpar(fontsize = 7, col = row_name_colors7),
  row_names_max_width = max_text_width(rownames(mat7)),
  bottom_annotation = ha7bot
)


draw(heatmap7, padding = unit(c(5, 2, 5, 2), "mm"))
```

![](figures/figure_04_miRNA_heatmap.png)

## 8. Build the MDS plots

Figure 3 excludes the 53-minute sample. Figure S2 includes it.

``` r
design_all <- model.matrix(~0 + st_num, data = metaDataAD_all)
colnames(design_all) <- make.names(colnames(design_all))

dge <- DGEList(counts = AD_data_all)
keep <- filterByExpr(dge, design_all)
dge_kept <- dge[keep, , keep.lib.sizes = FALSE]
dge_norm <- calcNormFactors(dge_kept)

voom_all <- voom(dge_norm, design_all, plot = FALSE)
voo_removed_batch_all <- removeBatchEffect(voom_all, metaDataAD_all$tank)

meta_plot <- data.frame(
  sample_id = rownames(metaDataAD_all),
  metaDataAD_all,
  check.names = FALSE
) %>%
  mutate(
    st_num_chr = as.character(st_num)
  )

time_map <- c(
  "0"  = "0 hpf",
  "2"  = "2 hpf",
  "3"  = "5 hpf",
  "4"  = "13 hpf",
  "5"  = "23 hpf",
  "6"  = "45 hpf",
  "7"  = "69 hpf",
  "8"  = "96 hpf",
  "9"  = "102 hpf",
  "10" = "108 hpf",
  "11" = "114 hpf",
  "12" = "120 hpf",
  "13" = "126 hpf",
  "21" = "10 m",
  "22" = "25 m",
  "23" = "40 m",
  "24" = "53 m",
  "25" = "68 m",
  "26" = "90 m",
  "27" = "120 m",
  "28" = "4 h",
  "29" = "12 h",
  "30" = "24 h",
  "31" = "AD"
)

time_order <- unname(time_map)

time_cols <- colorRampPalette(
  c("#1B2A7A", "#1D4E89", "#146C94", "#0F8B8D", "#2E7D32", "#6D8F00", "#A05A00", "#C75100", "#D73027")
)(length(time_order))
names(time_cols) <- time_order

custom_colors_ellipses <- c(
  "Dev" = "#2196F3",
  "PL" = "#81C784",
  "Swim PL" = "#4CAF50",
  "Set" = "#E57373"
)

mds_obj <- plotMDS(voo_removed_batch_all, plot = FALSE)

miRNA_mds_data <- data.frame(
  sample_id = colnames(voo_removed_batch_all),
  x = mds_obj$x,
  y = mds_obj$y,
  check.names = FALSE
) %>%
  left_join(meta_plot, by = "sample_id") %>%
  mutate(
    time_label = unname(time_map[st_num_chr]),
    time_label = factor(time_label, levels = time_order),
    point_label = paste0(time_label, " ", tank),
    cluster = case_when(
      st_num_chr %in% c("0", "2", "3", "4", "5") ~ "Dev",
      st_num_chr %in% c("6", "7") ~ "PL",
      st_num_chr %in% c("8", "9", "10", "11", "12", "13") ~ "Swim PL",
      st_num_chr %in% c("21", "22", "23", "24", "25", "26", "27", "28", "29", "30", "31") ~ "Set",
      TRUE ~ NA_character_
    )
  )

mds_plot_data <- data.frame(x = mds_obj$x, y = mds_obj$y) %>% cbind(metaDataAD_all)

miRNA_mds_data$cluster <- factor(miRNA_mds_data$cluster, levels = c("Dev", "PL", "Swim PL", "Set"))

cluster_centers_with53 <- miRNA_mds_data %>%
  filter(!is.na(cluster)) %>%
  group_by(cluster) %>%
  summarise(center_x = mean(x), center_y = mean(y), .groups = "drop") %>%
  mutate(
    center_x = case_when(
      cluster == "Dev" ~ center_x + 0.18,
      cluster == "PL" ~ center_x + 0.10,
      cluster == "Swim PL" ~ center_x - 0.22,
      cluster == "Set" ~ center_x + 0.18,
      TRUE ~ center_x
    ),
    center_y = case_when(
      cluster == "Dev" ~ center_y + 0.18,
      cluster == "PL" ~ center_y + 0.22,
      cluster == "Swim PL" ~ center_y + 0.02,
      cluster == "Set" ~ center_y + 0.18,
      TRUE ~ center_y
    )
  )

miRNA_mds_plot_with53 <- ggplot(miRNA_mds_data, aes(x = x, y = y, color = time_label)) +
  geom_point(size = 3.6, show.legend = FALSE) +
  stat_ellipse(
    data = miRNA_mds_data %>% filter(!is.na(cluster)),
    aes(group = cluster),
    colour = "grey50",
    level = 0.95,
    linetype = "solid",
    linewidth = 1,
    type = "norm",
    show.legend = FALSE
  ) +
  geom_label(
    data = cluster_centers_with53,
    aes(x = center_x, y = center_y, label = cluster, fill = cluster),
    color = "darkblue",
    size = 5,
    fontface = "bold",
    inherit.aes = FALSE,
    label.size = 0.2,
    label.r = unit(0.2, "lines"),
    show.legend = FALSE
  ) +
  geom_label_repel(
    aes(label = point_label),
    fill = alpha("white", 0.80),
    label.size = 0.18,
    label.r = unit(0.12, "lines"),
    label.padding = unit(0.08, "lines"),
    box.padding = 0.45,
    point.padding = 0.22,
    segment.color = "grey60",
    segment.size = 0.28,
    min.segment.length = 0,
    force = 3,
    force_pull = 0.5,
    max.overlaps = Inf,
    size = 2.5,
    fontface = "bold",
    seed = 1,
    show.legend = FALSE
  ) +
  scale_color_manual(values = time_cols, drop = FALSE) +
  scale_fill_manual(values = custom_colors_ellipses, drop = FALSE) +
  xlab("Leading logFC dim 1") +
  ylab("Leading logFC dim 2") +
  cowplot::theme_minimal_grid() +
  theme(
    legend.position = "none"
  )

meta_plot_no53 <- meta_plot %>%
  filter(st_num_chr != "24")

AD_data_all_no53 <- AD_data_all %>%
  dplyr::select(all_of(meta_plot_no53$sample_id))

design_all_no53 <- model.matrix(~0 + st_num, data = meta_plot_no53)
colnames(design_all_no53) <- make.names(colnames(design_all_no53))

dge_no53 <- DGEList(counts = AD_data_all_no53)
keep_no53 <- filterByExpr(dge_no53, design_all_no53)
dge_kept_no53 <- dge_no53[keep_no53, , keep.lib.sizes = FALSE]
dge_norm_no53 <- calcNormFactors(dge_kept_no53)

voom_all_no53 <- voom(dge_norm_no53, design_all_no53, plot = FALSE)
voo_removed_batch_all_no53 <- removeBatchEffect(voom_all_no53, meta_plot_no53$tank)

mds_obj_no53 <- plotMDS(voo_removed_batch_all_no53, plot = FALSE)

miRNA_mds_data_no53 <- data.frame(
  sample_id = colnames(voo_removed_batch_all_no53),
  x = mds_obj_no53$x,
  y = mds_obj_no53$y,
  check.names = FALSE
) %>%
  left_join(meta_plot_no53, by = "sample_id") %>%
  mutate(
    time_label = unname(time_map[st_num_chr]),
    time_label = factor(time_label, levels = time_order),
    point_label = paste0(time_label, " ", tank),
    cluster = case_when(
      st_num_chr %in% c("0", "2", "3", "4", "5") ~ "Dev",
      st_num_chr %in% c("6", "7") ~ "PL",
      st_num_chr %in% c("8", "9", "10", "11", "12", "13") ~ "Swim PL",
      st_num_chr %in% c("21", "22", "23", "25", "26", "27", "28", "29", "30", "31") ~ "Set",
      TRUE ~ NA_character_
    )
  )

miRNA_mds_data_no53$cluster <- factor(miRNA_mds_data_no53$cluster, levels = c("Dev", "PL", "Swim PL", "Set"))

cluster_centers_no53 <- miRNA_mds_data_no53 %>%
  filter(!is.na(cluster)) %>%
  group_by(cluster) %>%
  summarise(center_x = mean(x), center_y = mean(y), .groups = "drop") %>%
  mutate(
    center_x = case_when(
      cluster == "Dev" ~ 1.72,
      cluster == "PL" ~ -1.72,
      cluster == "Swim PL" ~ -1.72,
      cluster == "Set" ~ 0.35,
      TRUE ~ center_x
    ),
    center_y = case_when(
      cluster == "Dev" ~ 0.72,
      cluster == "PL" ~ 0.68,
      cluster == "Swim PL" ~ -0.78,
      cluster == "Set" ~ -1.15,
      TRUE ~ center_y
    )
  )

miRNA_mds_plot_no53 <- ggplot(miRNA_mds_data_no53, aes(x = x, y = y, color = time_label)) +
  geom_point(size = 3.6, show.legend = FALSE) +
  stat_ellipse(
    data = miRNA_mds_data_no53 %>% filter(!is.na(cluster)),
    aes(group = cluster),
    colour = "grey50",
    level = 0.95,
    linetype = "solid",
    linewidth = 1,
    type = "norm",
    show.legend = FALSE
  ) +
  geom_label(
    data = cluster_centers_no53,
    aes(x = center_x, y = center_y, label = cluster, fill = cluster),
    color = "darkblue",
    size = 5,
    fontface = "bold",
    inherit.aes = FALSE,
    label.size = 0.2,
    label.r = unit(0.2, "lines"),
    show.legend = FALSE
  ) +
  geom_label_repel(
    aes(label = point_label),
    fill = alpha("white", 0.80),
    label.size = 0.18,
    label.r = unit(0.12, "lines"),
    label.padding = unit(0.08, "lines"),
    box.padding = 0.45,
    point.padding = 0.22,
    segment.color = "grey60",
    segment.size = 0.28,
    min.segment.length = 0,
    force = 3,
    force_pull = 0.5,
    max.overlaps = Inf,
    size = 2.5,
    fontface = "bold",
    seed = 1,
    show.legend = FALSE
  ) +
  scale_color_manual(values = time_cols, drop = FALSE) +
  scale_fill_manual(values = custom_colors_ellipses, drop = FALSE) +
  xlab("Leading logFC dim 1") +
  ylab("Leading logFC dim 2") +
  cowplot::theme_minimal_grid() +
  theme(
    legend.position = "none"
  )

miRNA_mds_plot_with53
miRNA_mds_plot_no53
```

![](figures/figure_03_miRNA_mds.png)

![](figures/figure_s02_miRNA_mds_with_outlier.png)

## Save the miRNA results for the correlation analysis

``` r
saveRDS(
  list(
    AD_data_all = AD_data_all,
    metaDataAD_all = metaDataAD_all,
    mds_plot_data = mds_plot_data,
    f_test_sigfor_heatmap_miRNA = f_test_sigfor_heatmap_miRNA,
    F_test_sig = F_test_sig,
    F_test_sig_adj05 = F_test_sig_adj05
  ),
  file = "codex_stage1_objects_Ashley.rds"
)
```
