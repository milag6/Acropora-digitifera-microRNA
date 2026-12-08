07 — positive correlation across all stages
================

This step uses the same join and matrix preparation as Step 05 to build the paired expression heatmaps for positive correlations across all stages in Figure S4.

For the target-prediction software and output format, see
[psRNATarget](https://www.zhaolab.org/psRNATarget/home) and its [help
page](https://www.zhaolab.org/psRNATarget/help). For the heatmap layout,
see the [ComplexHeatmap
documentation](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Main inputs

- `codex_stage1_objects_Ashley.rds` from Step 02
- `codex_stage2_objects.rds` from Step 04
- `acropora_STAR_gene_counts.rn.tsv`
- `codex_2026_x2_5_miRNA_targets_new_names_psRNATargetJob-1764822458633784.xlsx`
- `annotation_table.tsv`
- `protein_to_gene_using_gpff.xlsx`

## 1. Reuse the all-stage normalization and alignment of miRNA and RNA samples

The all-stage positive-correlation workflow uses the same matrix
preparation as Step 05: quantile-normalized miRNA counts, RNA replicate
averaging into the same stage labels, and the same target annotation
joins.

``` r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_RNA_SEQ_counts_for_corr <- AD_RNA_SEQ_counts
AD_RNA_SEQ_counts_for_corr$AD_42 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_107, AD_130, AD_153)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_43 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_108, AD_131, AD_154)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_44 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_109, AD_132, AD_155)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_46 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_111, AD_134, AD_157)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_47 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_112, AD_135, AD_158)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_48 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_113, AD_136, AD_159)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_49 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_115, AD_138, AD_161)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_50 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_117, AD_140, AD_163)), na.rm = TRUE)

# Later RNA replicates are averaged into the same stage labels used in the
# miRNA matrix before the positive-correlation scan is run.
AD_RNA_SEQ_counts_for_corr_use <- AD_RNA_SEQ_counts_for_corr |>
  dplyr::select(
    -AD_107, -AD_130, -AD_153,
    -AD_108, -AD_131, -AD_154,
    -AD_109, -AD_132, -AD_155,
    -AD_110, -AD_133, -AD_156,
    -AD_111, -AD_134, -AD_157,
    -AD_112, -AD_135, -AD_158,
    -AD_113, -AD_136, -AD_159,
    -AD_114, -AD_137, -AD_160,
    -AD_115, -AD_138, -AD_161,
    -AD_117, -AD_140, -AD_163
  )

AD_mRNA_norm <- normalize.quantiles(as.matrix(AD_RNA_SEQ_counts_for_corr_use), copy = TRUE)
rownames(AD_mRNA_norm) <- rownames(AD_RNA_SEQ_counts_for_corr_use)
colnames(AD_mRNA_norm) <- colnames(AD_RNA_SEQ_counts_for_corr_use)
AD_mRNA_norm <- as.matrix(as.data.frame(AD_mRNA_norm))

# Sample 24 was already removed from the miRNA model, so the miRNA matrix is
# trimmed here to the matching all-stage set used in the correlation scan.
AD_miRNA_norm <- AD_miRNA_norm |> dplyr::select(-AD_01, -AD_02, -AD_45)
AD_miRNA_norm <- as.matrix(AD_miRNA_norm)
```

## 2. Keep predicted pairs with positive correlation

The only key change from the negative-correlation step is the sign
filter: here the code keeps pairs with `stat >= 0.5`.

``` r
cor_function <- function(x) {
  row.pearson(AD_mRNA_norm, AD_miRNA_norm[x, ]) |>
    add_column(miRNA = rownames(AD_miRNA_norm)[x]) |>
    add_column(gene_name = rownames(AD_mRNA_norm)) |>
    add_column(pairnames = paste(rownames(AD_miRNA_norm)[x], rownames(AD_mRNA_norm), sep = "_")) |>
    add_column(exp_or_target = ifelse(
      paste(rownames(AD_miRNA_norm)[x], rownames(AD_mRNA_norm), sep = "_") %in% miRNA_targets$pairnames,
      "target", "not a target"
    )) |>
    subset(pval < 0.05) |>
    subset(stat >= 0.5) |>
    subset(exp_or_target != "not a target")
}

cor_dataframe_from_lapply_rbind <- do.call(rbind, lapply(seq_len(nrow(AD_miRNA_norm)), cor_function))
cor_dataframe_from_lapply_rbind <- na.omit(cor_dataframe_from_lapply_rbind)
```

## 3. Annotate the correlated targets and build the paired matrices

``` r
cor_dataframe_from_lapply_rbind_annotated <- cor_dataframe_from_lapply_rbind |>
  left_join(targets_annotated_AD, by = "pairnames") |>
  dplyr::select(
    miRNA, gene_name, pairnames, Cross.reference..GeneID., stat, pval, uniprot_id, ebp,
    Target_Desc., protein_nam_IRA, Protein.names, Gene.names, Organism, Target_Acc.
  ) |>
  distinct() |>
  mutate(
    new_rowname = ifelse(
      is.na(Protein.names) | Protein.names == "",
      paste0(Target_Acc., " ", Target_Desc.),
      paste0(Target_Acc., " ", Protein.names)
    )
  )

stage1_objects <- readRDS("codex_stage1_objects_Ashley.rds")
stage2_objects <- readRDS("codex_stage2_objects.rds")
miRNA_sig_names <- stage1_objects$F_test_sig_adj05$miRNA
mRNA_sig_names <- stage2_objects$F_test_sig_adj05$mRNA

f_test_sigfor_heatmap_miRNA_dev <- stage1_objects$f_test_sigfor_heatmap_miRNA
f_test_sigfor_heatmap_mRNA_dev <- stage2_objects$f_test_sigfor_heatmap_mRNA

f_test_sigfor_heatmap_miRNA_dev_z <- (f_test_sigfor_heatmap_miRNA_dev - rowMeans(f_test_sigfor_heatmap_miRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_miRNA_dev)))[row(f_test_sigfor_heatmap_miRNA_dev)]
f_test_sigfor_heatmap_mRNA_dev_z <- (f_test_sigfor_heatmap_mRNA_dev - rowMeans(f_test_sigfor_heatmap_mRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_mRNA_dev)))[row(f_test_sigfor_heatmap_mRNA_dev)]
```

## 4. Draw the all-stage positive-correlation heatmap

Black triangles mark features with a Benjamini–Hochberg adjusted differential-expression p-value below 0.05. The miRNA and mRNA panels use the lists from their respective models.

``` r
# Only one displayed row label per target gene is kept before the paired
# miRNA and mRNA matrices are assembled.
corr_miRNA_target <- cor_dataframe_from_lapply_rbind_annotated |>
  dplyr::select(miRNA, gene_name, new_rowname)
corr_miRNA_target_names <- corr_miRNA_target[!duplicated(corr_miRNA_target$gene_name), ]

AD_miRNA_norm_cor_only <- f_test_sigfor_heatmap_miRNA_dev_z |>
  as.data.frame() |>
  subset(rownames(f_test_sigfor_heatmap_miRNA_dev_z) %in% corr_miRNA_target_names$miRNA)

AD_mRNA_norm_cor_only <- f_test_sigfor_heatmap_mRNA_dev_z |>
  as.data.frame() |>
  subset(rownames(f_test_sigfor_heatmap_mRNA_dev_z) %in% corr_miRNA_target_names$gene_name)

rownames(AD_mRNA_norm_cor_only) -> AD_mRNA_norm_cor_only$gene_name
AD_mRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_mRNA_norm_cor_only, by = "gene_name") |>
  dplyr::select(-miRNA)

rownames(AD_miRNA_norm_cor_only) -> AD_miRNA_norm_cor_only$miRNA
AD_miRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_miRNA_norm_cor_only, by = "miRNA") |>
  dplyr::select(-gene_name)

miRNA_sig_by_row <- setNames(AD_miRNA_norm_cor_for_heatmap$miRNA %in% miRNA_sig_names, rownames(AD_miRNA_norm_cor_for_heatmap))
mRNA_sig_by_row <- setNames(AD_mRNA_norm_cor_for_heatmap$gene_name %in% mRNA_sig_names, rownames(AD_mRNA_norm_cor_for_heatmap))

AD_miRNA_norm_cor_for_heatmap1 <- AD_miRNA_norm_cor_for_heatmap |>
  dplyr::select(-miRNA, -new_rowname)
AD_mRNA_norm_cor_for_heatmap1 <- AD_mRNA_norm_cor_for_heatmap |>
  dplyr::select(-gene_name, -new_rowname)

miRNA_sig_plot <- ifelse(miRNA_sig_by_row[rownames(AD_miRNA_norm_cor_for_heatmap1)], 1, NA)
mRNA_sig_plot <- ifelse(mRNA_sig_by_row[rownames(AD_mRNA_norm_cor_for_heatmap1)], 1, NA)

ha_miRNA_sig <- rowAnnotation(
  DE = anno_points(
    miRNA_sig_plot,
    pch = 17,
    size = unit(1.4, "mm"),
    gp = gpar(col = "black"),
    axis = FALSE,
    ylim = c(0, 1)
  ),
  annotation_width = unit(2, "mm"),
  show_annotation_name = FALSE
)

ha_mRNA_sig <- rowAnnotation(
  DE = anno_points(
    mRNA_sig_plot,
    pch = 17,
    size = unit(1.4, "mm"),
    gp = gpar(col = "black"),
    axis = FALSE,
    ylim = c(0, 1)
  ),
  annotation_width = unit(2, "mm"),
  show_annotation_name = FALSE
)

# The final figure keeps the same paired layout as the negative-correlation
# plots, but for positively correlated target pairs.
heatmap_positive_all <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap1),
  name = "miRNA",
  right_annotation = ha_miRNA_sig
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap1),
  name = "mRNA",
  right_annotation = ha_mRNA_sig
)

draw(heatmap_positive_all)
```

![Figure S4](figures/figure_s04_positive_correlation_all_stages.png)
