# Step 06 — Positive correlation across all stages

This step uses the same join and matrix-preparation framework as Step 04, but keeps predicted miRNA-target pairs with positive correlation across all stages. This produced the supplementary positive-correlation figure.

## Main inputs

- significant miRNA matrix from Step 02
- significant mRNA matrix from Step 03
- `workflow_files/rna_seq/rna_gene_counts.tsv`
- `workflow_files/targets/miRNA_target_predictions.xlsx`
- `workflow_files/annotation/protein_annotation_lookup.tsv`
- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`

## 1. Reuse the all-stage matrix preparation

The all-stage positive-correlation workflow uses the same normalization and sample alignment as Step 04.

```r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_RNA_SEQ_counts_for_corr <- AD_RNA_SEQ_counts
# Later RNA replicates were averaged into the same stage labels used by the
# miRNA matrix before the positive-correlation scan was run.
AD_RNA_SEQ_counts_for_corr$AD_42 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_107, AD_130, AD_153)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_43 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_108, AD_131, AD_154)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_44 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_109, AD_132, AD_155)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_46 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_111, AD_134, AD_157)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_47 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_112, AD_135, AD_158)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_48 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_113, AD_136, AD_159)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_49 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_115, AD_138, AD_161)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_50 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_117, AD_140, AD_163)), na.rm = TRUE)

# The original replicate columns are dropped once the stage-level averages have
# been created so the RNA matrix matches the miRNA stage design.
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

AD_miRNA_norm <- AD_miRNA_norm |> dplyr::select(-AD_01, -AD_02, -AD_45)
AD_miRNA_norm <- as.matrix(AD_miRNA_norm)
```

## 2. Keep predicted pairs with positive correlation

The key change from the negative-correlation file is the sign filter: here the code keeps pairs with `stat >= 0.5`.

```r
# Each miRNA is tested against all mRNAs, then only predicted targets that pass
# the positive-correlation cutoff are kept.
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

cor_dataframe_from_lapply_rbind <- do.call(rbind, lapply(1:157, cor_function))
cor_dataframe_from_lapply_rbind <- na.omit(cor_dataframe_from_lapply_rbind)
```

## 3. Build the positive all-stage paired matrices

```r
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

f_test_sigfor_heatmap_miRNA_dev <- f_test_sigfor_heatmap_miRNA
f_test_sigfor_heatmap_mRNA_dev <- f_test_sigfor_heatmap_mRNA

f_test_sigfor_heatmap_miRNA_dev_z <- (f_test_sigfor_heatmap_miRNA_dev - rowMeans(f_test_sigfor_heatmap_miRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_miRNA_dev)))[row(f_test_sigfor_heatmap_miRNA_dev)]
f_test_sigfor_heatmap_mRNA_dev_z <- (f_test_sigfor_heatmap_mRNA_dev - rowMeans(f_test_sigfor_heatmap_mRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_mRNA_dev)))[row(f_test_sigfor_heatmap_mRNA_dev)]

corr_miRNA_target <- cor_dataframe_from_lapply_rbind_annotated |>
  dplyr::select(miRNA, gene_name, new_rowname)
# The z-scored significant matrices are then trimmed down to only the predicted
# miRNA-target pairs that survived the scan.
corr_miRNA_target_names <- corr_miRNA_target[!duplicated(corr_miRNA_target$gene_name), ]
```

## 4. Build the final all-stage positive-correlation heatmap

```r
AD_miRNA_norm_cor_only <- f_test_sigfor_heatmap_miRNA_dev_z |>
  as.data.frame() |>
  subset(rownames(f_test_sigfor_heatmap_miRNA_dev_z) %in% corr_miRNA_target_names$miRNA)

AD_mRNA_norm_cor_only <- f_test_sigfor_heatmap_mRNA_dev_z |>
  as.data.frame() |>
  subset(rownames(f_test_sigfor_heatmap_mRNA_dev_z) %in% corr_miRNA_target_names$gene_name)

rownames(AD_mRNA_norm_cor_only) -> AD_mRNA_norm_cor_only$gene_name
AD_mRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_mRNA_norm_cor_only, by = "gene_name") |>
  dplyr::select(-miRNA, -gene_name)

rownames(AD_miRNA_norm_cor_only) -> AD_miRNA_norm_cor_only$miRNA
AD_miRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_miRNA_norm_cor_only, by = "miRNA") |>
  dplyr::select(-gene_name)

split_corr_miRNA <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 8), "F")
split_corr_mRNA <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 10))

ha_corr_top_miRNA <- HeatmapAnnotation(
  block_name = anno_block(
    gp = gpar(fill = 1:6),
    labels = c("Developement", "PL", "Swimming Planulae", "Introduced CCA 310 hpf", "Ad"),
    labels_gp = gpar(col = "white", fontsize = 8)
  ),
  border = c(block_name = TRUE),
  show_legend = c(FALSE, TRUE)
)

ha_corr_top_mRNA <- HeatmapAnnotation(
  block_name = anno_block(
    gp = gpar(fill = 1:6),
    labels = c("Developement", "EP", "Swimming Planulae", "Introduced CCA 310 hpf"),
    labels_gp = gpar(col = "white", fontsize = 8)
  ),
  border = c(block_name = TRUE),
  show_legend = c(FALSE, TRUE)
)

ha_corr_right1 <- rowAnnotation(miRNA = corr_miRNA_target_names$miRNA)
ha_corr_right2 <- rowAnnotation(target = corr_miRNA_target_names$gene_name)

heatmap_positive_all <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap |> dplyr::select(-miRNA, -new_rowname)),
  name = "miRNA",
  column_split = split_corr_miRNA,
  top_annotation = ha_corr_top_miRNA,
  right_annotation = ha_corr_right1,
  show_column_names = FALSE
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap |> dplyr::select(-new_rowname)),
  name = "mRNA",
  column_split = split_corr_mRNA,
  top_annotation = ha_corr_top_mRNA,
  right_annotation = ha_corr_right2,
  show_column_names = FALSE
)

draw(heatmap_positive_all)
```

![](record_only_files/figure-gfm/figure_s03_positive_correlation_all_stages.png)
