# Step 05 — Negative correlation in developmental stages

This step uses the same target-prediction and annotation workflow as Step 04, but restricts the matrices to the developmental-stage comparison used for the main negative-correlation figure in the paper.

## Main inputs

- significant miRNA matrix from Step 02
- significant mRNA matrix from Step 03
- `workflow_files/rna_seq/rna_gene_counts.tsv`
- `workflow_files/targets/miRNA_target_predictions.xlsx`
- `workflow_files/annotation/protein_annotation_lookup.tsv`
- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`

## 1. Normalize the developmental-stage subset

```r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_mRNA_norm <- normalize.quantiles(as.matrix(AD_RNA_SEQ_counts), copy = TRUE)
rownames(AD_mRNA_norm) <- rownames(AD_RNA_SEQ_counts)
colnames(AD_mRNA_norm) <- colnames(AD_RNA_SEQ_counts)
AD_mRNA_norm <- as.data.frame(AD_mRNA_norm)

# The developmental version keeps only the early-stage columns used in the main
# paper figure and drops the later stages from both matrices.
AD_miRNA_norm <- AD_miRNA_norm |>
  dplyr::select(-AD_01, -AD_02, -AD_42, -AD_43, -AD_44, -AD_45, -AD_46, -AD_47, -AD_48, -AD_49, -AD_50)

AD_mRNA_norm <- AD_mRNA_norm |>
  dplyr::select(
    -AD_107, -AD_108, -AD_109, -AD_110, -AD_111, -AD_112, -AD_113, -AD_114, -AD_115, -AD_117,
    -AD_130, -AD_131, -AD_132, -AD_133, -AD_134, -AD_135, -AD_136, -AD_137, -AD_138, -AD_140,
    -AD_153, -AD_154, -AD_155, -AD_156, -AD_157, -AD_158, -AD_159, -AD_160, -AD_161, -AD_163
  )

AD_mRNA_norm <- as.matrix(AD_mRNA_norm)
AD_miRNA_norm <- as.matrix(AD_miRNA_norm)
```

## 2. Keep developmental predicted pairs with negative correlation

```r
# Each miRNA is tested against all mRNAs, then only predicted targets that pass
# the developmental negative-correlation cutoff are kept.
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
    subset(stat <= -0.5) |>
    subset(exp_or_target != "not a target")
}

cor_dataframe_from_lapply_rbind <- do.call(rbind, lapply(1:157, cor_function))
cor_dataframe_from_lapply_rbind <- na.omit(cor_dataframe_from_lapply_rbind)
```

## 3. Build the developmental paired matrices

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
# Only the predicted pairs that survived the scan are carried into the paired
# developmental heatmap matrices.
corr_miRNA_target_names <- corr_miRNA_target[!duplicated(corr_miRNA_target$gene_name), ]
```

## 4. Build the developmental negative-correlation heatmap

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

split_corr <- c(rep("B", 5), rep("C", 2), rep("D", 6))

ha_corr_top <- HeatmapAnnotation(
  block_name = anno_block(
    gp = gpar(fill = 1:6),
    labels = c("Developement", "PL", "Swimming Planulae"),
    labels_gp = gpar(col = "white", fontsize = 8)
  ),
  border = c(block_name = TRUE),
  show_legend = c(FALSE, TRUE)
)

ha_corr_right1 <- rowAnnotation(miRNA = corr_miRNA_target_names$miRNA)
ha_corr_right2 <- rowAnnotation(target = corr_miRNA_target_names$gene_name)

heatmap_negative_development <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap |> dplyr::select(-miRNA, -new_rowname)),
  name = "miRNA",
  column_split = split_corr,
  top_annotation = ha_corr_top,
  right_annotation = ha_corr_right1,
  show_column_names = FALSE
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap |> dplyr::select(-new_rowname)),
  name = "mRNA",
  column_split = split_corr,
  top_annotation = ha_corr_top,
  right_annotation = ha_corr_right2,
  show_column_names = FALSE
)

draw(heatmap_negative_development)
```

![](record_only_files/figure-gfm/figure_05_negative_correlation_developmental.png)
