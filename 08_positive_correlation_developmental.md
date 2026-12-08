08 — positive correlation in developmental stages
================

This step keeps positively correlated predicted target pairs from the pre-settlement correlation test. Figure 6 shows their expression across all sampled stages.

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

## 1. Restrict the matrices to the developmental-stage subset

This uses the same developmental matrix selection as the
negative-correlation developmental file: settlement and adult columns
are removed before the correlation scan.

``` r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_mRNA_norm <- normalize.quantiles(as.matrix(AD_RNA_SEQ_counts), copy = TRUE)
rownames(AD_mRNA_norm) <- rownames(AD_RNA_SEQ_counts)
colnames(AD_mRNA_norm) <- colnames(AD_RNA_SEQ_counts)
AD_mRNA_norm <- as.data.frame(AD_mRNA_norm)

# The developmental figure drops the later settlement and adult columns so only
# the earlier developmental progression is tested in this scan.
AD_miRNA_norm <- AD_miRNA_norm |>
  dplyr::select(-AD_01, -AD_02, -AD_42, -AD_43, -AD_44, -AD_45, -AD_46, -AD_47, -AD_48, -AD_49, -AD_50)

# The matching later RNA columns are removed for the same reason before the RNA
# matrix is aligned to the developmental miRNA subset.
AD_mRNA_norm <- AD_mRNA_norm |>
  dplyr::select(
    -AD_107, -AD_108, -AD_109, -AD_110, -AD_111, -AD_112, -AD_113, -AD_114, -AD_115, -AD_117,
    -AD_130, -AD_131, -AD_132, -AD_133, -AD_134, -AD_135, -AD_136, -AD_137, -AD_138, -AD_140,
    -AD_153, -AD_154, -AD_155, -AD_156, -AD_157, -AD_158, -AD_159, -AD_160, -AD_161, -AD_163
  )

AD_mRNA_norm <- as.matrix(AD_mRNA_norm)
AD_miRNA_norm <- as.matrix(AD_miRNA_norm)
```

## 2. Keep developmental predicted pairs with positive correlation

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

## 3. Annotate targets and build the paired developmental matrices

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

## 4. Draw the developmental positive-correlation heatmap

Black triangles mark features with a Benjamini–Hochberg adjusted differential-expression p-value below 0.05. The miRNA and mRNA panels use the lists from their respective models.

``` r
# Only one displayed label per target gene is kept before the paired matrices
# are assembled for the final developmental heatmap.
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

# The final figure keeps the paired layout used in the paper: miRNAs on the
# left and their predicted positively correlated targets on the right.
heatmap_positive_development <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap1),
  name = "miRNA",
  right_annotation = ha_miRNA_sig
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap1),
  name = "mRNA",
  right_annotation = ha_mRNA_sig
)

draw(heatmap_positive_development)
```

![Figure 6](figures/figure_06_positive_correlation_developmental.png)
