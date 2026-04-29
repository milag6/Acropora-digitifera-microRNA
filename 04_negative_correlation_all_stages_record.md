# Step 04 — Negative correlation across all stages

This step combines the significant miRNA set from Step 02, the significant mRNA set from Step 03, and the target-prediction tables. It keeps predicted miRNA-target pairs with negative correlation across all stages and builds the supplementary all-stage negative-correlation heatmap.

## Main inputs

- significant miRNA matrix from Step 02
- significant mRNA matrix from Step 03
- `workflow_files/rna_seq/rna_gene_counts.tsv`
- `workflow_files/targets/miRNA_target_predictions.xlsx`
- `workflow_files/annotation/protein_annotation_lookup.tsv`
- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`

## 1. Load the target-prediction and annotation tables

```r
library(tidyverse)
library(matrixStats)
library(readxl)
library(preprocessCore)
library(HybridMTest)
library(ComplexHeatmap)
library(circlize)

AD_miRNA <- AD_data_all |> as.data.frame()

acropora_STAR_gene_counts <- read.delim("workflow_files/rna_seq/rna_gene_counts.tsv")
AD_RNA_SEQ_counts <- acropora_STAR_gene_counts |>
  column_to_rownames("Sample") |>
  as.data.frame()
AD_RNA_SEQ_counts <- AD_RNA_SEQ_counts[-c(1, 2, 3, 4), ]

annotation_table <- read.delim("workflow_files/annotation/protein_annotation_lookup.tsv")
targets <- read_excel("workflow_files/targets/miRNA_target_predictions.xlsx")
protein_to_gene <- read_excel("workflow_files/annotation/protein_to_transcript_lookup.xlsx")

targets_WITH_PROT_NAME <- targets |>
  left_join(protein_to_gene |> rename(Target_Acc. = coded_by))

targets_annotated_AD <- targets_WITH_PROT_NAME |>
  left_join(annotation_table |> rename(protein_nam_IRA = adi_id))

miRNA_targets <- targets_annotated_AD |>
  dplyr::select(miRNA_Acc., Target_Acc., Expectation)

miRNA_targets$pairnames <- paste(miRNA_targets$miRNA_Acc., miRNA_targets$Target_Acc., sep = "_")
targets_annotated_AD$pairnames <- paste(targets_annotated_AD$miRNA_Acc., targets_annotated_AD$Target_Acc., sep = "_")
```

## 2. Normalize the miRNA and RNA matrices for the all-stage correlation scan

In the all-stage version, the RNA replicates from the later stages were averaged into the same stage labels used by the miRNA data before the correlation step.

```r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_RNA_SEQ_counts_for_corr <- AD_RNA_SEQ_counts
# Later RNA replicates were averaged into the same stage labels used by the
# miRNA matrix before the correlation scan was run.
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

## 3. Run the pairwise correlation scan and keep predicted negative pairs

The correlation was run one miRNA at a time against all mRNAs, then filtered to predicted target pairs with `p < 0.05` and `stat <= -0.5`.

```r
# Each miRNA is tested against all mRNAs, then only predicted targets that pass
# the negative-correlation cutoff are kept.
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
```

## 4. Restrict the significant miRNA and mRNA matrices to the correlated target pairs

```r
f_test_sigfor_heatmap_miRNA_dev <- f_test_sigfor_heatmap_miRNA
f_test_sigfor_heatmap_mRNA_dev <- f_test_sigfor_heatmap_mRNA

f_test_sigfor_heatmap_miRNA_dev_z <- (f_test_sigfor_heatmap_miRNA_dev - rowMeans(f_test_sigfor_heatmap_miRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_miRNA_dev)))[row(f_test_sigfor_heatmap_miRNA_dev)]
f_test_sigfor_heatmap_mRNA_dev_z <- (f_test_sigfor_heatmap_mRNA_dev - rowMeans(f_test_sigfor_heatmap_mRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_mRNA_dev)))[row(f_test_sigfor_heatmap_mRNA_dev)]

cor_dataframe_from_lapply_rbind_annotated$Target_Desc. <- gsub(
  "PREDICTED: Acropora digitifera ", "",
  cor_dataframe_from_lapply_rbind_annotated$Target_Desc.
)

corr_miRNA_target <- cor_dataframe_from_lapply_rbind_annotated |>
  dplyr::select(miRNA, gene_name, new_rowname)
# The z-scored significant matrices are then trimmed down to only the predicted
# miRNA-target pairs that survived the scan.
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
  dplyr::select(-miRNA, -gene_name)

AD_mRNA_norm_cor_for_heatmap$new_rowname1 <- gsub("\\(.*", "", AD_mRNA_norm_cor_for_heatmap$new_rowname)
AD_mRNA_norm_cor_for_heatmap$new_rowname3 <- make.names(AD_mRNA_norm_cor_for_heatmap$new_rowname1, unique = TRUE)
AD_mRNA_norm_cor_for_heatmap$new_rowname3 <- gsub(".", " ", AD_mRNA_norm_cor_for_heatmap$new_rowname3, fixed = TRUE)
AD_mRNA_norm_cor_for_heatmap <- AD_mRNA_norm_cor_for_heatmap |> filter(!grepl("uncharacterized", new_rowname3))
rownames(AD_mRNA_norm_cor_for_heatmap) <- AD_mRNA_norm_cor_for_heatmap$new_rowname3
AD_mRNA_norm_cor_for_heatmap1 <- AD_mRNA_norm_cor_for_heatmap |> dplyr::select(-new_rowname)

rownames(AD_miRNA_norm_cor_only) -> AD_miRNA_norm_cor_only$miRNA
AD_miRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_miRNA_norm_cor_only, by = "miRNA") |>
  dplyr::select(-gene_name)

AD_miRNA_norm_cor_for_heatmap$new_rowname1 <- gsub("\\(.*", "", AD_miRNA_norm_cor_for_heatmap$miRNA)
AD_miRNA_norm_cor_for_heatmap$new_rowname3 <- make.names(AD_miRNA_norm_cor_for_heatmap$new_rowname1, unique = TRUE)
rownames(AD_miRNA_norm_cor_for_heatmap) <- AD_miRNA_norm_cor_for_heatmap$new_rowname3
AD_miRNA_norm_cor_for_heatmap1 <- AD_miRNA_norm_cor_for_heatmap |> dplyr::select(-miRNA, -new_rowname)
```

## 5. Build the final all-stage negative-correlation heatmap

The original file used separate top and bottom stage annotations for the miRNA and mRNA panels, row annotations showing the paired miRNA and target names, and a shared expression legend.

```r
corr_col_fun <- colorRamp2(c(0, 23), c("white", "Purple"))
corr_un_tpf <- c("0 h","2 h","5 h","13 h","23 h","45 h","69 h","96 h","102 h","108 h","114 h","120 h","126 h")
split_corr_miRNA <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 8), "F")
split_corr_mRNA <- c(rep("B", 5), rep("C", 2), rep("D", 6), rep("E", 10))

corr_un_stage <- c("UO","4C","64C","PC","D","EP","LP",rep("SP", 2),rep("CSP", 4))
corr_un_stage_miRNA <- c("UO","4C","64C","PC","D","EP","LP",rep("SP", 2),rep("CSP", 4),rep("No set.", 2),rep("Some set.", 2),rep("Only set.", 4),"Adult")
corr_un_stage_mRNA <- c("UO","4C","64C","PC","D","EP","LP",rep("SP", 2),rep("CSP", 4),rep("No set.", 2),rep("Some set.", 2),rep("Only set.", 6))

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

ha_corr_bot_miRNA <- HeatmapAnnotation(
  hpf = 1:22,
  labels = anno_text(c("0 h","2 h","5 h","13 h","23 h","45 h","69 h","96 h","102 h","108 h","114 h","120 h","126 h","10 m","25 m","40 m","70 m","90 m","120 m","12 h","24 h","A"), gp = gpar(fontsize = 10, fontface = "bold")),
  stage = anno_text(corr_un_stage_miRNA, gp = gpar(fontsize = 12)),
  col = list(hpf = corr_col_fun),
  show_legend = c(FALSE, FALSE, FALSE),
  show_annotation_name = c(hpf = FALSE)
)

ha_corr_bot_mRNA <- HeatmapAnnotation(
  hpf = 1:23,
  labels = anno_text(c("0 h","2 h","5 h","13 h","23 h","45 h","69 h","96 h","102 h","108 h","114 h","120 h","126 h","10 m","25 m","40 m","53 m","68 m","90 m","120 m","4 h","12 h","24 h"), gp = gpar(fontsize = 10, fontface = "bold")),
  stage = anno_text(corr_un_stage_mRNA, gp = gpar(fontsize = 12)),
  col = list(hpf = corr_col_fun),
  show_legend = c(FALSE, FALSE, FALSE),
  show_annotation_name = c(hpf = FALSE)
)

ha_corr_right1 <- rowAnnotation(miRNA = corr_miRNA_target_names$miRNA)
ha_corr_right2 <- rowAnnotation(target = corr_miRNA_target_names$gene_name)

col_fun <- colorRamp2(c(-1, 0.5, 1), c("blue", "white", "red"))
lgd <- Legend(col_fun = col_fun, title = "Expression level")

na_rows_miRNA <- which(apply(AD_miRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x))))
na_rows_mRNA <- which(apply(AD_mRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x))))
all_na_rows <- sort(unique(c(na_rows_miRNA, na_rows_mRNA)))

if (length(all_na_rows) > 0) {
  AD_miRNA_norm_cor_for_heatmap2 <- AD_miRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]
  AD_mRNA_norm_cor_for_heatmap2 <- AD_mRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]
} else {
  AD_miRNA_norm_cor_for_heatmap2 <- AD_miRNA_norm_cor_for_heatmap1
  AD_mRNA_norm_cor_for_heatmap2 <- AD_mRNA_norm_cor_for_heatmap1
}

heatmap_negative_all <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap2),
  name = "miRNA",
  column_split = split_corr_miRNA,
  top_annotation = ha_corr_top_miRNA,
  bottom_annotation = ha_corr_bot_miRNA,
  right_annotation = ha_corr_right1,
  show_column_names = FALSE
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap2),
  name = "mRNA",
  column_split = split_corr_mRNA,
  top_annotation = ha_corr_top_mRNA,
  bottom_annotation = ha_corr_bot_mRNA,
  right_annotation = ha_corr_right2,
  show_column_names = FALSE
)

draw(heatmap_negative_all, annotation_legend_list = list(lgd))
```

![](record_only_files/figure-gfm/figure_s02_negative_correlation_all_stages.png)
