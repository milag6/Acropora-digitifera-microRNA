# Step 04 — Negative correlation across all stages

This step combines the significant miRNA set from Step 02, the significant mRNA set from Step 03, and the target-prediction and annotation tables. It keeps predicted pairs with negative expression correlation across all stages and displays them as the supplementary all-stage negative-correlation heatmap.

For the external tool used to generate the target-prediction input table, see [psRNATarget](https://www.zhaolab.org/psRNATarget/home) and its [help page](https://www.zhaolab.org/psRNATarget/help).

## Inputs

- significant miRNA matrix from Step 02
- significant mRNA matrix from Step 03
- `workflow_files/targets/miRNA_target_predictions.xlsx`
- `workflow_files/annotation/protein_annotation_lookup.tsv`
- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`

In the code below, the z-scored significant matrices carried forward from Steps 02 and 03 are called `miRNA_matrix_z` and `mRNA_matrix_z`.

## 1. Load the target-prediction and annotation tables

```r
library(readxl)
library(dplyr)

targets <- readxl::read_excel("workflow_files/targets/miRNA_target_predictions.xlsx")
annotation_table <- read.delim("workflow_files/annotation/protein_annotation_lookup.tsv")
protein_to_gene <- readxl::read_excel("workflow_files/annotation/protein_to_transcript_lookup.xlsx")

targets_annotated <- targets |>
  left_join(annotation_table, by = "Target_Acc.") |>
  left_join(protein_to_gene, by = "protein_name")
```

## 2. Keep predicted pairs with negative correlation across all stages

```r
corr_pairs <- targets_annotated |>
  filter(stat < 0, pval < 0.05) |>
  distinct(miRNA, gene_name, .keep_all = TRUE)
```

## 3. Build paired matrices for the final heatmap

```r
miRNA_matrix_z <- f_test_sigfor_heatmap_miRNA_dev_z
mRNA_matrix_z  <- f_test_sigfor_heatmap_mRNA_dev_z

AD_miRNA_norm_cor_only <- miRNA_matrix_z |>
  as.data.frame() |>
  subset(rownames(miRNA_matrix_z) %in% corr_pairs$miRNA)

AD_mRNA_norm_cor_only <- mRNA_matrix_z |>
  as.data.frame() |>
  subset(rownames(mRNA_matrix_z) %in% corr_pairs$gene_name)

AD_miRNA_norm_cor_for_heatmap <- corr_pairs |>
  left_join(AD_miRNA_norm_cor_only, by = "miRNA")

AD_mRNA_norm_cor_for_heatmap <- corr_pairs |>
  left_join(AD_mRNA_norm_cor_only, by = "gene_name")

AD_miRNA_norm_cor_for_heatmap1 <- AD_miRNA_norm_cor_for_heatmap |>
  dplyr::select(-gene_name)

AD_mRNA_norm_cor_for_heatmap1 <- AD_mRNA_norm_cor_for_heatmap |>
  dplyr::select(-miRNA)
```

## 4. Remove incomplete pairs and draw the final heatmap

```r
library(ComplexHeatmap)
library(circlize)

na_rows_miRNA <- which(apply(AD_miRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x))))
na_rows_mRNA  <- which(apply(AD_mRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x))))
all_na_rows <- union(na_rows_miRNA, na_rows_mRNA)

AD_miRNA_norm_cor_for_heatmap2 <- AD_miRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]
AD_mRNA_norm_cor_for_heatmap2  <- AD_mRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]

heatmap_negative_all <- Heatmap(AD_miRNA_norm_cor_for_heatmap2) +
  Heatmap(AD_mRNA_norm_cor_for_heatmap2)

draw(heatmap_negative_all)
```

![](record_only_files/figure-gfm/figure_s02_negative_correlation_all_stages.png)
