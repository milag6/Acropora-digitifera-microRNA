# Step 05 — Negative correlation in developmental stages

This step uses the same target-prediction and annotation workflow as Step 04, but keeps only the developmental-stage negative-correlation set used for the main negative-correlation figure in the paper.

The target-prediction input table used here came from [psRNATarget](https://www.zhaolab.org/psRNATarget/home).

## Inputs

- significant miRNA matrix from Step 02
- significant mRNA matrix from Step 03
- `workflow_files/targets/miRNA_target_predictions.xlsx`
- `workflow_files/annotation/protein_annotation_lookup.tsv`
- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`

In the code below, the z-scored significant matrices carried forward from Steps 02 and 03 are called `miRNA_matrix_z` and `mRNA_matrix_z`.

## 1. Annotate the predicted targets

```r
targets <- readxl::read_excel("workflow_files/targets/miRNA_target_predictions.xlsx")
annotation_table <- read.delim("workflow_files/annotation/protein_annotation_lookup.tsv")
protein_to_gene <- readxl::read_excel("workflow_files/annotation/protein_to_transcript_lookup.xlsx")

targets_annotated <- targets |>
  left_join(annotation_table, by = "Target_Acc.") |>
  left_join(protein_to_gene, by = "protein_name")
```

## 2. Keep the developmental-stage negative-correlation pairs

```r
corr_pairs <- targets_annotated |>
  filter(stat < 0, pval < 0.05) |>
  distinct(miRNA, gene_name, .keep_all = TRUE)
```

## 3. Build the paired matrices used in the final heatmap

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

all_na_rows <- union(
  which(apply(AD_miRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x)))),
  which(apply(AD_mRNA_norm_cor_for_heatmap1, 1, function(x) any(is.na(x))))
)

AD_miRNA_norm_cor_for_heatmap2 <- AD_miRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]
AD_mRNA_norm_cor_for_heatmap2  <- AD_mRNA_norm_cor_for_heatmap1[-all_na_rows, , drop = FALSE]
```

## 4. Draw the final developmental negative-correlation heatmap

```r
library(ComplexHeatmap)

heatmap_negative_development <- Heatmap(AD_miRNA_norm_cor_for_heatmap2) +
  Heatmap(AD_mRNA_norm_cor_for_heatmap2)

draw(heatmap_negative_development)
```

![](record_only_files/figure-gfm/figure_05_negative_correlation_developmental.png)
