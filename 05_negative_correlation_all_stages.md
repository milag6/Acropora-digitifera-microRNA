05 — negative correlation across all stages
================

This step keeps predicted miRNA-target pairs with negative correlation across all stages and builds the paired expression heatmaps in Figure S3.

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

## 1. Load the target-prediction and annotation tables

``` r
library(tidyverse)
library(matrixStats)
library(readxl)
library(preprocessCore)
library(HybridMTest)
library(ComplexHeatmap)
library(circlize)

stage1_objects <- readRDS("codex_stage1_objects_Ashley.rds")
AD_miRNA <- stage1_objects$AD_data_all |> as.data.frame()

acropora_STAR_gene_counts <- read.delim("acropora_STAR_gene_counts.rn.tsv")
AD_RNA_SEQ_counts <- acropora_STAR_gene_counts |>
  column_to_rownames("Sample") |>
  as.data.frame()
# The first four non-expression rows from the STAR export are dropped before the
# RNA matrix is used in the correlation scan.
AD_RNA_SEQ_counts <- AD_RNA_SEQ_counts[-c(1, 2, 3, 4), ]

annotation_table <- read.delim("annotation_table.tsv")
targets <- read_excel("codex_2026_x2_5_miRNA_targets_new_names_psRNATargetJob-1764822458633784.xlsx")
protein_to_gene <- read_excel("protein_to_gene_using_gpff.xlsx")

# Join the predicted targets back to the protein and annotation tables so the
# surviving pairs keep readable labels in the final heatmap.
targets_WITH_PROT_NAME <- targets |>
  left_join(protein_to_gene |> rename(Target_Acc. = coded_by))

targets_annotated_AD <- targets_WITH_PROT_NAME |>
  left_join(annotation_table |> rename(protein_nam_IRA = adi_id))

miRNA_targets <- targets_annotated_AD |>
  dplyr::select(miRNA_Acc., Target_Acc., Expectation)

miRNA_targets$pairnames <- paste(miRNA_targets$miRNA_Acc., miRNA_targets$Target_Acc., sep = "_")
targets_annotated_AD$pairnames <- paste(targets_annotated_AD$miRNA_Acc., targets_annotated_AD$Target_Acc., sep = "_")
```

## 2. Normalize the miRNA and RNA matrices for correlation

In the all-stage version, the RNA replicates from the later stages were
averaged into the stage labels used by the miRNA data before the
correlation step.

``` r
AD_miRNA_norm <- normalize.quantiles(as.matrix(AD_miRNA), copy = TRUE)
rownames(AD_miRNA_norm) <- rownames(AD_miRNA)
colnames(AD_miRNA_norm) <- colnames(AD_miRNA)
AD_miRNA_norm <- as.data.frame(AD_miRNA_norm)

AD_RNA_SEQ_counts_for_corr <- AD_RNA_SEQ_counts
# Later RNA replicates are averaged into the same stage labels used in the
# miRNA matrix before the pairwise scan is run.
AD_RNA_SEQ_counts_for_corr$AD_42 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_107, AD_130, AD_153)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_43 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_108, AD_131, AD_154)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_44 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_109, AD_132, AD_155)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_46 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_111, AD_134, AD_157)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_47 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_112, AD_135, AD_158)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_48 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_113, AD_136, AD_159)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_49 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_115, AD_138, AD_161)), na.rm = TRUE)
AD_RNA_SEQ_counts_for_corr$AD_50 <- rowMeans(subset(AD_RNA_SEQ_counts_for_corr, select = c(AD_117, AD_140, AD_163)), na.rm = TRUE)

# Once those stage means exist, the original replicate columns are removed.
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

## 3. Run the pairwise correlation scan and keep predicted negative pairs

The correlation was run one miRNA at a time against all mRNAs, then
filtered to predicted target pairs with `p < 0.05` and `stat <= -0.5`.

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
    subset(stat <= -0.5) |>
    subset(exp_or_target != "not a target")
}

cor_dataframe_from_lapply_rbind <- do.call(rbind, lapply(seq_len(nrow(AD_miRNA_norm)), cor_function))
cor_dataframe_from_lapply_rbind <- na.omit(cor_dataframe_from_lapply_rbind)

# The surviving correlation pairs are rejoined to the target table so each pair
# keeps its predicted target annotation for the later heatmap labels.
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

## 4. Build expression matrices for the correlated predicted pairs

``` r
stage2_objects <- readRDS("codex_stage2_objects.rds")
miRNA_sig_names <- stage1_objects$F_test_sig_adj05$miRNA
mRNA_sig_names <- stage2_objects$F_test_sig_adj05$mRNA

f_test_sigfor_heatmap_miRNA_dev <- stage1_objects$f_test_sigfor_heatmap_miRNA
f_test_sigfor_heatmap_mRNA_dev <- stage2_objects$f_test_sigfor_heatmap_mRNA

f_test_sigfor_heatmap_miRNA_dev_z <- (f_test_sigfor_heatmap_miRNA_dev - rowMeans(f_test_sigfor_heatmap_miRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_miRNA_dev)))[row(f_test_sigfor_heatmap_miRNA_dev)]
f_test_sigfor_heatmap_mRNA_dev_z <- (f_test_sigfor_heatmap_mRNA_dev - rowMeans(f_test_sigfor_heatmap_mRNA_dev)) /
  (rowSds(as.matrix(f_test_sigfor_heatmap_mRNA_dev)))[row(f_test_sigfor_heatmap_mRNA_dev)]

cor_dataframe_from_lapply_rbind_annotated$Target_Desc. <- gsub(
  "PREDICTED: Acropora digitifera ", "",
  cor_dataframe_from_lapply_rbind_annotated$Target_Desc.
)

# Only one displayed row label per target gene is kept before the paired
# matrices are assembled.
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

# Target descriptions are shortened and deduplicated so the mRNA panel keeps
# readable row names in the final figure.
AD_mRNA_norm_cor_for_heatmap$new_rowname1 <- gsub("\\(.*", "", AD_mRNA_norm_cor_for_heatmap$new_rowname)
AD_mRNA_norm_cor_for_heatmap$new_rowname3 <- make.names(AD_mRNA_norm_cor_for_heatmap$new_rowname1, unique = TRUE)
AD_mRNA_norm_cor_for_heatmap$new_rowname3 <- gsub(".", " ", AD_mRNA_norm_cor_for_heatmap$new_rowname3, fixed = TRUE)
AD_mRNA_norm_cor_for_heatmap <- AD_mRNA_norm_cor_for_heatmap |> filter(!grepl("uncharacterized", new_rowname3))
rownames(AD_mRNA_norm_cor_for_heatmap) <- AD_mRNA_norm_cor_for_heatmap$new_rowname3

rownames(AD_miRNA_norm_cor_only) -> AD_miRNA_norm_cor_only$miRNA
AD_miRNA_norm_cor_for_heatmap <- corr_miRNA_target_names |>
  left_join(AD_miRNA_norm_cor_only, by = "miRNA") |>
  dplyr::select(-gene_name)

AD_miRNA_norm_cor_for_heatmap$new_rowname1 <- gsub("\\(.*", "", AD_miRNA_norm_cor_for_heatmap$miRNA)
AD_miRNA_norm_cor_for_heatmap$new_rowname3 <- make.names(AD_miRNA_norm_cor_for_heatmap$new_rowname1, unique = TRUE)
AD_miRNA_norm_cor_for_heatmap <- AD_miRNA_norm_cor_for_heatmap |>
  filter(!grepl("uncharacterized", new_rowname))
rownames(AD_miRNA_norm_cor_for_heatmap) <- AD_miRNA_norm_cor_for_heatmap$new_rowname3

miRNA_sig_by_row <- setNames(AD_miRNA_norm_cor_for_heatmap$miRNA %in% miRNA_sig_names, rownames(AD_miRNA_norm_cor_for_heatmap))
mRNA_sig_by_row <- setNames(AD_mRNA_norm_cor_for_heatmap$gene_name %in% mRNA_sig_names, rownames(AD_mRNA_norm_cor_for_heatmap))

AD_miRNA_norm_cor_for_heatmap1 <- AD_miRNA_norm_cor_for_heatmap |>
  dplyr::select(-miRNA, -new_rowname, -new_rowname1, -new_rowname3)
AD_mRNA_norm_cor_for_heatmap1 <- AD_mRNA_norm_cor_for_heatmap |>
  dplyr::select(-gene_name, -new_rowname, -new_rowname1, -new_rowname3)
```

## 5. Draw the all-stage negative-correlation heatmap

Black triangles mark features with a Benjamini–Hochberg adjusted differential-expression p-value below 0.05. The miRNA and mRNA panels use the lists from their respective models.

``` r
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

# The final figure keeps the paired layout: miRNAs on the left and their
# predicted negatively correlated targets on the right.
heatmap_negative_all <- Heatmap(
  as.matrix(AD_miRNA_norm_cor_for_heatmap1),
  name = "miRNA",
  right_annotation = ha_miRNA_sig
) + Heatmap(
  as.matrix(AD_mRNA_norm_cor_for_heatmap1),
  name = "mRNA",
  right_annotation = ha_mRNA_sig
)

draw(heatmap_negative_all)
```

![Figure S3](figures/figure_s03_negative_correlation_all_stages.png)
