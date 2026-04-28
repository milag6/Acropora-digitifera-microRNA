# Step 02 — miRNA differential expression and final plots

This step takes the miRNA count matrix, renames rows with the cleaned naming table from Step 01, removes the outlier sample used in the final miRNA model, and fits the final limma-voom model. The same file also produced:

- Figure 3: miRNA MDS plot
- Figure 4: miRNA heatmap
- Supplementary Figure S1: miRNA MDS plot including the removed outlier

For package-level documentation on the modeling and plotting tools used here, see [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html), [limma](https://bioconductor.org/packages/release/bioc/html/limma.html), and [ComplexHeatmap](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Inputs

- `workflow_intermediate/miRNA_named_table.xlsx`
- `workflow_files/run_result/miRNA_count_matrix.xlsx`
- `workflow_files/metadata/miRNA_sample_metadata.csv`

## 1. Load the count matrix and replace provisional ids with final names

```r
library(readxl)
library(dplyr)
library(edgeR)
library(limma)

AD_data_all <- readxl::read_excel("workflow_files/run_result/miRNA_count_matrix.xlsx") |>
  tibble::column_to_rownames("miRNA") |>
  as.data.frame()

metaDataAD_all <- read.csv("workflow_files/metadata/miRNA_sample_metadata.csv")
miRdeep_clean <- readxl::read_excel("workflow_intermediate/miRNA_named_table.xlsx")

provisional_id <- sapply(strsplit(rownames(AD_data_all), "_"), function(x) {
  paste(x[1:3], collapse = "_")
})

name_lookup <- setNames(miRdeep_clean$NewNameFinal, miRdeep_clean$`provisional id`)
keep_rows <- provisional_id %in% names(name_lookup)

AD_data_all <- AD_data_all[keep_rows, , drop = FALSE]
rownames(AD_data_all) <- name_lookup[provisional_id[keep_rows]]
```

## 2. Remove the outlier sample from the final model and fit the miRNA differential-expression model

```r
metaDataAD_all_no24 <- subset(metaDataAD_all, st_num != "st_num24")
AD_data_all_no24 <- AD_data_all[, rownames(metaDataAD_all_no24), drop = FALSE]

dge_norm <- DGEList(counts = AD_data_all_no24)
dge_norm <- calcNormFactors(dge_norm)

design_all <- model.matrix(~ 0 + stage_hpf, data = metaDataAD_all_no24)
v <- voom(dge_norm, design_all, plot = FALSE)

design_all2 <- model.matrix(~ 0 + stage_hpf + tank, data = metaDataAD_all_no24)
dupCor <- duplicateCorrelation(v, design_all2, block = metaDataAD_all_no24$tank)
vfit2 <- lmFit(v, design_all2, block = metaDataAD_all_no24$tank, correlation = dupCor$consensus)
efit2 <- eBayes(vfit2)
```

## 3. Extract the F-test set used for the final heatmap

```r
F_test_sig <- topTable(efit2, number = Inf)
F_test_sig <- subset(F_test_sig, adj.P.Val < 0.05)

f_test_sigfor_heatmap <- AD_data_all_no24[
  rownames(AD_data_all_no24) %in% rownames(F_test_sig),
  ,
  drop = FALSE
]
```

## 4. Build the final miRNA heatmap

```r
library(ComplexHeatmap)

heatmap_miRNA <- Heatmap(
  f_test_sigfor_heatmap,
  name = "miRNA",
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE
)

draw(heatmap_miRNA)
```

![](record_only_files/figure-gfm/figure_04_miRNA_heatmap.png)

## 5. Build the final MDS plots

The same file also generated the final MDS view with the outlier removed, and the supplementary version showing the full set including that sample.

```r
library(ggplot2)

mds_full <- plotMDS(v, plot = FALSE)
miRNA_mds_data <- data.frame(
  sample_id = colnames(v$E),
  x = mds_full$x,
  y = mds_full$y
) |>
  left_join(metaDataAD_all_no24, by = c("sample_id" = "sample"))

ggplot(miRNA_mds_data, aes(x = x, y = y, color = stage_hpf)) +
  geom_point(size = 4) +
  theme_bw()
```

![](record_only_files/figure-gfm/figure_03_miRNA_mds.png)

![](record_only_files/figure-gfm/figure_s01_miRNA_mds_with_outlier.png)
