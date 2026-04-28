# Step 03 — mRNA differential expression heatmap

This step reads the RNA-seq count table and RNA-seq sample metadata, fits the limma-voom model with tank as the blocking factor, and builds the final mRNA heatmap used in Figure 1.

For package-level documentation on the modeling and plotting tools used here, see [edgeR](https://bioconductor.org/packages/release/bioc/html/edgeR.html), [limma](https://bioconductor.org/packages/release/bioc/html/limma.html), and [ComplexHeatmap](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html).

## Inputs

- `workflow_files/rna_seq/rna_gene_counts.tsv`
- `workflow_files/metadata/rna_sample_metadata.tsv`

## 1. Load the RNA-seq count matrix and metadata

```r
library(edgeR)
library(limma)

acropora_STAR_gene_counts <- read.delim("workflow_files/rna_seq/rna_gene_counts.tsv")
RNA_SEQ_metadata <- read.delim("workflow_files/metadata/rna_sample_metadata.tsv")

AD_RNA_SEQ_counts <- acropora_STAR_gene_counts[, -(1:4)]
rownames(AD_RNA_SEQ_counts) <- acropora_STAR_gene_counts$Geneid
RNA_SEQ_metadata$st_num <- as.factor(RNA_SEQ_metadata$st_num)
```

## 2. Fit the final limma-voom model

```r
dge_norm <- DGEList(counts = AD_RNA_SEQ_counts)
dge_norm <- calcNormFactors(dge_norm)

design_all2 <- model.matrix(~ 0 + stage_hpf + tank, data = RNA_SEQ_metadata)
v2 <- voom(dge_norm, design_all2, plot = FALSE)
dupCor <- duplicateCorrelation(v2, design_all2, block = RNA_SEQ_metadata$tank)
vfit2 <- lmFit(v2, design_all2, block = RNA_SEQ_metadata$tank, correlation = dupCor$consensus)
efit2 <- eBayes(vfit2)
```

## 3. Extract the significant genes used in the final heatmap

```r
F_test_sig <- topTable(efit2, number = Inf)
F_test_sig <- subset(F_test_sig, adj.P.Val < 0.05)

f_test_sigfor_heatmap <- AD_RNA_SEQ_counts[
  rownames(AD_RNA_SEQ_counts) %in% rownames(F_test_sig),
  ,
  drop = FALSE
]
```

## 4. Draw the final RNA heatmap

```r
library(ComplexHeatmap)

heatmap_mRNA <- Heatmap(
  f_test_sigfor_heatmap,
  name = "mRNA",
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE
)

draw(heatmap_mRNA)
```

![](record_only_files/figure-gfm/figure_01_rna_heatmap.png)
