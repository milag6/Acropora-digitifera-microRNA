# RNA-seq upstream processing record

This folder records the upstream RNA-seq processing that produced the gene-count matrix later used in the mRNA heatmap and miRNA-mRNA correlation analyses.

## Reading order

1. `01_rna_seq_upstream_processing_record.md`
   Combined record of raw read QC, trimming, STAR index generation, STAR mapping, mapping QC, and final gene-count matrix assembly.

## Main handoff to the downstream RNA analysis

- `acropora_STAR_gene_counts.tsv`
  Multi-sample gene-count matrix assembled from the STAR `ReadsPerGene.out.tab` files.
- `acropora_STAR_gene_counts.rn.tsv`
  Later project copy of the RNA-seq count matrix used in `03_mRNA_heatmap_record.md` and the correlation steps in the parent folder.
