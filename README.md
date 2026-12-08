# Acropora digitifera microRNA workflow

This repository describes the analysis of miRNA expression during early development and settlement in the coral *Acropora digitifera*, from unfertilised eggs through larval stages to 24 h after exposure to a settlement cue. The workflow combines miRNA discovery, known-versus-novel annotation, miRNA differential expression, mRNA expression analysis, target prediction, and miRNA-mRNA correlation analyses to identify candidate regulatory interactions across developmental and settlement transitions.

The code blocks are shown as plain `r` and `bash` fences so the workflow is easy to read on GitHub.

## Reading order

1. `00_small_rna_preprocessing.md`
   This is the small-RNA preprocessing and miRDeep2 discovery step that produced the raw candidate miRNA table.
2. `01_known_or_novel_alignment_and_naming.md`
   This is the custom matching and naming step that compared mature sequences to known cnidarian miRNAs and produced the final named miRNA table.
3. `02_miRNA_differential_expression.md`
   This is the miRNA differential-expression workflow across developmental and settlement stages.
4. `03_rna_seq_upstream_processing.md`
   This is the upstream RNA-seq processing that produced the STAR gene-count matrix used in the later RNA analyses.
5. `04_mRNA_heatmap.md`
   This is the RNA-seq differential-expression workflow used to define the mRNA expression patterns compared with the miRNA data.
6. `05_negative_correlation_all_stages.md`
   This is the all-stage negative-correlation analysis between miRNAs and predicted target mRNAs.
7. `06_negative_correlation_developmental.md`
   This is the developmental-stage negative-correlation analysis used for the main negative-correlation comparison.
8. `07_positive_correlation_all_stages.md`
   This is the all-stage positive-correlation analysis between miRNAs and predicted target mRNAs.
9. `08_positive_correlation_developmental.md`
   This is the developmental-stage positive-correlation analysis used for the main positive-correlation comparison.

## Main file handoffs

The workflow uses several related miRNA tables, and they are not the same thing.

- `result_23_11_2025_t_13_41_12.xlsx`
  This is the raw miRDeep2 discovery table. It is the starting point for Step 01.
- `miRdeep_clean.xlsx`
  This is the Step 01 output where the known or novel calls, alignment columns, and final names were added.
- `miRdeep_clean_mature-from-run-12-2025.fasta`
  This is the mature-miRNA FASTA written from the final names and mature sequences in Step 01.
- `miRNAs_expressed_all_samples_Adig_reads6_run13_41_12.xlsx`
  This is the later quantifier output generated after the mature-miRNA FASTA from Step 01 was reused.
- `miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
  This is the simplified count matrix from the original quantifier table.
- `codex_miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
  This is the count matrix used for Step 02 and Table S5.

In short, the workflow went:

1. miRDeep2 discovery created the raw candidate table.
2. Step 01 turned that table into the named miRNA table and mature-miRNA FASTA.
3. The mature-miRNA FASTA was reused in a later quantifier run.
4. The quantifier output was simplified into the miRNA count matrix used in Step 02.

## Dependencies included here

These copied support files are kept in `dependencies/`.

- `dependencies/config_2025.txt`
  Sample manifest used in the small-RNA preprocessing step.
- `dependencies/known_cnidarian_mature_miRNAs.fasta`
  Curated mature-miRNA FASTA assembled from published cnidarian datasets and the current study. The parsed source table cites Krishna et al. 2013, Liew et al. 2014, Moran et al. 2014, Gajigan and Conaco 2017, Urbarova et al. 2018, Praher et al. 2021, and related cnidarian entries retained for this workflow.
- `dependencies/result_23_11_2025_t_13_41_12.xlsx`
  Raw miRDeep2 discovery result table.
- `dependencies/miRNAs_expressed_all_samples_Adig_reads6_run13_41_12.xlsx`
  Full quantifier output after the renamed mature-miRNA FASTA was reused.
- `dependencies/miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
  Simplified count matrix from the original quantifier output.
- `dependencies/metadataAD.csv`
  Sample metadata accompanying the original count matrix.
- `dependencies/codex_miRdeep_clean_Ashley.xlsx`
  miRNA catalogue associated with the final differential-expression run.
- `dependencies/codex_miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx`
  Count matrix for the final miRNA limma analysis.
- `dependencies/codex_metadataAD.csv`
  Corresponding sample metadata for Step 02.
- `dependencies/Table S5.xlsx`
  Differential-expression status and adjusted p-value for the 159 catalogue miRNAs.
- `dependencies/acropora_STAR_gene_counts.rn.tsv`
  RNA-seq gene count matrix.
- `dependencies/samples.tsv`
  RNA-seq sample metadata.
- `dependencies/codex_2026_x2_5_miRNA_targets_new_names_psRNATargetJob-1764822458633784.xlsx`
  Target-prediction output generated with [psRNATarget](https://www.zhaolab.org/psRNATarget/analysis?function=3) and used in the correlation steps.
- `dependencies/annotation_table.tsv`
  Annotation table used to attach protein-level annotation to targets, based on the *Acropora digitifera* annotation resource described at [iracooke/acropora_digitifera](https://github.com/iracooke/acropora_digitifera).
- `dependencies/protein_to_gene_using_gpff.xlsx`
  Lookup table linking proteins and transcript accessions.

## Figures included in this folder

- `figures/figure_01_rna_heatmap.png`
- `figures/figure_03_miRNA_mds.png`
- `figures/figure_04_miRNA_heatmap.png`
- `figures/figure_05_negative_correlation_developmental.png`
- `figures/figure_06_positive_correlation_developmental.png`
- `figures/figure_s02_miRNA_mds_with_outlier.png`
- `figures/figure_s03_negative_correlation_all_stages.png`
- `figures/figure_s04_positive_correlation_all_stages.png`

## External documentation

- miRDeep2: [documentation](https://www.mdc-berlin.de/content/mirdeep2-documentation), [GitHub](https://github.com/rajewsky-lab/mirdeep2)
- Bowtie: [manual](https://bowtie-bio.sourceforge.net/manual.shtml)
- psRNATarget: [server](https://www.zhaolab.org/psRNATarget/analysis?function=3), [help](https://www.zhaolab.org/psRNATarget/help)
- *Acropora digitifera* annotation resource: [iracooke/acropora_digitifera](https://github.com/iracooke/acropora_digitifera)
- edgeR: [Bioconductor](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- limma: [Bioconductor](https://bioconductor.org/packages/release/bioc/html/limma.html)
- ComplexHeatmap: [Bioconductor](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html)
