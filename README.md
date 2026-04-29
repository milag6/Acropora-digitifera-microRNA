# Acropora digitifera microRNA workflow record

This folder is the publication-facing record of the microRNA workflow used for the paper figures.

It is meant to do three things:

- show the order of the workflow
- show which files move between steps
- show enough of the code and logic that another reader can follow what was done and adapt it to their own files

The files here are record-only files. The code blocks are shown as plain `r` and `bash` fences on purpose. They are not machine-specific rerun files.

## What was stripped out

- full local and HPC paths
- temporary exports and saved `.Rds` objects
- exploratory branches that did not feed the paper figures
- ad hoc manual cleanup lists that were not part of the core method

## What was kept

- relative file names so the handoff between steps is understandable
- the main matching, naming, normalization, model-fitting, correlation, and heatmap logic
- the figure previews used in the paper-facing record

## Reading order

1. `00_small_rna_hpc_processing_record.md`
   This is the HPC preprocessing and miRDeep2 discovery step that produced the raw candidate table.

2. `01_known_or_novel_alignment_and_naming_record.md`
   This is the custom matching and naming step that turned the raw candidate table into the final named miRNA table.

3. `02_miRNA_differential_expression_record.md`
   This is the miRNA count-matrix workflow that produced Figure 3, Figure 4, and Figure S1.

4. `03_mRNA_heatmap_record.md`
   This is the RNA-seq differential-expression workflow that produced Figure 1.

5. `04_negative_correlation_all_stages_record.md`
   This is the all-stage negative-correlation workflow that produced Figure S2.

6. `05_negative_correlation_developmental_record.md`
   This is the developmental negative-correlation workflow that produced Figure 5.

7. `06_positive_correlation_all_stages_record.md`
   This is the all-stage positive-correlation workflow that produced Figure S3.

8. `07_positive_correlation_developmental_record.md`
   This is the developmental positive-correlation workflow that produced Figure 6.

## Main file handoffs

The workflow uses several related miRNA tables, and they are not the same thing.

- `workflow_files/run_result/miRDeep2_result_table.xlsx`
  This is the raw miRDeep2 discovery table. It is the starting point for Step 01.

- `workflow_intermediate/miRNA_named_table.xlsx`
  This is the Step 01 output where the known or novel calls, alignment columns, and final names were added.

- `workflow_intermediate/miRNA_mature_reference.fa`
  This is the mature-miRNA FASTA written from the final names and mature sequences in Step 01.

- `workflow_files/run_result/miRNA_quantifier_expression_table.xlsx`
  This is the later quantifier output generated after the mature-miRNA FASTA from Step 01 was reused.

- `workflow_files/run_result/miRNA_count_matrix.xlsx`
  This is the simplified count matrix derived from the quantifier table. It is the matrix actually used by the miRNA limma workflow in Step 02.

In short, the workflow went:

1. miRDeep2 discovery created the raw candidate table.
2. Step 01 turned that table into the named miRNA table and mature-miRNA FASTA.
3. The mature-miRNA FASTA was reused in a later quantifier run.
4. The quantifier output was simplified into the miRNA count matrix used in Step 02.

## Support files bundled here

These are the project files directly referred to in the record.

- `workflow_files/hpc_inputs/sample_manifest.txt`
  Sample manifest used in the small-RNA preprocessing step.

- `workflow_files/reference/known_miRNA_reference.fasta`
  Known-miRNA FASTA used in the matching and naming step.

- `workflow_files/run_result/miRDeep2_result_table.xlsx`
  Raw miRDeep2 discovery result table.

- `workflow_files/run_result/miRNA_quantifier_expression_table.xlsx`
  Full quantifier output after the renamed mature-miRNA FASTA was reused.

- `workflow_files/run_result/miRNA_count_matrix.xlsx`
  Simplified count matrix used in the miRNA limma workflow.

- `workflow_files/metadata/miRNA_sample_metadata.csv`
  miRNA sample metadata.

- `workflow_files/rna_seq/rna_gene_counts.tsv`
  RNA-seq gene count matrix.

- `workflow_files/metadata/rna_sample_metadata.tsv`
  RNA-seq sample metadata.

- `workflow_files/targets/miRNA_target_predictions.xlsx`
  psRNATarget output used in the correlation steps.

- `workflow_files/annotation/protein_annotation_lookup.tsv`
  Annotation table used to attach protein-level annotation to targets.

- `workflow_files/annotation/protein_to_transcript_lookup.xlsx`
  Lookup table linking proteins and transcript accessions.

## Figures included in this folder

- `record_only_files/figure-gfm/figure_01_rna_heatmap.png`
- `record_only_files/figure-gfm/figure_03_miRNA_mds.png`
- `record_only_files/figure-gfm/figure_04_miRNA_heatmap.png`
- `record_only_files/figure-gfm/figure_05_negative_correlation_developmental.png`
- `record_only_files/figure-gfm/figure_06_positive_correlation_developmental.png`
- `record_only_files/figure-gfm/figure_s01_miRNA_mds_with_outlier.png`
- `record_only_files/figure-gfm/figure_s02_negative_correlation_all_stages.png`
- `record_only_files/figure-gfm/figure_s03_positive_correlation_all_stages.png`

## External documentation

- miRDeep2: [documentation](https://www.mdc-berlin.de/content/mirdeep2-documentation), [GitHub](https://github.com/rajewsky-lab/mirdeep2)
- Bowtie: [manual](https://bowtie-bio.sourceforge.net/manual.shtml)
- psRNATarget: [server](https://www.zhaolab.org/psRNATarget/home), [help](https://www.zhaolab.org/psRNATarget/help)
- edgeR: [Bioconductor](https://bioconductor.org/packages/release/bioc/html/edgeR.html)
- limma: [Bioconductor](https://bioconductor.org/packages/release/bioc/html/limma.html)
- ComplexHeatmap: [Bioconductor](https://bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html)
