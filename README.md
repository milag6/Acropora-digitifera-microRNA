# microRNA record-only workflow

This folder is the publication-facing record of the microRNA workflow used in the submission version of the paper.

It is meant to show what each step did, which files were used, which files were generated, and which figures came from each part of the analysis.

## What This Folder Is

- A record-only version of the workflow for publication and GitHub.
- A cleaned description of the actual analysis path used for the paper figures.
- A place where file names were simplified so the workflow is readable without machine-specific paths.

## What This Folder Is Not

- It is not the runnable project.
- It is not a frozen software environment.
- It does not include saved objects, temporary exports, or every exploratory side step.
- It does not include the Venn diagram because that figure is not part of the submission version of the paper.

## Workflow At A Glance

| Step | File | What it does | Main handoff to the next step | Figures |
| --- | --- | --- | --- | --- |
| 00 | `00_small_rna_hpc_processing_record.md` | Documents the HPC preprocessing and miRDeep2 discovery run that produced the raw candidate table. | `workflow_files/run_result/miRDeep2_result_table.xlsx` | none |
| 01 | `01_known_or_novel_alignment_and_naming_record.md` | Adds the known/novel assignment, alignment columns, mismatch marks, and final miRNA names. Also writes the mature-miRNA FASTA later used for quantifier. | `workflow_intermediate/miRNA_named_table.xlsx` and `workflow_intermediate/miRNA_mature_reference.fa` | none |
| 02 | `02_miRNA_differential_expression_record.md` | Uses the simplified miRNA count matrix and the named miRNA table to make the final miRNA differential-expression results. | significant miRNA matrix used in Steps 04 to 07 | Figure 3, Figure 4, Figure S1 |
| 03 | `03_mRNA_heatmap_record.md` | Fits the mRNA limma-voom model and produces the RNA heatmap. | significant mRNA matrix used in Steps 04 to 07 | Figure 1 |
| 04 | `04_negative_correlation_all_stages_record.md` | Finds negatively correlated predicted target pairs across all stages. | annotated negative-correlation pair set | Figure S2 |
| 05 | `05_negative_correlation_developmental_record.md` | Restricts the negative-correlation workflow to the developmental-stage figure used in the main paper. | developmental negative-correlation pair set | Figure 5 |
| 06 | `06_positive_correlation_all_stages_record.md` | Finds positively correlated predicted target pairs across all stages. | annotated positive-correlation pair set | Figure S3 |
| 07 | `07_positive_correlation_developmental_record.md` | Restricts the positive-correlation workflow to the developmental-stage figure used in the main paper. | developmental positive-correlation pair set | Figure 6 |

## Important File Handoffs

The workflow uses several related miRNA tables, and they are not the same thing.

- `workflow_files/run_result/miRDeep2_result_table.xlsx`: the raw miRDeep2 candidate table from the discovery run.
- `workflow_intermediate/miRNA_named_table.xlsx`: the Step 01 output where known/novel status, alignment columns, and final names were added.
- `workflow_files/run_result/miRNA_quantifier_expression_table.xlsx`: the full quantifier export across samples.
- `workflow_files/run_result/miRNA_count_matrix.xlsx`: the simplified count matrix actually used in the limma workflow in Step 02.

There is one important round-trip in the workflow:

1. Step 00 creates the raw miRDeep2 result table.
2. Step 01 reads that table and produces the final naming table plus a mature-miRNA FASTA.
3. That mature-miRNA FASTA is then used in a later quantifier run.
4. The quantifier output is simplified into the miRNA count matrix used in Step 02.

## Bundled Source Files

| Record path used here | Original project file name | What it actually is | First used in |
| --- | --- | --- | --- |
| `workflow_files/hpc_inputs/sample_manifest.txt` | `config_2025.txt` | Small-RNA sample manifest for mapper.pl. Two-column project file listing one FASTQ file name and one sample identifier per line | Step 00 |
| `workflow_files/run_result/miRDeep2_result_table.xlsx` | `result_23_11_2025_t_13_41_12.xlsx` | miRDeep2 discovery result table. Output of the miRDeep2 discovery run from 23 Nov 2025 at 13:41:12 | Step 01 |
| `workflow_files/run_result/miRNA_quantifier_expression_table.xlsx` | `miRNAs_expressed_all_samples_Adig_reads6_run13_41_12.xlsx` | miRNA quantifier expression table across samples. Quantifier output produced after the Step 01 mature-miRNA FASTA was used in a follow-up HPC quantifier run | Step 01 reference only |
| `workflow_files/run_result/miRNA_count_matrix.xlsx` | `miRNAs_expressed_all_samples_Adig_reads6_run13_41_12_counts_for_R.xlsx` | Simplified miRNA count matrix used in the limma workflow. Sample-by-sample quantifier counts reshaped to keep only the miRNA identifier and sample count columns | Step 02 |
| `workflow_files/reference/known_miRNA_reference.fasta` | `clean_milRNA_known_for_paper_quantifier.fasta` | Known-miRNA reference FASTA used for miRDeep2 naming and matching. Curated known-miRNA reference list used in the project | Steps 00 and 01 |
| `workflow_files/targets/miRNA_target_predictions.xlsx` | `2026_x2_5_miRNA_targets_new_names_psRNATargetJob-1764822458633784.xlsx` | miRNA target-prediction result table. psRNATarget output with the renamed miRNA set used in the paper | Steps 04 to 07 |
| `workflow_files/annotation/protein_annotation_lookup.tsv` | `annotation_table.tsv` | Protein annotation lookup keyed by protein accession. Curated protein-annotation table used to attach UniProt-style annotation to predicted targets | Steps 04 to 07 |
| `workflow_files/annotation/protein_to_transcript_lookup.xlsx` | `protein_to_gene_using_gpff_with_excel_magic.xlsx` | Protein-to-transcript accession lookup. Lookup table linking protein accessions to the transcript accessions used in the target-prediction table | Steps 04 to 07 |
| `workflow_files/metadata/miRNA_sample_metadata.csv` | `metadataAD.csv` | miRNA sample metadata. Sample metadata used to rename A01-Axx columns and define developmental stages and tanks | Step 02 |
| `workflow_files/metadata/rna_sample_metadata.tsv` | `samples.tsv` | RNA-seq sample metadata. Sample metadata used in the mRNA limma-voom analysis | Step 03 |
| `workflow_files/rna_seq/rna_gene_counts.tsv` | `acropora_STAR_gene_counts.rn.tsv` | RNA-seq gene count table. STAR gene-count export used in the mRNA differential-expression analysis | Step 03 |

## Generated Intermediate Names Used In The Record

These names are important for understanding the handoff between steps, but they were not bundled here because they are generated during the workflow rather than being starting inputs.

| Generated name used in the record | Created in | Used next in | What it is |
| --- | --- | --- | --- |
| `workflow_intermediate/miRNA_named_table.xlsx` | Step 01 | Step 02 | Named miRNA table with the known/novel calls and alignment columns added. |
| `workflow_intermediate/miRNA_mature_reference.fa` | Step 01 | later quantifier run | Mature-miRNA FASTA written from the final names and mature sequences. |

## HPC-Only Reference Names Mentioned In The Record

These names are kept so the command path is understandable, but the large raw or HPC-only files themselves were not bundled into this publication record folder.

| Relative name used in the record | What it refers to |
| --- | --- |
| `hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna` | Genome FASTA used to build the Bowtie index for the small-RNA mapping step |
| `hpc_intermediate/reads_collapsed.fa` | Collapsed read FASTA used in the miRDeep2 and quantifier steps on HPC |
| `hpc_intermediate/reads_vs_genome.arf` | Mapped small-RNA reads in ARF format used by miRDeep2 |
| `hpc_intermediate/identified_precursors.fa` | miRDeep2 precursor FASTA later used in the quantifier step |

## External Documentation

These links point to the main tool documentation so the record here can stay short and workflow-focused.

| Tool or package | What it was used for here | Link |
| --- | --- | --- |
| miRDeep2 | Small-RNA discovery, `mapper.pl`, `miRDeep2.pl`, and `quantifier.pl` | [documentation](https://www.mdc-berlin.de/content/mirdeep2-documentation), [GitHub](https://github.com/rajewsky-lab/mirdeep2) |
| Bowtie | Building the genome index used during small-RNA mapping | [manual](https://bowtie-bio.sourceforge.net/manual.shtml) |
| psRNATarget | Predicting miRNA-target pairs used in the correlation steps | [server](https://www.zhaolab.org/psRNATarget/home), [help](https://www.zhaolab.org/psRNATarget/help), [citation](https://www.zhaolab.org/psRNATarget/citation) |
| edgeR | Count normalization and count-based model setup in the miRNA and mRNA analyses | [package page](https://bioconductor.org/packages/release/bioc/html/edgeR.html) |
| limma | `voom`, linear modeling, empirical Bayes statistics, and differential-expression testing | [package page](https://bioconductor.org/packages/release/bioc/html/limma.html) |
| ComplexHeatmap | Final heatmaps for the miRNA, mRNA, and correlation figures | [package page](https://www.bioconductor.org/packages/release/bioc/html/ComplexHeatmap.html) |

## Figures Included Here

- `record_only_files/figure-gfm/figure_01_rna_heatmap.png`: final RNA heatmap from Step 03.
- `record_only_files/figure-gfm/figure_03_miRNA_mds.png`: final miRNA MDS plot from Step 02.
- `record_only_files/figure-gfm/figure_04_miRNA_heatmap.png`: final miRNA heatmap from Step 02.
- `record_only_files/figure-gfm/figure_05_negative_correlation_developmental.png`: main negative-correlation developmental figure from Step 05.
- `record_only_files/figure-gfm/figure_06_positive_correlation_developmental.png`: main positive-correlation developmental figure from Step 07.
- `record_only_files/figure-gfm/figure_s01_miRNA_mds_with_outlier.png`: supplementary miRNA MDS plot including the removed outlier sample from Step 02.
- `record_only_files/figure-gfm/figure_s02_negative_correlation_all_stages.png`: supplementary all-stage negative-correlation figure from Step 04.
- `record_only_files/figure-gfm/figure_s03_positive_correlation_all_stages.png`: supplementary all-stage positive-correlation figure from Step 06.
