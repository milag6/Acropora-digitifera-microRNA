# Step 00 — Small RNA preprocessing and miRDeep2 discovery on HPC

This step is the command-line part that happened before the R naming and plotting workflow. It prepares the genome reference, collapses and maps the small-RNA reads, and runs miRDeep2 to generate the raw candidate table used in Step 01.

Environment setup details were left out on purpose. This record keeps only the command path itself.

For the full tool manuals, see the [miRDeep2 documentation](https://www.mdc-berlin.de/content/mirdeep2-documentation), the [miRDeep2 GitHub repository](https://github.com/rajewsky-lab/mirdeep2), and the [Bowtie manual](https://bowtie-bio.sourceforge.net/manual.shtml).

## Inputs

- `hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna`
- `workflow_files/hpc_inputs/sample_manifest.txt`
- `workflow_files/reference/known_miRNA_reference.fasta`

The sample config file is a two-column text file with one FASTQ path and one sample name per line.

## 1. Check that genome FASTA headers do not contain spaces

```bash
GENOME="hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna"

if grep -qE '^>.*[[:space:]]' "${GENOME}"; then
  sed '/^>/ s/[[:space:]].*$//' "${GENOME}" > hpc_reference/GCA_000222465.2_Adig_1.1_genomic.noSpace.fna
fi
```

## 2. Build the Bowtie index for the genome reference

```bash
bowtie-build \
  hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna \
  hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna
```

## 3. Collapse, trim, and map reads with `mapper.pl`

```bash
mapper.pl workflow_files/hpc_inputs/sample_manifest.txt \
  -d -e -i -j \
  -k TGGAATTCTCGGGTGCCAAGG \
  -l 18 \
  -h -m -n \
  -p hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna \
  -s hpc_intermediate/reads_collapsed.fa \
  -t hpc_intermediate/reads_vs_genome.arf
```

This produces the collapsed read FASTA and the mapped `.arf` file that miRDeep2 needs.

## 4. Run miRDeep2 on the mapped reads

```bash
miRDeep2.pl \
  hpc_intermediate/reads_collapsed.fa \
  hpc_reference/GCA_000222465.2_Adig_1.1_genomic.noSpace.fna \
  hpc_intermediate/reads_vs_genome.arf \
  workflow_files/reference/known_miRNA_reference.fasta \
  none \
  none \
  -g -1
```

The HPC scripts in the project folder also included a second run without `-g -1`. The key point for the workflow record is that miRDeep2 was run after `mapper.pl` using the collapsed reads, genome reference, mapping file, and known-miRNA reference.

## Output used by the next step

The downstream workflow starts from the miRDeep2 result table exported from this discovery step, bundled here as `workflow_files/run_result/miRDeep2_result_table.xlsx`.

The later quantifier command is documented in Step 01, because it depended on the mature-miRNA FASTA written after the final naming step.
