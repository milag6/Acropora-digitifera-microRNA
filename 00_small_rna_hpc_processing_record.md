# Step 00 — Small RNA preprocessing and miRDeep2 discovery

This is the command-line part of the workflow that happened before the R analysis files. It prepares the genome reference, collapses and maps the small-RNA reads, and runs miRDeep2 to generate the raw candidate table used in Step 01.

The full environment setup was left out on purpose. What is kept here is the command path itself and the files that moved into the next step.

## Main inputs

- `hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna`
- `workflow_files/hpc_inputs/sample_manifest.txt`
- `workflow_files/reference/known_miRNA_reference.fasta`

## 1. Clean genome FASTA headers if needed

```bash
GENOME="hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna"

if grep -qE '^>.*[[:space:]]' "${GENOME}"; then
  sed '/^>/ s/[[:space:]].*$//' "${GENOME}" >             hpc_reference/GCA_000222465.2_Adig_1.1_genomic.noSpace.fna
fi
```

## 2. Build the Bowtie index

```bash
bowtie-build           hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna           hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna
```

## 3. Collapse, trim, and map reads with `mapper.pl`

```bash
mapper.pl workflow_files/hpc_inputs/sample_manifest.txt           -d -e -i -j           -k TGGAATTCTCGGGTGCCAAGG           -l 18           -h -m -n           -p hpc_reference/GCA_000222465.2_Adig_1.1_genomic.fna           -s hpc_intermediate/reads_collapsed.fa           -t hpc_intermediate/reads_vs_genome.arf
```

This is the step that creates the collapsed read FASTA and the mapped `.arf` file required by miRDeep2.

## 4. Run miRDeep2 discovery

```bash
miRDeep2.pl           hpc_intermediate/reads_collapsed.fa           hpc_reference/GCA_000222465.2_Adig_1.1_genomic.noSpace.fna           hpc_intermediate/reads_vs_genome.arf           workflow_files/reference/known_miRNA_reference.fasta           none           none           -g -1
```

## Output carried into Step 01

The key output of this step was the raw miRDeep2 result table:

- `workflow_files/run_result/miRDeep2_result_table.xlsx`

The later `quantifier.pl` command is shown in Step 01 because it uses the mature-miRNA FASTA created only after the naming step was finished.
