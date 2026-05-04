# RNA-seq upstream processing

This file records the upstream RNA-seq processing that produced the gene-count matrix later used in the mRNA expression and miRNA-mRNA correlation analyses. The workflow covered raw read QC, trimming, STAR genome indexing, STAR mapping, mapping QC, and assembly of the final multi-sample count table.

For software details, see [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/), [Trim Galore](https://github.com/FelixKrueger/TrimGalore), [STAR](https://github.com/alexdobin/STAR), [samtools](https://www.htslib.org/doc/samtools.html), [RSeQC](https://rseqc.sourceforge.net/), and [MultiQC](https://docs.seqera.io/multiqc/).

## Main inputs

- `*_R1_001.fastq.gz`
- `*_R2_001.fastq.gz`
- `adig.fasta`
- `adig.gtf`
- `adig.bed`

## Step 1. Raw read QC

FastQC was used to inspect the raw paired-end reads before trimming.

```bash
# Run FastQC across the compressed raw read files before trimming.
fastqc \
  -q \
  -t 40 \
  -o 01_Raw_Read_QC \
  *.fastq.gz
```

## Step 2. Adapter and quality trimming

Trim Galore was run sample by sample on the paired-end reads. It kept unpaired reads and also wrote FastQC reports for the trimmed files.

```bash
# Trim paired-end reads and keep orphaned mates generated during trimming.
trim_galore \
  --paired \
  --retain_unpaired \
  --fastqc \
  --length 30 \
  --cores 4 \
  -o 02_Trimmed_Trimgalore \
  A0_S1_R1_001.fastq.gz \
  A0_S1_R2_001.fastq.gz
```

The STAR mapping step then used:

- `*_R1_001_val_1.fq.gz`
- `*_R2_001_val_2.fq.gz`

## Step 3. STAR genome index generation

The STAR genome index was built from the *Acropora digitifera* genome FASTA together with the GTF annotation.

```bash
# Build the STAR genome index once so all trimmed libraries can be mapped
# against the same genome and splice-junction annotation.
STAR \
  --runThreadN 128 \
  --runMode genomeGenerate \
  --genomeDir STAR_genome_index_gtf \
  --genomeFastaFiles adig.fasta \
  --genomeSAindexNbases 13 \
  --sjdbGTFfile adig.gtf \
  --sjdbOverhang 149
```

## Step 4. STAR read mapping and per-sample gene counting

The trimmed read pairs were mapped as a SLURM array. STAR also wrote the per-sample gene-count files used later to build the full count matrix.

```bash
# Map each trimmed read pair, write a sorted genomic BAM, and ask STAR to
# output the per-sample gene counts.
STAR \
  --runThreadN 20 \
  --genomeDir STAR_genome_index_gtf \
  --readFilesCommand zcat \
  --quantMode GeneCounts \
  --outSAMtype BAM SortedByCoordinate \
  --outFileNamePrefix A0 \
  --readFilesIn \
    A0_S1_R1_001_val_1.fq.gz \
    A0_S1_R2_001_val_2.fq.gz
```

This step produced, for each sample:

- `Aligned.sortedByCoord.out.bam`
- `ReadsPerGene.out.tab`

## Step 5. Post-mapping QC

The STAR BAM files were indexed and checked with samtools and RSeQC. After the per-sample QC jobs finished, the outputs were summarised with MultiQC.

```bash
# Index the BAM and collect the main alignment summary.
samtools index A0Aligned.sortedByCoord.out.bam
samtools flagstat A0Aligned.sortedByCoord.out.bam > A0_flagstat.txt

# Use the BED annotation to check feature distribution, gene-body coverage,
# and transcript integrity on the mapped reads.
bam_stat.py \
  -i A0Aligned.sortedByCoord.out.bam \
  > A0_bam_stat.txt

read_distribution.py \
  -r adig.bed \
  -i A0Aligned.sortedByCoord.out.bam \
  > A0_read_distribution.txt

geneBody_coverage.py \
  -i A0Aligned.sortedByCoord.out.bam \
  -r adig.bed \
  -o A0_geneBodyCoverage

tin.py \
  -i A0Aligned.sortedByCoord.out.bam \
  -r adig.bed
```

```bash
# Summarise the per-sample mapping QC outputs after all QC jobs completed.
multiqc \
  -ip \
  --filename multiQC_mapping \
  .
```

## Step 6. Final gene-count matrix assembly

The last shell step merged the per-sample STAR `ReadsPerGene.out.tab` files into one multi-sample count matrix. The original script filename mentioned `htseq`, but the code here was merging STAR gene-count outputs rather than running `htseq-count`.

```bash
# Start the matrix with the gene identifiers from the first STAR count table.
init=$(ls -1 | head -1)
echo -e "Sample\n$(cat ${init}/*Gene*tab)" | \
  awk '{ print $1 }' \
  > acropora_STAR_gene_counts.tsv

# Add one sample column at a time by joining on the gene identifier.
for dir in *; do
  name=$(echo ${dir} | sed 's|.*gtf/||')
  if [ ${name} != "acropora_STAR_gene_counts.tsv" ]; then
    join -t $'\t' \
      acropora_STAR_gene_counts.tsv \
      <(
        echo -e "Sample\t${name}\t${name}\t${name}\n$(cat ${name}/*Gene*tab)" | \
          awk -v OFS='\t' '{ print $1, $2 }'
      ) \
      >> acropora_STAR_gene_counts.tmp
    mv acropora_STAR_gene_counts.tmp acropora_STAR_gene_counts.tsv
  fi
done
```

## Output carried into the downstream RNA analysis

- `acropora_STAR_gene_counts.tsv`

This upstream count matrix later fed into the project copy used in the downstream RNA and correlation analyses:

- `acropora_STAR_gene_counts.rn.tsv`
