# Step 01 — Known or novel miRNA alignment and naming

This step starts from the raw miRDeep2 result table and the known miRNA reference FASTA. Its job is to add the columns that show:

- whether each mature sequence matched a known miRNA
- the sequence identity to that known miRNA
- the aligned query sequence
- the aligned known sequence
- the alignment marks showing matches and mismatches
- the final name used downstream

The upstream miRDeep2 suite is documented here: [miRDeep2 documentation](https://www.mdc-berlin.de/content/mirdeep2-documentation) and [miRDeep2 GitHub](https://github.com/rajewsky-lab/mirdeep2).

## Inputs

- `workflow_files/run_result/miRDeep2_result_table.xlsx`
- `workflow_files/reference/known_miRNA_reference.fasta`

## Key operations

### 1. Load the raw miRDeep2 table

```r
library(readxl)
library(dplyr)

miRdeep_df <- read_excel("workflow_files/run_result/miRDeep2_result_table.xlsx")
miRdeep_clean <- miRdeep_df
```

### 2. Read the known miRNA FASTA into a simple two-column table

```r
known_fasta <- "workflow_files/reference/known_miRNA_reference.fasta"
lines <- readLines(known_fasta)

known_headers <- lines[grepl("^>", lines)]
known_seqs    <- lines[!grepl("^>", lines)]

known_df <- data.frame(
  known_name = sub("^>", "", known_headers),
  known_seq  = known_seqs,
  stringsAsFactors = FALSE
)
```

### 3. Compare each mature miRNA against the known reference set

This was the core custom step. The comparison kept the overlapping part of each pair, counted exact base matches, and stored the best-scoring known miRNA for each mature sequence.

```r
miRdeep_clean$Known_match <- NA_character_
miRdeep_clean$Known_match_identity <- NA_real_
miRdeep_clean$Known_align_query <- NA_character_
miRdeep_clean$Known_align_known <- NA_character_
miRdeep_clean$Known_align_marks <- NA_character_

for (i in seq_len(nrow(miRdeep_clean))) {
  query_seq <- miRdeep_clean$`mature miRNA sequence`[i]

  best_name <- NA_character_
  best_identity <- -Inf
  best_query <- NA_character_
  best_known <- NA_character_
  best_marks <- NA_character_

  for (j in seq_len(nrow(known_df))) {
    known_seq <- known_df$known_seq[j]

    overlap_len <- min(nchar(query_seq), nchar(known_seq))
    query_core  <- substr(query_seq, 1, overlap_len)
    known_core  <- substr(known_seq, 1, overlap_len)

    query_chars <- strsplit(query_core, "")[[1]]
    known_chars <- strsplit(known_core, "")[[1]]
    match_vec   <- query_chars == known_chars

    identity <- sum(match_vec) / max(nchar(query_seq), nchar(known_seq))
    marks <- paste(ifelse(match_vec, "|", "."), collapse = "")

    if (identity > best_identity) {
      best_name <- known_df$known_name[j]
      best_identity <- identity
      best_query <- query_core
      best_known <- known_core
      best_marks <- marks
    }
  }

  miRdeep_clean$Known_match[i] <- best_name
  miRdeep_clean$Known_match_identity[i] <- best_identity
  miRdeep_clean$Known_align_query[i] <- best_query
  miRdeep_clean$Known_align_known[i] <- best_known
  miRdeep_clean$Known_align_marks[i] <- best_marks
}
```

### 4. Keep known names where there is a match, and assign new names to the remaining novel entries

```r
miRdeep_clean$is_known <- !is.na(miRdeep_clean$Known_match)

miRdeep_clean$NewNameFinal <- NA_character_
miRdeep_clean$NewNameFinal[miRdeep_clean$is_known] <-
  miRdeep_clean$Known_match[miRdeep_clean$is_known]

novel_index <- which(!miRdeep_clean$is_known)
miRdeep_clean$NewNameFinal[novel_index] <-
  paste0("mir_novel_", seq(7000, by = 1, length.out = length(novel_index)))
```

## 5. Write the mature-miRNA FASTA used in the later quantifier run

This file was written from the final names and mature sequences after the naming step was complete.

```r
miRdeep_clean$fasta_name <- miRdeep_clean$NewNameFinal

fa_out <- "workflow_intermediate/miRNA_mature_reference.fa"
con <- file(fa_out, open = "w")

for (i in seq_len(nrow(miRdeep_clean))) {
  cat(
    ">", miRdeep_clean$fasta_name[i], "\n",
    miRdeep_clean$`consensus mature sequence`[i], "\n",
    file = con, sep = ""
  )
}

close(con)
```

## 6. Run the later quantifier step using the mature-miRNA FASTA

This was the HPC follow-up step that created the sample-by-sample miRNA expression table used to derive the final count matrix.

```bash
quantifier.pl \
  -p hpc_intermediate/identified_precursors.fa \
  -m workflow_intermediate/miRNA_mature_reference.fa \
  -r hpc_intermediate/reads_collapsed.fa \
  -y Adig_reads6_run13_41_12
```

This produced the full quantifier export bundled here as `workflow_files/run_result/miRNA_quantifier_expression_table.xlsx`.

## 7. Prepare the simplified count matrix used in Step 02

The limma workflow did not use the full quantifier export directly. It used the simplified table bundled here as `workflow_files/run_result/miRNA_count_matrix.xlsx`, which keeps the miRNA identifier column and the sample count columns only.

## 8. Write the named miRNA table used by the next R step

```r
library(writexl)
writexl::write_xlsx(miRdeep_clean, "workflow_intermediate/miRNA_named_table.xlsx")
```

## Output used by the next step

The downstream miRNA differential-expression step uses:

- `workflow_intermediate/miRNA_named_table.xlsx`
- `workflow_files/run_result/miRNA_count_matrix.xlsx`
