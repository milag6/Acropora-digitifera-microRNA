# Step 01 — Known or novel miRNA alignment and naming

This step starts from the raw miRDeep2 result table and the known-miRNA reference FASTA. Its job is to:

- compare each mature miRNA sequence to the known reference set
- add the columns showing the best known match and the sequence similarity
- store the aligned query, aligned known sequence, and match or mismatch marks
- assign the final names carried into the downstream count matrix and differential-expression workflow

This is the main custom matching and naming step in the workflow.

## Main inputs

- `workflow_files/run_result/miRDeep2_result_table.xlsx`
- `workflow_files/reference/known_miRNA_reference.fasta`

## 1. Load the raw miRDeep2 table

```r
library(readxl)
library(dplyr)

miRdeep_result <- read_xlsx("workflow_files/run_result/miRDeep2_result_table.xlsx")
miRdeep_clean <- as.data.frame(miRdeep_result)
```

## 2. Read the known-miRNA FASTA into a simple table

The known reference FASTA was read into two vectors: one for the names and one for the sequences.

```r
known_fasta <- "workflow_files/reference/known_miRNA_reference.fasta"
lines <- readLines(known_fasta)

k_names <- character()
k_seqs  <- character()
name <- NA_character_
buf  <- character()

for (ln in lines) {
  ln <- trimws(ln)
  if (ln == "") next

  if (substr(ln, 1, 1) == ">") {
    if (!is.na(name)) {
      k_names <- c(k_names, name)
      k_seqs  <- c(k_seqs, toupper(gsub("T", "U", paste(buf, collapse = ""))))
    }
    name <- substr(ln, 2, nchar(ln))
    buf <- character()
  } else {
    buf <- c(buf, ln)
  }
}

if (!is.na(name)) {
  k_names <- c(k_names, name)
  k_seqs  <- c(k_seqs, toupper(gsub("T", "U", paste(buf, collapse = ""))))
}
```

## 3. Align each mature sequence to the known reference set

The workflow used the overlapping core of the mature sequence and each known reference, then kept the best-scoring match. The alignment strings and match marks were written back into the table.

```r
max_core_mismatches <- 2

align_core <- function(q, k) {
  q <- toupper(gsub("T", "U", q))
  k <- toupper(gsub("T", "U", k))
  lq <- nchar(q)
  lk <- nchar(k)

  if (lq == 0 || lk == 0) {
    return(list(
      q_align = "", k_align = "", marks = "",
      identity_core = 0, mismatches_core = Inf
    ))
  }

  if (lq >= lk) {
    long <- q
    short <- k
    long_is_q <- TRUE
  } else {
    long <- k
    short <- q
    long_is_q <- FALSE
  }

  Llong <- nchar(long)
  Lshort <- nchar(short)
  long_vec <- strsplit(long, "")[[1]]
  short_raw <- strsplit(short, "")[[1]]

  best_matches_core <- -1
  best_mism_core <- Inf
  best_off <- 0

  for (off in 0:(Llong - Lshort)) {
    matches_core <- 0
    mism_core <- 0
    for (i in 1:Lshort) {
      if (long_vec[off + i] == short_raw[i]) {
        matches_core <- matches_core + 1
      } else {
        mism_core <- mism_core + 1
      }
    }

    if (mism_core < best_mism_core ||
        (mism_core == best_mism_core && matches_core > best_matches_core)) {
      best_mism_core <- mism_core
      best_matches_core <- matches_core
      best_off <- off
    }
  }

  identity_core <- best_matches_core / Lshort

  short_vec <- rep("-", Llong)
  for (i in 1:Lshort) {
    short_vec[best_off + i] <- short_raw[i]
  }

  marks_vec <- character(Llong)
  for (i in 1:Llong) {
    if (short_vec[i] == "-") {
      marks_vec[i] <- "."
    } else if (short_vec[i] == long_vec[i]) {
      marks_vec[i] <- "|"
    } else {
      marks_vec[i] <- "."
    }
  }

  long_str <- paste(long_vec, collapse = "")
  short_str <- paste(short_vec, collapse = "")
  marks_str <- paste(marks_vec, collapse = "")

  if (long_is_q) {
    q_align <- long_str
    k_align <- short_str
  } else {
    q_align <- short_str
    k_align <- long_str
  }

  list(
    q_align = q_align,
    k_align = k_align,
    marks = marks_str,
    identity_core = identity_core,
    mismatches_core = best_mism_core
  )
}

miRdeep_clean$Known_match <- NA_character_
miRdeep_clean$Known_match_identity <- NA_real_
miRdeep_clean$Known_align_query <- NA_character_
miRdeep_clean$Known_align_known <- NA_character_
miRdeep_clean$Known_align_marks <- NA_character_

for (i in seq_len(nrow(miRdeep_clean))) {
  m <- miRdeep_clean$`consensus mature sequence`[i]
  m <- toupper(gsub("T", "U", m))
  if (is.na(m) || m == "") next

  best_idx <- NA_integer_
  best_align <- NULL
  best_id <- -1

  for (j in seq_along(k_seqs)) {
    al <- align_core(m, k_seqs[j])
    if (al$identity_core > best_id) {
      best_id <- al$identity_core
      best_idx <- j
      best_align <- al
    }
  }

  if (is.null(best_align) || best_align$mismatches_core > max_core_mismatches) next

  miRdeep_clean$Known_match[i] <- k_names[best_idx]
  miRdeep_clean$Known_match_identity[i] <- best_align$identity_core
  miRdeep_clean$Known_align_query[i] <- best_align$q_align
  miRdeep_clean$Known_align_known[i] <- best_align$k_align
  miRdeep_clean$Known_align_marks[i] <- best_align$marks
}
```

## 4. Drop low-confidence novel entries that also have no known match

This filtering step removed only novel entries that were both weak candidates and not supported by the similarity search.

```r
is_novel <- miRdeep_clean$novel_known == "novel"

score <- miRdeep_clean$`miRDeep2 score`
low_score <- !is.na(score) & score < 10

total_reads <- miRdeep_clean$`total read count`
low_count <- !is.na(total_reads) & total_reads < 50

has_match <- !is.na(miRdeep_clean$Known_match)

# Only weak novel calls with no known-miRNA support are removed at this stage.
drop <- is_novel & (low_score | low_count) & !has_match
miRdeep_clean <- miRdeep_clean[!drop, ]
```

The ad hoc manual exclusion lists were intentionally left out of this publication-facing record. They were project-specific cleanup, not the core matching method itself.

## 5. Assign final names

Known matches kept their known-miRNA names. The remaining entries were given sequential novel names.

```r
has_known <- !is.na(miRdeep_clean$Known_match) &
  miRdeep_clean$Known_match != ""

miRdeep_clean$NewNameFinal <- NA_character_
# Known matches keep the matched name, while the remaining entries are numbered
# as novel miRNAs for the downstream count matrix and plots.
miRdeep_clean$NewNameFinal[has_known] <- miRdeep_clean$Known_match[has_known]

novel_idx <- which(!has_known)
miRdeep_clean$NewNameFinal[novel_idx] <- sprintf(
  "mir_novel_%d",
  7000 + seq_along(novel_idx) - 1L
)
```

## 6. Write the mature-miRNA FASTA for the later quantifier run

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

## 7. Quantifier rerun using the renamed mature-miRNA FASTA

This was the later HPC step that created the sample-by-sample miRNA expression table used to derive the final count matrix for the limma workflow.

```bash
quantifier.pl           -p hpc_intermediate/identified_precursors.fa           -m workflow_intermediate/miRNA_mature_reference.fa           -r hpc_intermediate/reads_collapsed.fa           -y Adig_reads6_run13_41_12
```

## 8. Export the named table used by Step 02

```r
library(writexl)
write_xlsx(miRdeep_clean, "workflow_intermediate/miRNA_named_table.xlsx")
```

## Files carried into the next step

- `workflow_intermediate/miRNA_named_table.xlsx`
- `workflow_intermediate/miRNA_mature_reference.fa`
- `workflow_files/run_result/miRNA_count_matrix.xlsx`
