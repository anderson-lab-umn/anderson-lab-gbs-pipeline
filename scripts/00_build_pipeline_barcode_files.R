#!/usr/bin/env Rscript

################################################################################
# Anderson Lab GBS Pipeline
# 00_build_pipeline_barcode_files.R
#
# Builds pipeline-ready, per-pool barcode files (<pop>_pool<N>.txt) from two
# simple input files:
#
#   1) A SAMPLE MANIFEST: one row per physical well, giving which pool it was
#      sequenced in, which pair of barcode plates ("BCcombo") tagged it, its
#      well position, and its LineID.
#         Required columns (any order, matched by name): Pool, BCcombo, well, LineID
#
#   2) A BARCODE PLATE REFERENCE: one row per (Plate, Well) giving the
#      barcode+cutsite sequence used at that position, for plates A-P.
#         Required columns (any order, matched by name): Plate, Well, BarcodeCutsite
#         (an optional "sort" column, if present, is used to order the output
#          the same way the barcode reference workbook has always been sorted)
#
# For each manifest row, two output records are generated -- one for each
# letter of BCcombo (e.g. "AB" -> a Plate A record and a Plate B record),
# both tied to the same LineID. Within each pool, any barcode sequence that
# is used more than once has ALL of its records removed (not just the
# extras) -- duplicate barcodes cannot be reliably demultiplexed, so no
# record using that barcode can be trusted in that pool. This is evaluated
# separately per pool; the same barcode is reused across pools intentionally
# (each pool is demultiplexed independently) and is not a duplicate across
# pools.
#
# OUTPUT: one file per pool, <pop>_pool<N>.txt, written to output_dir.
#   - Two tab-separated columns: BarcodeCutsite, FileName
#   - No header row, no trailing blank line, LF line endings only
#   - Every field is stripped of leading/trailing whitespace, non-breaking
#     spaces, zero-width characters, and stray carriage returns before
#     writing, so the file is safe to hand directly to sabre.
#
# USAGE
#   Edit the CONFIGURATION block below and run:
#       Rscript 00_build_pipeline_barcode_files.R
#   ...or override any of the paths from the command line:
#       Rscript 00_build_pipeline_barcode_files.R \
#           --pop <pop> \
#           --manifest sample_manifest.txt \
#           --reference GBS_barcode_plate_reference_A-P.txt \
#           --outdir <PROJECT_ROOT>/wheat/<pop>/keyDir
################################################################################

## ---------------------------------------------------------------------------
## CONFIGURATION -- edit these defaults, or override via command-line flags
## ---------------------------------------------------------------------------
cfg <- list(
  pop        = "POP",
  manifest   = "sample_manifest.txt",
  reference  = "GBS_barcode_plate_reference_A-P.txt",
  outdir     = "."
)

## ---------------------------------------------------------------------------
## Parse optional command-line overrides (base R only, no external packages)
## ---------------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  flag_map <- c("--pop" = "pop", "--manifest" = "manifest",
                "--reference" = "reference", "--outdir" = "outdir")
  i <- 1
  while (i <= length(args)) {
    flag <- args[i]
    if (flag %in% names(flag_map) && i < length(args)) {
      cfg[[flag_map[[flag]]]] <- args[i + 1]
      i <- i + 2
    } else {
      i <- i + 1
    }
  }
}

cat("================================================================\n")
cat("Anderson Lab GBS Pipeline -- Barcode File Builder\n")
cat("================================================================\n")
cat("Population/project prefix : ", cfg$pop, "\n")
cat("Sample manifest file      : ", cfg$manifest, "\n")
cat("Barcode reference file    : ", cfg$reference, "\n")
cat("Output directory          : ", cfg$outdir, "\n")
cat("================================================================\n\n")

if (cfg$pop == "POP") stop("Set the project name: edit 'pop' in the CONFIGURATION block or pass --pop <pop>.")
if (!file.exists(cfg$manifest))  stop("Manifest file not found: ", cfg$manifest)
if (!file.exists(cfg$reference)) stop("Reference file not found: ", cfg$reference)
if (!dir.exists(cfg$outdir)) dir.create(cfg$outdir, recursive = TRUE)

## ---------------------------------------------------------------------------
## Helper: clean a character vector of invisible/problem characters
##   - stray \r (from Windows line endings, or pasted-in text)
##   - non-breaking spaces (U+00A0) and other Unicode spaces
##   - zero-width spaces/joiners (U+200B, U+200C, U+200D, U+FEFF)
##   - leading/trailing whitespace (applied last, after the above)
## ---------------------------------------------------------------------------
clean_field <- function(x) {
  x <- as.character(x)
  # An empty cell at the end of a row is dropped when the row is split on
  # tabs, and the padding step then fills it with R's missing value (NA).
  # Turn those back into empty strings so an empty LineID stays empty
  # (and is skipped) instead of becoming a sample literally named "NA".
  x[is.na(x)] <- ""
  x <- gsub("\r", "", x, fixed = TRUE)
  x <- gsub("[\u00A0\u2007\u202F]", " ", x)          # non-breaking/other spaces -> regular space
  x <- gsub("[\u200B\u200C\u200D\uFEFF]", "", x)      # zero-width characters -> removed
  x <- gsub("\t", "", x, fixed = TRUE)                # stray embedded tabs -> removed
  x <- trimws(x)
  x
}

## ---------------------------------------------------------------------------
## Robust tab-delimited file reader: reads raw lines, strips \r itself
## (rather than relying on read.table's newline handling), then splits.
## Blank lines are dropped. Returns a data.frame of character columns.
## ---------------------------------------------------------------------------
read_clean_tsv <- function(path) {
  raw <- readLines(path, warn = FALSE, encoding = "UTF-8")
  raw <- gsub("\r$", "", raw)                # strip trailing CR if present
  raw <- raw[nzchar(trimws(raw))]            # drop blank lines (incl. trailing blank line)
  if (length(raw) < 2) stop("File appears to have no data rows: ", path)

  split_rows <- strsplit(raw, "\t", fixed = TRUE)
  ncol_each  <- vapply(split_rows, length, integer(1))
  max_col    <- max(ncol_each)
  # pad short rows with NA so rbind works even if a row has fewer fields
  mat <- t(vapply(split_rows, function(r) {
    length(r) <- max_col
    r
  }, character(max_col)))

  df <- as.data.frame(mat, stringsAsFactors = FALSE)
  header_vals <- unlist(df[1, ], use.names = FALSE)  # avoid ambiguous as.character() on a data.frame slice
  colnames(df) <- clean_field(header_vals)
  df <- df[-1, , drop = FALSE]
  df[] <- lapply(df, clean_field)
  rownames(df) <- NULL
  df
}

## ---------------------------------------------------------------------------
## Load inputs
## ---------------------------------------------------------------------------
manifest <- read_clean_tsv(cfg$manifest)
reference <- read_clean_tsv(cfg$reference)

required_manifest_cols <- c("Pool", "BCcombo", "well", "LineID")
missing_cols <- setdiff(required_manifest_cols, colnames(manifest))
if (length(missing_cols) > 0) {
  stop("Manifest file is missing required column(s): ", paste(missing_cols, collapse = ", "),
       "\nColumns found: ", paste(colnames(manifest), collapse = ", "))
}

required_ref_cols <- c("Plate", "Well", "BarcodeCutsite")
missing_ref_cols <- setdiff(required_ref_cols, colnames(reference))
if (length(missing_ref_cols) > 0) {
  stop("Reference file is missing required column(s): ", paste(missing_ref_cols, collapse = ", "),
       "\nColumns found: ", paste(colnames(reference), collapse = ", "))
}
has_sort_col <- "sort" %in% colnames(reference)

## Normalize well formatting in both files to <Letter><2-digit number>, e.g. "A1" -> "A01"
normalize_well <- function(w) {
  m <- regmatches(w, regexec("^([A-Ha-h])0*([0-9]{1,2})$", w))
  out <- vapply(m, function(x) {
    if (length(x) != 3) return(NA_character_)
    sprintf("%s%02d", toupper(x[2]), as.integer(x[3]))
  }, character(1))
  out
}
manifest$well_norm  <- normalize_well(manifest$well)
reference$Well_norm <- normalize_well(reference$Well)
reference$Plate      <- toupper(reference$Plate)

bad_wells_manifest <- manifest$well[is.na(manifest$well_norm) & nzchar(manifest$well)]
if (length(bad_wells_manifest) > 0) {
  warning("Could not parse ", length(bad_wells_manifest),
          " well value(s) in the manifest (expected format like 'A01'): ",
          paste(unique(bad_wells_manifest), collapse = ", "))
}

## Build a fast lookup: "<Plate><Well>" -> BarcodeCutsite (and sort index)
ref_key <- paste0(reference$Plate, "_", reference$Well_norm)
if (any(duplicated(ref_key))) {
  stop("Barcode reference file has duplicate Plate+Well entries -- fix the reference file: ",
       paste(ref_key[duplicated(ref_key)], collapse = ", "))
}
barcode_lookup <- setNames(reference$BarcodeCutsite, ref_key)
sort_lookup <- if (has_sort_col) setNames(as.numeric(reference$sort), ref_key) else NULL

## ---------------------------------------------------------------------------
## Validate and filter manifest rows
## ---------------------------------------------------------------------------
n_start <- nrow(manifest)

# Rows with a missing/invalid LineID, Pool, well, or BCcombo cannot be used.
valid_combo <- grepl("^[A-Pa-p]{2}$", manifest$BCcombo)
valid_well  <- !is.na(manifest$well_norm)
valid_pool  <- nzchar(manifest$Pool)
valid_lineid <- nzchar(manifest$LineID)

## ---------------------------------------------------------------------------
## Reject spreadsheet placeholders and error values in LineID.
##   An unused well must have an EMPTY LineID cell. Text such as NA, N/A,
##   NULL or an Excel error (#N/A, #VALUE!, #REF!, ...) would otherwise be
##   treated as a real sample. Because such a "sample" shares barcodes with
##   real samples in other wells, it also trips the duplicate-barcode filter
##   below and silently strips barcodes from real samples. LineIDs become
##   file names and VCF sample names, so only letters, digits, '.', '_' and
##   '-' are allowed.
## ---------------------------------------------------------------------------
lid <- manifest$LineID
is_placeholder <- toupper(lid) %in% c("NA", "N/A", "NULL", "NONE") | startsWith(lid, "#")
has_bad_chars  <- nzchar(lid) & !grepl("^[A-Za-z0-9._-]+$", lid)
bad_lineid <- is_placeholder | has_bad_chars
if (any(bad_lineid)) {
  bad_rows <- manifest[bad_lineid, , drop = FALSE]
  cat("ERROR: ", nrow(bad_rows), " manifest row(s) have an invalid LineID.\n", sep = "")
  cat("  Unused wells must have an EMPTY LineID cell (not NA, #N/A, #VALUE!, etc.),\n")
  cat("  and LineIDs may contain only letters, digits, '.', '_' and '-'.\n")
  n_show <- min(nrow(bad_rows), 50)
  for (i in seq_len(n_show)) {
    cat("  Pool=", bad_rows$Pool[i], " BCcombo=", bad_rows$BCcombo[i],
        " well=", bad_rows$well[i], " LineID='", bad_rows$LineID[i], "'\n", sep = "")
  }
  if (nrow(bad_rows) > n_show) cat("  ... and", nrow(bad_rows) - n_show, "more\n")
  stop("Fix the LineID values listed above in the manifest and rerun.", call. = FALSE)
}

skip_reason <- ifelse(!valid_pool, "missing Pool",
                ifelse(!valid_combo, "missing/invalid BCcombo",
                ifelse(!valid_well, "unparseable well",
                ifelse(!valid_lineid, "missing LineID", NA_character_))))

skipped <- manifest[!is.na(skip_reason), , drop = FALSE]
if (nrow(skipped) > 0) {
  cat("WARNING: skipping", nrow(skipped), "manifest row(s) due to missing/invalid data:\n")
  for (i in seq_len(nrow(skipped))) {
    cat("  Pool=", skipped$Pool[i], " BCcombo=", skipped$BCcombo[i],
        " well=", skipped$well[i], " LineID=", skipped$LineID[i],
        " -> ", skip_reason[!is.na(skip_reason)][i], "\n", sep = "")
  }
  cat("\n")
}

manifest <- manifest[is.na(skip_reason), , drop = FALSE]
manifest$BCcombo <- toupper(manifest$BCcombo)

## ---------------------------------------------------------------------------
## Build filename: <pop>_<LineID>_<PlateLetter>.fastq
## If LineID already starts with "<pop>_", it is not prefixed again (some
## check/control varieties are entered without the pop prefix, e.g. "ALSEN",
## while most LineIDs already include it, e.g. "F62026_0001").
## ---------------------------------------------------------------------------
build_filename <- function(pop, lineid, plate_letter) {
  prefix <- paste0(pop, "_")
  base <- ifelse(startsWith(lineid, prefix), lineid, paste0(pop, "_", lineid))
  paste0(base, "_", plate_letter, ".fastq")
}

## ---------------------------------------------------------------------------
## Expand each manifest row into 2 records (one per plate letter in BCcombo)
## ---------------------------------------------------------------------------
plate1 <- substr(manifest$BCcombo, 1, 1)
plate2 <- substr(manifest$BCcombo, 2, 2)

expand_one_plate <- function(plate_letter) {
  key <- paste0(plate_letter, "_", manifest$well_norm)
  data.frame(
    Pool           = manifest$Pool,
    LineID         = manifest$LineID,
    Plate          = plate_letter,
    Well           = manifest$well_norm,
    BCcombo        = manifest$BCcombo,
    BarcodeCutsite = unname(barcode_lookup[key]),
    sort_idx       = if (has_sort_col) unname(sort_lookup[key]) else NA_real_,
    key            = key,
    stringsAsFactors = FALSE
  )
}

expanded <- rbind(expand_one_plate(plate1), expand_one_plate(plate2))
expanded$FileName <- build_filename(cfg$pop, expanded$LineID, expanded$Plate)

## Flag any manifest rows whose Plate+Well combination wasn't found in the reference
missing_lookup <- is.na(expanded$BarcodeCutsite)
if (any(missing_lookup)) {
  bad <- unique(expanded$key[missing_lookup])
  cat("WARNING:", length(bad), "Plate+Well combination(s) from the manifest were not",
      "found in the barcode reference file and will be dropped:\n")
  cat("  ", paste(bad, collapse = ", "), "\n\n")
  expanded <- expanded[!missing_lookup, , drop = FALSE]
}

## ---------------------------------------------------------------------------
## Process each pool independently
## ---------------------------------------------------------------------------
pools <- unique(expanded$Pool)
pools <- pools[order(suppressWarnings(as.numeric(pools)))]
summary_rows <- list()

for (p in pools) {
  pool_df <- expanded[expanded$Pool == p, , drop = FALSE]
  n_records_in <- nrow(pool_df)

  ## --- Remove ALL records sharing a duplicated barcode, within this pool ---
  bc_counts <- table(pool_df$BarcodeCutsite)
  dup_barcodes <- names(bc_counts[bc_counts > 1])
  n_dup_barcodes <- length(dup_barcodes)
  n_dup_records <- sum(pool_df$BarcodeCutsite %in% dup_barcodes)

  if (n_dup_barcodes > 0) {
    dup_detail <- pool_df[pool_df$BarcodeCutsite %in% dup_barcodes,
                           c("BarcodeCutsite", "FileName")]
    dup_detail <- dup_detail[order(dup_detail$BarcodeCutsite), ]
    cat("Pool ", p, ": removing ", n_dup_records, " record(s) (",
        n_dup_barcodes, " distinct barcode(s), used more than once within this pool):\n", sep = "")
    for (bc in dup_barcodes) {
      fnames <- pool_df$FileName[pool_df$BarcodeCutsite == bc]
      cat("    ", bc, " -> ", paste(fnames, collapse = ", "), "\n", sep = "")
    }
  }
  pool_df <- pool_df[!(pool_df$BarcodeCutsite %in% dup_barcodes), , drop = FALSE]

  ## --- Safety check: FileName must be unique within the pool after ---
  ## --- dedup (a collision here means the same LineID was assigned  ---
  ## --- the same barcode plate letter at two different wells in the ---
  ## --- same pool -- a genuine manifest error that needs fixing).   ---
  fname_counts <- table(pool_df$FileName)
  collided <- names(fname_counts[fname_counts > 1])
  if (length(collided) > 0) {
    cat("WARNING: Pool ", p, " has ", length(collided),
        " FileName collision(s) -- the same LineID/plate-letter combination",
        " appears at more than one well. This usually means the same LineID",
        " was assigned the same barcode plate letter twice in the manifest.",
        " Review these before using this pool's barcode file:\n", sep = "")
    for (fn in collided) {
      wells <- pool_df$Well[pool_df$FileName == fn]
      cat("    ", fn, " at wells: ", paste(wells, collapse = ", "), "\n", sep = "")
    }
    cat("\n")
  }

  ## --- Order output rows to match the historical barcode-reference sort order ---
  if (has_sort_col) {
    pool_df <- pool_df[order(pool_df$sort_idx), ]
  } else {
    pool_df <- pool_df[order(pool_df$BarcodeCutsite), ]
  }

  ## --- Final clean pass on the two output fields, then write ---
  out_barcode  <- clean_field(pool_df$BarcodeCutsite)
  out_filename <- clean_field(pool_df$FileName)

  out_path <- file.path(cfg$outdir, paste0(cfg$pop, "_pool", p, ".txt"))
  con <- file(out_path, open = "wb")
  writeLines(paste(out_barcode, out_filename, sep = "\t"), con = con, sep = "\n")
  close(con)

  cat("Pool ", p, ": wrote ", nrow(pool_df), " record(s) to ", out_path, "\n\n", sep = "")

  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    Pool = p,
    records_before_dedup = n_records_in,
    duplicate_barcodes_removed = n_dup_barcodes,
    records_removed = n_dup_records,
    filename_collisions = length(collided),
    records_written = nrow(pool_df)
  )
}

## ---------------------------------------------------------------------------
## Final summary
## ---------------------------------------------------------------------------
summary_df <- do.call(rbind, summary_rows)
cat("================================================================\n")
cat("SUMMARY\n")
cat("================================================================\n")
print(summary_df, row.names = FALSE)
cat("\nDone. Barcode files written to: ", normalizePath(cfg$outdir), "\n", sep = "")
