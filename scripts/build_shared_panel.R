#!/usr/bin/env Rscript
# Build a shared, non-ambiguous, autosomal fingerprint SNP panel between two
# PLINK .bim files, matched by rsID.
#
# Usage:
#   Rscript build_shared_panel.R --bim-a FILE.bim --bim-b FILE.bim --out panel.txt

suppressPackageStartupMessages(library(data.table))

.script_dir <- local({
  args <- commandArgs(trailingOnly = FALSE)
  f <- grep("^--file=", args, value = TRUE)
  if (length(f) > 0L) {
    dirname(normalizePath(gsub("~+~", " ", sub("^--file=", "", f[1L]), fixed = TRUE), mustWork = FALSE))
  } else {
    getwd()
  }
})
if (!exists("parse_cli_args", mode = "function")) {
  source(file.path(.script_dir, "cli_utils.R"))
}

load_bim <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("File not found: %s", path), call. = FALSE)
  }
  if (file.info(path)$size == 0) {
    return(data.frame(
      chrom = character(), rsid = character(), cm = character(),
      pos = character(), a0 = character(), a1 = character(),
      stringsAsFactors = FALSE
    ))
  }
  df <- data.table::fread(
    path,
    sep = "\t",
    header = FALSE,
    col.names = c("chrom", "rsid", "cm", "pos", "a0", "a1"),
    colClasses = "character",
    na.strings = character(0),
    data.table = FALSE,
    showProgress = FALSE
  )
  df$a0 <- toupper(df$a0)
  df$a1 <- toupper(df$a1)
  if (anyDuplicated(df$rsid)) {
    df <- df[!duplicated(df$rsid, fromLast = TRUE), , drop = FALSE]
  }
  df
}

is_ambiguous <- function(a0, a1) {
  valid <- (a0 %in% c("A", "C", "G", "T")) & (a1 %in% c("A", "C", "G", "T"))
  palindromic <- (a0 == "A" & a1 == "T") | (a0 == "T" & a1 == "A") |
    (a0 == "C" & a1 == "G") | (a0 == "G" & a1 == "C")
  !valid | palindromic
}

build_panel <- function(bim_a_path, bim_b_path, autosomal_only = TRUE) {
  a <- load_bim(bim_a_path)
  b <- load_bim(bim_b_path)
  shared <- intersect(a$rsid, b$rsid)

  if (length(shared) == 0L) {
    stats <- list(
      n_a = nrow(a), n_b = nrow(b), n_shared_raw = 0L,
      dropped_nonautosome = 0L, dropped_ambiguous = 0L,
      dropped_allele_mismatch = 0L, n_kept = 0L
    )
    return(list(kept = character(0L), stats = stats))
  }

  ia <- match(shared, a$rsid)
  ib <- match(shared, b$rsid)

  c1 <- a$chrom[ia]
  c2 <- b$chrom[ib]
  a01 <- a$a0[ia]
  a11 <- a$a1[ia]
  a02 <- b$a0[ib]
  a12 <- b$a1[ib]

  chrom_mismatch <- c1 != c2

  if (autosomal_only) {
    c1_trim <- trimws(c1)
    is_int <- grepl("^[+-]?[0-9]+$", c1_trim)
    c_num <- suppressWarnings(as.integer(c1_trim))
    is_auto <- is_int & !is.na(c_num) & c_num >= 1L & c_num <= 22L
    nonauto <- !chrom_mismatch & !is_auto
  } else {
    nonauto <- rep(FALSE, length(shared))
  }

  ambig <- !chrom_mismatch & !nonauto & (is_ambiguous(a01, a11) | is_ambiguous(a02, a12))

  allele_match <- (pmin(a01, a11) == pmin(a02, a12)) & (pmax(a01, a11) == pmax(a02, a12))
  allele_mismatch <- !chrom_mismatch & !nonauto & !ambig & !allele_match

  keep_mask <- !chrom_mismatch & !nonauto & !ambig & !allele_mismatch
  kept <- sort(shared[keep_mask], method = "radix")

  stats <- list(
    n_a = nrow(a),
    n_b = nrow(b),
    n_shared_raw = length(shared),
    dropped_nonautosome = sum(nonauto),
    dropped_ambiguous = sum(ambig),
    dropped_allele_mismatch = sum(chrom_mismatch) + sum(allele_mismatch),
    n_kept = length(kept)
  )
  list(kept = kept, stats = stats)
}

main <- function() {
  spec <- list(
    opt_def("--bim-a", "bim_a", required = TRUE, help = "First PLINK .bim file"),
    opt_def("--bim-b", "bim_b", required = TRUE, help = "Second PLINK .bim file"),
    opt_def("--out", "out", required = TRUE, help = "Output path (one rsID per line)"),
    opt_def("--allow-non-autosomal", "allow_non_autosomal", type = "logical",
            help = "Include chrX/other non-1-22 chromosomes (default excludes them)")
  )
  args <- parse_cli_args(
    spec,
    description = "Build a shared, non-ambiguous, autosomal SNP panel from two PLINK .bim files."
  )

  res <- build_panel(args$bim_a, args$bim_b, autosomal_only = !args$allow_non_autosomal)
  for (nm in names(res$stats)) {
    msg("%s: %d", nm, res$stats[[nm]])
  }
  out_dir <- dirname(args$out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  writeLines(res$kept, args$out)
  msg("Wrote %d rsIDs to %s", length(res$kept), args$out)
}

if (sys.nframe() == 0L) {
  main()
}
