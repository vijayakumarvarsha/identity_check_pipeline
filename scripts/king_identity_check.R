#!/usr/bin/env Rscript
# KING-kinship-based identity check -- alternative to run_identity_check.R's
# genotype-concordance engine. Consumes a plink2 --make-king-table .kin0 file.
#
# Usage (declared-identity check):
#   Rscript king_identity_check.R \
#     --kin0 current_vs_historical.kin0 \
#     --declared-identity query_declared_ids.tsv \
#     --reference-identity historical_ids.tsv \
#     --out result.csv
#
# Usage (undeclared-duplicate sweep):
#   Rscript king_identity_check.R --kin0 current_vs_current.kin0 \
#     --undeclared-duplicates --known-pairs known_declared_pairs.tsv \
#     --out duplicates.csv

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

THRESH <- 0.354

.clean_ids <- function(raw_ids, pattern) {
  if (is.null(pattern) || length(raw_ids) == 0L) {
    return(list(tag = rep(NA_character_, length(raw_ids)), id = raw_ids))
  }
  m <- regexpr(pattern, raw_ids, perl = TRUE)
  if (any(m < 0L)) {
    bad <- raw_ids[which(m < 0L)[1L]]
    stop(sprintf("--id-strip-regex didn't match ID: '%s'", bad), call. = FALSE)
  }
  cap_names <- attr(m, "capture.names")
  if (!all(c("tag", "id") %in% cap_names)) {
    stop("--id-strip-regex must define named capture groups 'tag' and 'id'", call. = FALSE)
  }
  starts <- attr(m, "capture.start")
  lens <- attr(m, "capture.length")
  tags <- substring(raw_ids, starts[, "tag"], starts[, "tag"] + lens[, "tag"] - 1L)
  ids <- substring(raw_ids, starts[, "id"], starts[, "id"] + lens[, "id"] - 1L)
  list(tag = tags, id = ids)
}

load_kin0 <- function(path, id_strip_regex = NULL) {
  if (!file.exists(path)) {
    stop(sprintf("File not found: %s", path), call. = FALSE)
  }
  if (file.info(path)$size == 0) {
    return(data.frame(
      tag1 = character(), id1 = character(), tag2 = character(), id2 = character(),
      nsnp = integer(), ibs0 = numeric(), kinship = numeric(),
      stringsAsFactors = FALSE
    ))
  }
  first_line <- readLines(path, n = 1L, warn = FALSE)
  first_tok <- toupper(strsplit(trimws(sub("^#+", "", first_line)), "\\s+")[[1L]][1L])
  has_header <- identical(first_tok, "FID1")

  df <- data.table::fread(
    path,
    sep = "\t",
    header = FALSE,
    skip = if (has_header) 1L else 0L,
    col.names = c("fid1", "iid1", "fid2", "iid2", "nsnp", "hethet", "ibs0", "kinship"),
    colClasses = c("character", "character", "character", "character",
                   "integer", "numeric", "numeric", "numeric"),
    na.strings = character(0),
    data.table = FALSE,
    showProgress = FALSE
  )

  if (nrow(df) == 0L) {
    return(data.frame(
      tag1 = character(), id1 = character(), tag2 = character(), id2 = character(),
      nsnp = integer(), ibs0 = numeric(), kinship = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  c1 <- .clean_ids(df$iid1, id_strip_regex)
  c2 <- .clean_ids(df$iid2, id_strip_regex)

  data.frame(
    tag1 = c1$tag,
    id1 = c1$id,
    tag2 = c2$tag,
    id2 = c2$id,
    nsnp = df$nsnp,
    ibs0 = df$ibs0,
    kinship = df$kinship,
    stringsAsFactors = FALSE
  )
}

.pair_keys <- function(id1, id2) {
  paste(pmin(id1, id2), pmax(id1, id2), sep = "\t")
}

load_known_pairs <- function(path) {
  lines <- readLines(path, warn = FALSE)
  lines <- sub("\r$", "", lines)
  lines <- lines[nzchar(lines)]
  if (length(lines) == 0L) {
    return(character(0L))
  }
  tab_pos <- regexpr("\t", lines, fixed = TRUE)
  if (any(tab_pos < 0L)) {
    bad <- which(tab_pos < 0L)[1L]
    stop(sprintf("Malformed pair at line %d in %s", bad, path), call. = FALSE)
  }
  a <- substr(lines, 1L, tab_pos - 1L)
  b <- substr(lines, tab_pos + 1L, nchar(lines))
  unique(.pair_keys(a, b))
}

best_match_per_query <- function(kin0_df, query_tag = NULL, reference_tag = NULL) {
  if (nrow(kin0_df) == 0L) {
    return(list())
  }
  if (!is.null(query_tag) || !is.null(reference_tag)) {
    m12 <- !is.na(kin0_df$tag1) & !is.na(kin0_df$tag2) &
      (kin0_df$tag1 == query_tag) & (kin0_df$tag2 == reference_tag)
    m21 <- !is.na(kin0_df$tag1) & !is.na(kin0_df$tag2) &
      (kin0_df$tag2 == query_tag) & (kin0_df$tag1 == reference_tag)
    q_ids <- c(kin0_df$id1[m12], kin0_df$id2[m21])
    r_ids <- c(kin0_df$id2[m12], kin0_df$id1[m21])
    kins <- c(kin0_df$kinship[m12], kin0_df$kinship[m21])
  } else {
    q_ids <- c(kin0_df$id1, kin0_df$id2)
    r_ids <- c(kin0_df$id2, kin0_df$id1)
    kins <- c(kin0_df$kinship, kin0_df$kinship)
  }
  if (length(q_ids) == 0L) {
    return(list())
  }

  cand_df <- data.frame(
    query_id = q_ids,
    other_id = r_ids,
    kinship = kins,
    stringsAsFactors = FALSE
  )
  # Sort globally by -kinship once, then split by query_id (preserves descending order)
  cand_df <- cand_df[order(-cand_df$kinship), , drop = FALSE]
  split(cand_df[, c("other_id", "kinship"), drop = FALSE], cand_df$query_id)
}

calibrate <- function(kin0_df, known_pair_keys, thresh = THRESH) {
  msg("=== calibration against %d known same-person pairs ===", length(known_pair_keys))
  if (length(known_pair_keys) == 0L) {
    msg("  found in kin0: 0, missing (not compared, e.g. QC-excluded): 0\n")
    return(invisible(NULL))
  }
  kin_keys <- .pair_keys(kin0_df$id1, kin0_df$id2)
  # Match Python dict overwrite if duplicate pair keys exist (last wins)
  if (anyDuplicated(kin_keys)) {
    keep_idx <- !duplicated(kin_keys, fromLast = TRUE)
    kin_map <- setNames(kin0_df$kinship[keep_idx], kin_keys[keep_idx])
  } else {
    kin_map <- setNames(kin0_df$kinship, kin_keys)
  }
  vals <- unname(kin_map[known_pair_keys])
  found <- sort(vals[!is.na(vals)])
  missing <- sum(is.na(vals))
  msg("  found in kin0: %d, missing (not compared, e.g. QC-excluded): %d", length(found), missing)
  if (length(found) > 0L) {
    below <- sum(found < thresh)
    med <- found[length(found) %/% 2L + 1L]
    msg("  kinship range: min=%.4f median=%.4f max=%.4f", found[1L], med, found[length(found)])
    msg("  known pairs BELOW thresh=%g (would be missed): %d/%d", thresh, below, length(found))
    if (below > 0L) {
      msg("  WARNING: thresh may be too strict for this data -- check before trusting results")
    }
  }
  msg("")
  invisible(NULL)
}

classify_against_declared <- function(query_ids, candidates_of, declared_identity_of,
                                      reference_identity_of, thresh = THRESH) {
  n <- length(query_ids)
  if (n == 0L) {
    return(data.frame(
      query_id = character(), declared_identity = character(), kinship = numeric(),
      matched_reference_id = character(), matched_identity = character(),
      n_candidates = integer(), status = character(), stringsAsFactors = FALSE
    ))
  }
  declared_identity <- unname(declared_identity_of[query_ids])
  kinship <- rep(NA_real_, n)
  matched_reference_id <- rep(NA_character_, n)
  matched_identity <- rep(NA_character_, n)
  n_candidates <- integer(n)
  status <- rep("no_old_chip_matches", n)

  for (i in seq_len(n)) {
    qid <- query_ids[i]
    cands <- candidates_of[[qid]]
    if (is.null(cands) || nrow(cands) == 0L) {
      next
    }
    n_candidates[i] <- nrow(cands)
    best_id <- cands$other_id[1L]
    best_k <- cands$kinship[1L]
    kinship[i] <- best_k
    if (is.na(best_k) || best_k < thresh) {
      next
    }
    matched_reference_id[i] <- best_id
    matched <- unname(reference_identity_of[best_id])
    matched_identity[i] <- matched
    own <- declared_identity[i]
    if (is.na(matched)) {
      status[i] <- "matched_chip_has_no_known_studyid"
    } else if (!is.na(own) && matched == own) {
      status[i] <- "CONFIRMED"
    } else {
      status[i] <- "DIFFERENT_study_id"
    }
  }

  data.frame(
    query_id = query_ids,
    declared_identity = declared_identity,
    kinship = kinship,
    matched_reference_id = matched_reference_id,
    matched_identity = matched_identity,
    n_candidates = n_candidates,
    status = status,
    stringsAsFactors = FALSE
  )
}

reciprocal_swap_check <- function(df) {
  n <- nrow(df)
  if (n == 0L) {
    df$reciprocal_swap <- logical(0L)
    return(df)
  }
  swap <- rep(FALSE, n)
  has_declared <- !is.na(df$declared_identity)
  by_declared <- split(df$query_id[has_declared], df$declared_identity[has_declared])
  row_of_qid <- setNames(seq_len(n), df$query_id)

  for (i in which(df$status == "DIFFERENT_study_id")) {
    mi <- df$matched_identity[i]
    di <- df$declared_identity[i]
    if (is.na(mi) || is.na(di)) next
    claimants <- by_declared[[mi]]
    if (is.null(claimants)) next
    claimants <- claimants[claimants != df$query_id[i]]
    if (length(claimants) == 0L) next
    other_rows <- unname(row_of_qid[claimants])
    other_matched <- df$matched_identity[other_rows]
    swap[i] <- any(!is.na(other_matched) & other_matched == di)
  }

  df$reciprocal_swap <- swap
  df
}

undeclared_duplicates <- function(kin0_df, thresh, known_pair_keys, cohort_of = NULL,
                                  restrict_tag1 = NULL, restrict_tag2 = NULL) {
  if (nrow(kin0_df) == 0L) {
    out <- data.frame(
      id1 = character(), id2 = character(), kinship = numeric(),
      ibs0 = numeric(), nsnp = integer(), stringsAsFactors = FALSE
    )
    if (!is.null(cohort_of)) {
      out$cohort_1 <- character()
      out$cohort_2 <- character()
      out$cross_cohort <- logical()
    }
    return(out)
  }

  mask <- !is.na(kin0_df$kinship) & (kin0_df$kinship >= thresh)
  if (!is.null(restrict_tag1) || !is.null(restrict_tag2)) {
    if (is.null(restrict_tag1) || is.null(restrict_tag2)) {
      stop("Both restrict_tag1 and restrict_tag2 must be provided together", call. = FALSE)
    }
    t_lo <- min(restrict_tag1, restrict_tag2)
    t_hi <- max(restrict_tag1, restrict_tag2)
    tag_ok <- !is.na(kin0_df$tag1) & !is.na(kin0_df$tag2) &
      (pmin(kin0_df$tag1, kin0_df$tag2) == t_lo) &
      (pmax(kin0_df$tag1, kin0_df$tag2) == t_hi)
    mask <- mask & tag_ok
  }

  sub_df <- kin0_df[mask, , drop = FALSE]
  if (nrow(sub_df) > 0L) {
    pkeys <- .pair_keys(sub_df$id1, sub_df$id2)
    keep <- !(pkeys %in% known_pair_keys) & !duplicated(pkeys)
    sub_df <- sub_df[keep, , drop = FALSE]
  }

  if (nrow(sub_df) == 0L) {
    out <- data.frame(
      id1 = character(), id2 = character(), kinship = numeric(),
      ibs0 = numeric(), nsnp = integer(), stringsAsFactors = FALSE
    )
    if (!is.null(cohort_of)) {
      out$cohort_1 <- character()
      out$cohort_2 <- character()
      out$cross_cohort <- logical()
    }
    return(out)
  }

  sub_df <- sub_df[order(-sub_df$kinship), , drop = FALSE]
  out <- data.frame(
    id1 = sub_df$id1,
    id2 = sub_df$id2,
    kinship = sub_df$kinship,
    ibs0 = sub_df$ibs0,
    nsnp = sub_df$nsnp,
    stringsAsFactors = FALSE
  )
  if (!is.null(cohort_of)) {
    c1 <- unname(cohort_of[out$id1])
    c2 <- unname(cohort_of[out$id2])
    c1[is.na(c1)] <- "?"
    c2[is.na(c2)] <- "?"
    out$cohort_1 <- c1
    out$cohort_2 <- c2
    out$cross_cohort <- c1 != c2
  }
  out
}

main <- function() {
  spec <- list(
    opt_def("--kin0", "kin0", required = TRUE, help = "plink2 --make-king-table .kin0 file"),
    opt_def("--id-strip-regex", "id_strip_regex",
            help = "Optional PCRE regex with named groups 'tag' and 'id' for doubled-ID kin0 files"),
    opt_def("--query-tag", "query_tag", help = "Restrict candidate pairs to this tag on one side"),
    opt_def("--reference-tag", "reference_tag", help = "Restrict candidate pairs to this tag on the other side"),
    opt_def("--thresh", "thresh", type = "numeric", default = THRESH, help = "KING kinship threshold"),
    opt_def("--out", "out", required = TRUE, help = "Output CSV path"),
    opt_def("--undeclared-duplicates", "undeclared_duplicates", type = "logical",
            help = "Run undeclared-duplicate sweep instead of declared-identity check"),
    opt_def("--declared-identity", "declared_identity", help = "query_id -> declared identity TSV"),
    opt_def("--reference-identity", "reference_identity", help = "reference_id -> true identity TSV"),
    opt_def("--known-pairs", "known_pairs", help = "TSV id1<TAB>id2 of already-declared pairs"),
    opt_def("--restrict-tags", "restrict_tags",
            help = "Undeclared-duplicates mode only: 'TAG1,TAG2' to filter pair tags")
  )
  args <- parse_cli_args(
    spec,
    description = "KING-kinship-based identity check (declared-identity or undeclared-duplicates mode)."
  )

  kin0_df <- load_kin0(args$kin0, args$id_strip_regex)
  msg("loaded %d kin0 pairs", nrow(kin0_df))

  known_pair_keys <- character(0L)
  if (!is.null(args$known_pairs)) {
    known_pair_keys <- load_known_pairs(args$known_pairs)
    calibrate(kin0_df, known_pair_keys, args$thresh)
  } else if (!args$undeclared_duplicates) {
    msg("NOTE: no --known-pairs given, skipping calibration -- strongly recommended before trusting classification on new data.")
  }

  if (args$undeclared_duplicates) {
    rt1 <- NULL
    rt2 <- NULL
    if (!is.null(args$restrict_tags)) {
      parts <- strsplit(args$restrict_tags, ",", fixed = TRUE)[[1L]]
      if (length(parts) != 2L) {
        stop("STOP: --restrict-tags must be 'TAG1,TAG2'", call. = FALSE)
      }
      rt1 <- parts[1L]
      rt2 <- parts[2L]
    }
    out <- undeclared_duplicates(
      kin0_df, args$thresh, known_pair_keys,
      restrict_tag1 = rt1, restrict_tag2 = rt2
    )
  } else {
    if (is.null(args$declared_identity) || is.null(args$reference_identity)) {
      stop("STOP: --declared-identity and --reference-identity are required unless --undeclared-duplicates is set", call. = FALSE)
    }
    declared <- load_id_map(args$declared_identity)
    ref_identity <- load_id_map(args$reference_identity)
    candidates_of <- best_match_per_query(kin0_df, args$query_tag, args$reference_tag)
    out <- classify_against_declared(names(declared), candidates_of, declared, ref_identity, args$thresh)
    out <- reciprocal_swap_check(out)
  }

  out_dir <- dirname(args$out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  data.table::fwrite(out, args$out, na = "")

  msg("\nWrote %s (%d rows)", args$out, nrow(out))
  if (nrow(out) > 0L && "status" %in% names(out)) {
    counts <- sort(table(out$status), decreasing = TRUE)
    for (nm in names(counts)) {
      msg("  %s: %d", nm, as.integer(counts[[nm]]))
    }
  }
}

if (sys.nframe() == 0L) {
  main()
}
