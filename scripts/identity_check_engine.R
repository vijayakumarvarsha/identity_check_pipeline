# Core identity-check engine: genotype harmonization -> all-pairs concordance
# -> best-match classification.
#
# Uses one-hot genotype-class matrix multiplication for match/valid counts,
# concordance = match / valid, best-match-per-row via which.max, and default
# threshold THRESH = 0.85.

suppressPackageStartupMessages(library(data.table))

THRESH <- 0.85
META_COLS <- c("FID", "IID", "PAT", "MAT", "SEX", "PHENOTYPE")

load_raw <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("File not found: %s", path), call. = FALSE)
  }
  hdr_line <- readLines(path, n = 1L, warn = FALSE)
  if (length(hdr_line) == 0L) {
    stop(sprintf("Empty .raw file: %s", path), call. = FALSE)
  }
  cols <- strsplit(trimws(hdr_line), "\\s+")[[1L]]
  meta_present <- intersect(cols, META_COLS)
  snp_cols <- setdiff(cols, META_COLS)

  col_classes <- setNames(rep("numeric", length(cols)), cols)
  if (length(meta_present) > 0L) {
    col_classes[meta_present] <- "character"
  }

  df <- data.table::fread(
    path,
    na.strings = "NA",
    colClasses = col_classes,
    data.table = FALSE,
    showProgress = FALSE
  )
  ids <- as.character(df$IID)
  if (anyDuplicated(ids)) {
    stop(sprintf("duplicate IIDs in %s!", path), call. = FALSE)
  }

  if (length(snp_cols) == 0L) {
    geno <- matrix(numeric(0L), nrow = length(ids), ncol = 0L)
    rsids <- character(0L)
    counted_allele <- character(0L)
  } else {
    geno <- as.matrix(df[, snp_cols, drop = FALSE])
    storage.mode(geno) <- "double"
    if (any(!grepl("_", snp_cols, fixed = TRUE))) {
      bad <- snp_cols[!grepl("_", snp_cols, fixed = TRUE)][1L]
      stop(sprintf("Expected '<rsid>_<allele>' column name in %s, got: %s", path, bad), call. = FALSE)
    }
    rsids <- sub("_[^_]*$", "", snp_cols)
    counted_allele <- sub("^.*_", "", snp_cols)
  }

  list(ids = ids, rsids = rsids, allele = counted_allele, geno = geno)
}

#   target: the dataset whose SNP order/allele coding the result is aligned to
#   source: the dataset being reordered and allele-flipped to match `target`
# Note: at the call site in run_identity_check.R, `target` is bound to the
# (opposite) `query` variable and `source` to `reference` -- align_to()'s
# parameter names describe each dataset's role in this function, not which
# cohort it is in the caller.
align_to <- function(target, source) {
  if (anyDuplicated(target$rsids)) {
    stop("duplicate rsIDs in target!", call. = FALSE)
  }
  if (anyDuplicated(source$rsids)) {
    stop("duplicate rsIDs in source!", call. = FALSE)
  }
  if (!setequal(target$rsids, source$rsids)) {
    stop("rsID SET differs between the two .raw files!", call. = FALSE)
  }

  reorder <- match(target$rsids, source$rsids)
  geno <- source$geno[, reorder, drop = FALSE]
  allele <- source$allele[reorder]
  flip <- target$allele != allele
  if (any(flip)) {
    geno[, flip] <- 2.0 - geno[, flip]
  }
  list(geno = geno, n_flipped = sum(flip))
}

.onehot <- function(mat) {
  nr <- nrow(mat)
  nc <- ncol(mat)
  not_na <- !is.na(mat)
  m0 <- matrix(as.numeric(not_na & (mat == 0)), nrow = nr, ncol = nc)
  m1 <- matrix(as.numeric(not_na & (mat == 1)), nrow = nr, ncol = nc)
  m2 <- matrix(as.numeric(not_na & (mat == 2)), nrow = nr, ncol = nc)
  valid <- matrix(as.numeric(not_na), nrow = nr, ncol = nc)
  list(m0 = m0, m1 = m1, m2 = m2, valid = valid)
}

all_pairs_concordance <- function(query_geno, reference_geno) {
  y <- .onehot(query_geno)
  x <- .onehot(reference_geno)
  match_count <- tcrossprod(y$m0, x$m0) + tcrossprod(y$m1, x$m1) + tcrossprod(y$m2, x$m2)
  valid_count <- tcrossprod(y$valid, x$valid)
  conc <- ifelse(valid_count > 0, match_count / valid_count, NA_real_)
  list(conc = conc, n_valid = valid_count)
}

best_match_per_row <- function(conc, n_valid, exclude_diagonal = FALSE) {
  if (exclude_diagonal) {
    diag(conc) <- NA_real_
  }
  n <- nrow(conc)
  best_idx <- rep(NA_integer_, n)
  best_conc <- rep(NA_real_, n)
  best_n <- rep(NA_real_, n)

  for (i in seq_len(n)) {
    row_vals <- conc[i, ]
    if (all(is.na(row_vals))) {
      next
    }
    j <- which.max(row_vals)
    best_idx[i] <- j
    best_conc[i] <- row_vals[j]
    best_n[i] <- n_valid[i, j]
  }
  list(best_idx = best_idx, best_conc = best_conc, best_n = best_n)
}

classify_against_declared <- function(query_ids, best_idx, best_conc, reference_ids,
                                      declared_identity_of, reference_identity_of,
                                      thresh = THRESH) {
  n <- length(query_ids)
  declared_identity <- unname(declared_identity_of[query_ids])
  matched_reference_id <- rep(NA_character_, n)
  matched_identity <- rep(NA_character_, n)
  status <- rep("no_old_chip_matches", n)

  has_match <- !is.na(best_idx) & !is.na(best_conc) & (best_conc >= thresh)
  if (any(has_match)) {
    ref_ids <- reference_ids[best_idx[has_match]]
    matched_ids <- unname(reference_identity_of[ref_ids])
    own_ids <- declared_identity[has_match]

    matched_reference_id[has_match] <- ref_ids
    matched_identity[has_match] <- matched_ids

    sub_status <- ifelse(
      is.na(matched_ids),
      "matched_chip_has_no_known_studyid",
      ifelse(!is.na(own_ids) & matched_ids == own_ids, "CONFIRMED", "DIFFERENT_study_id")
    )
    status[has_match] <- sub_status
  }

  data.frame(
    query_id = query_ids,
    declared_identity = declared_identity,
    concordance = best_conc,
    matched_reference_id = matched_reference_id,
    matched_identity = matched_identity,
    status = status,
    stringsAsFactors = FALSE
  )
}

classify_undeclared <- function(query_ids, best_idx, best_conc, reference_ids,
                                thresh = THRESH, match_label = "MATCHED",
                                nomatch_label = "no_match") {
  n <- length(query_ids)
  has_match <- !is.na(best_idx) & !is.na(best_conc) & (best_conc >= thresh)
  matched_reference_id <- rep(NA_character_, n)
  matched_reference_id[has_match] <- reference_ids[best_idx[has_match]]
  status <- ifelse(has_match, match_label, nomatch_label)

  data.frame(
    query_id = query_ids,
    concordance = best_conc,
    matched_reference_id = matched_reference_id,
    status = status,
    stringsAsFactors = FALSE
  )
}

classify_within_cohort <- function(ids, best_idx, best_conc, declared_partner_of,
                                   thresh = THRESH) {
  n <- length(ids)
  group_of <- unname(declared_partner_of[ids])
  non_na_groups <- group_of[!is.na(group_of)]
  has_partner <- rep(FALSE, n)
  if (length(non_na_groups) > 0L) {
    grp_counts <- table(non_na_groups)
    idx <- !is.na(group_of)
    has_partner[idx] <- as.integer(grp_counts[group_of[idx]]) > 1L
  }

  best_match_id <- rep(NA_character_, n)
  concordance <- rep(NA_real_, n)
  status <- rep("no_match_found", n)

  has_best <- !is.na(best_idx)
  if (any(has_best)) {
    j <- best_idx[has_best]
    best_match_id[has_best] <- ids[j]
    conc <- best_conc[has_best]
    concordance[has_best] <- conc

    best_group <- group_of[j]
    own_group <- group_of[has_best]
    hp <- has_partner[has_best]

    same_group <- !is.na(own_group) & !is.na(best_group) & (best_group == own_group)
    declared_match <- hp & same_group & !is.na(conc) & (conc >= thresh)

    sub_status <- ifelse(
      declared_match,
      "CONFIRMED_declared_replicate",
      ifelse(
        hp & (is.na(conc) | conc < thresh),
        "REPLICATE_DISCORDANT",
        ifelse(!hp & !is.na(conc) & (conc >= thresh), "UNEXPECTED_MATCH", "UNIQUE_NO_ISSUE")
      )
    )
    status[has_best] <- sub_status
  }

  data.frame(
    id = ids,
    group = group_of,
    best_match_id = best_match_id,
    concordance = concordance,
    status = status,
    stringsAsFactors = FALSE
  )
}
