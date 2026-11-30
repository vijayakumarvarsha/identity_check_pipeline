#!/usr/bin/env Rscript
# Turn a raw Excel sample manifest into the two generic TSVs expected by
# run_identity_check.R and king_identity_check.R:
#   <out_prefix>_declared_identity.tsv        (`id<TAB>declared_identity`)
#   <out_prefix>_declared_duplicate_pairs.tsv (`id1<TAB>id2`)
#
# Usage:
#   Rscript parse_manifests.R \
#     --manifest ICICLE_gsa_samples.xlsx --sheet confluence_study_return_gsa_sam \
#     --id-col CF_ID --uid-col uniqueID --uid-regex '^ICICLE-(.+)$' \
#     --linkage-file "StudyID linkage_JT.xlsx" --linkage-sheet "STUDYID and ChipID" \
#     --linkage-key-col iCOGSID --linkage-val-col STUDYID \
#     --out-prefix work/icicle

suppressPackageStartupMessages(library(readxl))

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

read_manifest <- function(path, sheet, expected_cols = NULL) {
  df <- as.data.frame(
    readxl::read_excel(path, sheet = sheet, col_types = "text", .name_repair = "minimal"),
    stringsAsFactors = FALSE
  )
  if (!is.null(expected_cols) && !identical(names(df), as.character(expected_cols))) {
    stop(sprintf("unexpected header in %s: %s", path, paste(names(df), collapse = ", ")), call. = FALSE)
  }
  if (ncol(df) > 0L && nrow(df) > 0L) {
    df <- df[!is.na(df[[1L]]), , drop = FALSE]
  }
  rownames(df) <- NULL
  df
}

read_linkage <- function(path, sheet, key_col, val_col) {
  df <- as.data.frame(
    readxl::read_excel(path, sheet = sheet, col_types = "text", .name_repair = "minimal"),
    stringsAsFactors = FALSE
  )
  if (!(key_col %in% names(df))) {
    stop(sprintf("Column '%s' not found in linkage sheet '%s' of %s", key_col, sheet, path), call. = FALSE)
  }
  if (!(val_col %in% names(df))) {
    stop(sprintf("Column '%s' not found in linkage sheet '%s' of %s", val_col, sheet, path), call. = FALSE)
  }
  df <- df[!is.na(df[[key_col]]), , drop = FALSE]
  keys <- df[[key_col]]
  vals <- df[[val_col]]

  # Match Python dict overwrite if duplicate keys exist
  if (anyDuplicated(keys)) {
    keep_idx <- !duplicated(keys, fromLast = TRUE)
    key_to_val <- setNames(vals[keep_idx], keys[keep_idx])
  } else {
    key_to_val <- setNames(vals, keys)
  }

  valid_v <- !is.na(vals)
  val_to_keys <- split(keys[valid_v], vals[valid_v])
  list(key_to_val = key_to_val, val_to_keys = val_to_keys)
}

build_declared_identity <- function(manifest_df, id_col, uid_col, uid_regex,
                                    linkage_val_to_keys = NULL) {
  if (!(id_col %in% names(manifest_df))) {
    stop(sprintf("Column '%s' not found in manifest", id_col), call. = FALSE)
  }
  if (!(uid_col %in% names(manifest_df))) {
    stop(sprintf("Column '%s' not found in manifest", uid_col), call. = FALSE)
  }
  ids <- manifest_df[[id_col]]
  uids <- manifest_df[[uid_col]]
  uids[is.na(uids)] <- ""

  # Anchor at start of string to mirror Python re.match()
  anchored_regex <- paste0("\\A(?:", uid_regex, ")")
  matches <- regmatches(uids, regexec(anchored_regex, uids, perl = TRUE))
  captured <- vapply(matches, function(m) {
    if (length(m) >= 2L) m[2L] else NA_character_
  }, character(1L))

  if (!is.null(linkage_val_to_keys)) {
    resolved <- vapply(captured, function(cap) {
      if (is.na(cap) || !nzchar(cap)) return(NA_character_)
      ks <- linkage_val_to_keys[[cap]]
      if (is.null(ks) || length(ks) == 0L) return(NA_character_)
      paste(ks, collapse = ";")
    }, character(1L), USE.NAMES = FALSE)
    out <- setNames(resolved, ids)
  } else {
    out <- setNames(captured, ids)
  }

  # Match Python dict overwrite if duplicate IDs appear in manifest (last wins)
  if (anyDuplicated(names(out))) {
    out <- out[!duplicated(names(out), fromLast = TRUE)]
  }
  out
}

declared_duplicate_pairs <- function(manifest_df, id_col, uid_col) {
  ids <- manifest_df[[id_col]]
  uids <- manifest_df[[uid_col]]
  valid <- !is.na(uids)
  if (!any(valid)) {
    return(data.frame(id1 = character(), id2 = character(), stringsAsFactors = FALSE))
  }
  groups <- split(ids[valid], uids[valid])
  # Preserve first-seen group order (matching Python dict insertion order)
  first_order <- unique(uids[valid])
  groups <- groups[first_order]

  id1_list <- list()
  id2_list <- list()
  idx <- 0L
  for (grp in groups) {
    m <- length(grp)
    if (m < 2L) next
    cmb <- utils::combn(m, 2L)
    idx <- idx + 1L
    id1_list[[idx]] <- grp[cmb[1L, ]]
    id2_list[[idx]] <- grp[cmb[2L, ]]
  }
  if (idx == 0L) {
    return(data.frame(id1 = character(), id2 = character(), stringsAsFactors = FALSE))
  }
  data.frame(
    id1 = unlist(id1_list, use.names = FALSE),
    id2 = unlist(id2_list, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

write_id_map_tsv <- function(path, id_to_value) {
  out_dir <- dirname(path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  vals <- unname(id_to_value)
  vals[is.na(vals)] <- ""
  lines <- if (length(id_to_value) > 0L) {
    paste(names(id_to_value), vals, sep = "\t")
  } else {
    character(0L)
  }
  writeLines(lines, path)
}

write_pairs_tsv <- function(path, pairs_df) {
  out_dir <- dirname(path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  lines <- if (nrow(pairs_df) > 0L) {
    paste(pairs_df$id1, pairs_df$id2, sep = "\t")
  } else {
    character(0L)
  }
  writeLines(lines, path)
}

main <- function() {
  spec <- list(
    opt_def("--manifest", "manifest", required = TRUE, help = "Excel manifest path (.xlsx)"),
    opt_def("--sheet", "sheet", required = TRUE, help = "Worksheet name in --manifest"),
    opt_def("--id-col", "id_col", required = TRUE, help = "Column holding sample ID (e.g. CF_ID)"),
    opt_def("--uid-col", "uid_col", required = TRUE, help = "Column holding declared-identity/group-key string"),
    opt_def("--uid-regex", "uid_regex", required = TRUE, help = "PCRE regex with one capture group applied to --uid-col"),
    opt_def("--linkage-file", "linkage_file", help = "Optional Excel linkage spreadsheet"),
    opt_def("--linkage-sheet", "linkage_sheet", help = "Worksheet name in --linkage-file"),
    opt_def("--linkage-key-col", "linkage_key_col", help = "Linkage column to return as declared identity"),
    opt_def("--linkage-val-col", "linkage_val_col", help = "Linkage column matched against --uid-regex capture"),
    opt_def("--out-prefix", "out_prefix", required = TRUE, help = "Output prefix for TSV files")
  )
  args <- parse_cli_args(
    spec,
    description = "Parse Excel sample manifest into declared-identity and declared-duplicate-pairs TSVs."
  )

  if (!is.null(args$linkage_file) &&
      (is.null(args$linkage_sheet) || is.null(args$linkage_key_col) || is.null(args$linkage_val_col))) {
    stop("STOP: --linkage-file requires --linkage-sheet, --linkage-key-col, and --linkage-val-col", call. = FALSE)
  }

  rows_df <- read_manifest(args$manifest, args$sheet)
  msg("manifest rows: %d", nrow(rows_df))

  val_to_keys <- NULL
  if (!is.null(args$linkage_file)) {
    lnk <- read_linkage(args$linkage_file, args$linkage_sheet,
                        args$linkage_key_col, args$linkage_val_col)
    val_to_keys <- lnk$val_to_keys
    msg("linkage rows: %d", length(lnk$key_to_val))
  }

  declared <- build_declared_identity(rows_df, args$id_col, args$uid_col, args$uid_regex, val_to_keys)
  n_resolved <- sum(!is.na(declared) & nzchar(declared))
  msg("declared identity resolved for %d/%d", n_resolved, length(declared))
  id_out <- paste0(args$out_prefix, "_declared_identity.tsv")
  write_id_map_tsv(id_out, declared)

  pairs_df <- declared_duplicate_pairs(rows_df, args$id_col, args$uid_col)
  msg("declared duplicate pairs (same %s): %d", args$uid_col, nrow(pairs_df))
  pairs_out <- paste0(args$out_prefix, "_declared_duplicate_pairs.tsv")
  write_pairs_tsv(pairs_out, pairs_df)

  msg("\nWrote %s, %s", id_out, pairs_out)
}

if (sys.nframe() == 0L) {
  main()
}
