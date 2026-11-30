#!/usr/bin/env Rscript
# Thin entry point: run the identity-check engine for one query/reference pair.
#
# Modes:
#   declared       --confirm/refute declared query identities against reference
#   undeclared     --report best genetic match without declared identities
#   within-cohort  --within-cohort duplicate/replicate check (query vs itself)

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
if (!exists("load_raw", mode = "function")) {
  source(file.path(.script_dir, "identity_check_engine.R"))
}

main <- function() {
  spec <- list(
    opt_def("--query", "query", required = TRUE, help = "Query .raw file (plink2 --export A)"),
    opt_def("--reference", "reference", help = "Reference .raw file (omit for --mode within-cohort)"),
    opt_def("--mode", "mode", required = TRUE, choices = c("declared", "undeclared", "within-cohort"),
            help = "Classification mode"),
    opt_def("--declared-identity", "declared_identity",
            help = "query_id -> declared identity (declared) or group key (within-cohort) TSV"),
    opt_def("--reference-identity", "reference_identity",
            help = "reference_id -> true identity TSV (declared mode; empty value = unresolvable)"),
    opt_def("--thresh", "thresh", type = "numeric", default = THRESH,
            help = "Minimum concordance threshold"),
    opt_def("--out", "out", required = TRUE, help = "Output CSV path")
  )
  args <- parse_cli_args(
    spec,
    description = "Run genotype-concordance identity check for one query/reference pair."
  )

  query <- load_raw(args$query)
  msg("query: %d samples x %d SNPs", length(query$ids), length(query$rsids))

  if (args$mode == "within-cohort") {
    reference <- query
  } else {
    if (is.null(args$reference)) {
      stop("STOP: --reference is required for this mode", call. = FALSE)
    }
    reference <- load_raw(args$reference)
    msg("reference: %d samples x %d SNPs", length(reference$ids), length(reference$rsids))
  }

  aligned <- align_to(query, reference)
  msg("SNPs needing allele-count flip: %d / %d", aligned$n_flipped, length(query$rsids))

  res_conc <- all_pairs_concordance(query$geno, aligned$geno)
  exclude_diag <- (args$mode == "within-cohort")
  best <- best_match_per_row(res_conc$conc, res_conc$n_valid, exclude_diagonal = exclude_diag)
  valid_best <- best$best_conc[!is.na(best$best_conc)]
  if (length(valid_best) > 0L) {
    msg("best-match concordance: min=%.4f median=%.4f", min(valid_best), stats::median(valid_best))
  } else {
    msg("best-match concordance: no valid comparisons found")
  }

  if (args$mode == "declared") {
    if (is.null(args$declared_identity) || is.null(args$reference_identity)) {
      stop("STOP: --declared-identity and --reference-identity both required for --mode declared", call. = FALSE)
    }
    declared <- load_id_map(args$declared_identity)
    ref_identity <- load_id_map(args$reference_identity)
    out <- classify_against_declared(
      query$ids, best$best_idx, best$best_conc, reference$ids,
      declared, ref_identity, thresh = args$thresh
    )
  } else if (args$mode == "undeclared") {
    out <- classify_undeclared(
      query$ids, best$best_idx, best$best_conc, reference$ids, thresh = args$thresh
    )
  } else {
    if (is.null(args$declared_identity)) {
      stop("STOP: --declared-identity (group-key file) required for --mode within-cohort", call. = FALSE)
    }
    group_of <- load_id_map(args$declared_identity)
    out <- classify_within_cohort(
      query$ids, best$best_idx, best$best_conc, group_of, thresh = args$thresh
    )
  }

  out_dir <- dirname(args$out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  data.table::fwrite(out, args$out, na = "")

  msg("\n=== status counts ===")
  counts <- sort(table(out$status), decreasing = TRUE)
  for (nm in names(counts)) {
    msg("  %s: %d", nm, as.integer(counts[[nm]]))
  }
  msg("\nWrote %s (%d rows)", args$out, nrow(out))
}

if (sys.nframe() == 0L) {
  main()
}
