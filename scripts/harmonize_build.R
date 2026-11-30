#!/usr/bin/env Rscript
# Cross-build SNP harmonization between two PLINK .bim files on different
# genome builds/strand conventions (a pre-step to build_shared_panel.R).
#
# Subcommands:
#   plan     --bim-a HIST.bim --bim-b CURR.bim --out-prefix work/icicle --reference-side a
#   rewrite  --bim CURR.bim --flip work/icicle.flip.snplist --pos-override work/icicle.pos_override.txt --out work/icicle_curr_harmonized.bim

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
if (!exists("parse_subcommand_cli", mode = "function")) {
  source(file.path(.script_dir, "cli_utils.R"))
}

COMPLEMENT_UPPER <- c(A = "T", T = "A", C = "G", G = "C")

load_bim_multi <- function(path) {
  if (!file.exists(path)) {
    stop(sprintf("File not found: %s", path), call. = FALSE)
  }
  if (file.info(path)$size == 0) {
    return(data.frame(
      chrom = character(), rsid = character(), cm = character(),
      pos = character(), a1 = character(), a2 = character(),
      stringsAsFactors = FALSE
    ))
  }
  df <- data.table::fread(
    path,
    sep = "\t",
    header = FALSE,
    col.names = c("chrom", "rsid", "cm", "pos", "a1", "a2"),
    colClasses = "character",
    na.strings = character(0),
    data.table = FALSE,
    showProgress = FALSE
  )
  df$a1 <- toupper(df$a1)
  df$a2 <- toupper(df$a2)
  df
}

harmonize <- function(bim_a_path, bim_b_path, out_prefix,
                      reference_side = "a", autosomal_only = TRUE) {
  if (!(reference_side %in% c("a", "b"))) {
    stop(sprintf("reference_side must be 'a' or 'b', got %s", reference_side), call. = FALSE)
  }
  a <- load_bim_multi(bim_a_path)
  b <- load_bim_multi(bim_b_path)

  uniq_a <- unique(a$rsid)
  uniq_b <- unique(b$rsid)
  shared_raw <- intersect(uniq_a, uniq_b)

  dup_a <- unique(a$rsid[duplicated(a$rsid)])
  dup_b <- unique(b$rsid[duplicated(b$rsid)])
  n_dup_a <- sum(shared_raw %in% dup_a)
  n_dup_b <- sum(shared_raw %in% dup_b)
  shared <- shared_raw[!(shared_raw %in% dup_a) & !(shared_raw %in% dup_b)]

  ref <- if (reference_side == "a") a else b
  other <- if (reference_side == "a") b else a

  if (length(shared) > 0L) {
    ir <- match(shared, ref$rsid)
    io <- match(shared, other$rsid)

    rchrom <- ref$chrom[ir]
    rpos <- ref$pos[ir]
    ra1 <- ref$a1[ir]
    ra2 <- ref$a2[ir]

    oa1 <- other$a1[io]
    oa2 <- other$a2[io]

    if (autosomal_only) {
      rc_num <- suppressWarnings(as.integer(rchrom))
      rp_num <- suppressWarnings(as.numeric(rpos))
      auto_ok <- grepl("^[0-9]+$", rchrom) & !is.na(rc_num) & rc_num >= 1L & rc_num <= 22L &
        grepl("^[0-9]+$", rpos) & !is.na(rp_num) & rp_num > 0
      non_auto <- !auto_ok
    } else {
      non_auto <- rep(FALSE, length(shared))
    }

    indel <- !non_auto & (nchar(ra1) != 1L | nchar(ra2) != 1L | nchar(oa1) != 1L | nchar(oa2) != 1L)

    r_palin <- (ra1 == "A" & ra2 == "T") | (ra1 == "T" & ra2 == "A") |
      (ra1 == "C" & ra2 == "G") | (ra1 == "G" & ra2 == "C")
    ambig <- !non_auto & !indel & r_palin

    r_min <- pmin(ra1, ra2)
    r_max <- pmax(ra1, ra2)
    o_min <- pmin(oa1, oa2)
    o_max <- pmax(oa1, oa2)
    direct_match <- (r_min == o_min) & (r_max == o_max)

    oa1_comp <- unname(COMPLEMENT_UPPER[oa1])
    oa2_comp <- unname(COMPLEMENT_UPPER[oa2])
    comp_valid <- !is.na(oa1_comp) & !is.na(oa2_comp)
    comp_match <- rep(FALSE, length(shared))
    comp_match[comp_valid] <- (r_min[comp_valid] == pmin(oa1_comp[comp_valid], oa2_comp[comp_valid])) &
      (r_max[comp_valid] == pmax(oa1_comp[comp_valid], oa2_comp[comp_valid]))

    active <- !non_auto & !indel & !ambig
    needs_flip <- active & !direct_match & comp_match
    allele_mismatch <- active & !direct_match & !comp_match
    keep_mask <- active & (direct_match | comp_match)

    keep <- shared[keep_mask]
    flip <- shared[needs_flip]
    pos_chrom <- rchrom[keep_mask]
    pos_bp <- rpos[keep_mask]

    n_non_autosomal <- sum(non_auto)
    n_indel <- sum(indel)
    n_ambiguous <- sum(ambig)
    n_allele_mismatch <- sum(allele_mismatch)
  } else {
    keep <- character(0L)
    flip <- character(0L)
    pos_chrom <- character(0L)
    pos_bp <- character(0L)
    n_non_autosomal <- 0L
    n_indel <- 0L
    n_ambiguous <- 0L
    n_allele_mismatch <- 0L
  }

  # bcftools merge matches sites by (CHROM, POS): drop colliding rsIDs
  n_pos_collision <- 0L
  if (length(keep) > 0L) {
    pos_keys <- paste(pos_chrom, pos_bp, sep = "\t")
    dup_pos <- unique(pos_keys[duplicated(pos_keys)])
    if (length(dup_pos) > 0L) {
      valid_pos <- !(pos_keys %in% dup_pos)
      n_pos_collision <- sum(!valid_pos)
      keep <- keep[valid_pos]
      flip <- flip[flip %in% keep]
      pos_chrom <- pos_chrom[valid_pos]
      pos_bp <- pos_bp[valid_pos]
    }
  }

  out_dir <- dirname(out_prefix)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

  writeLines(keep, paste0(out_prefix, ".keep.snplist"))
  writeLines(flip, paste0(out_prefix, ".flip.snplist"))

  if (length(keep) > 0L) {
    pos_lines <- paste(keep, pos_chrom, pos_bp, sep = "\t")
  } else {
    pos_lines <- character(0L)
  }
  writeLines(pos_lines, paste0(out_prefix, ".pos_override.txt"))

  list(
    n_a = length(uniq_a),
    n_b = length(uniq_b),
    n_shared_raw = length(shared_raw),
    dropped_dup_rsid_a = n_dup_a,
    dropped_dup_rsid_b = n_dup_b,
    dropped_nonautosome = n_non_autosomal,
    dropped_indel = n_indel,
    dropped_ambiguous = n_ambiguous,
    dropped_allele_mismatch = n_allele_mismatch,
    dropped_pos_collision = n_pos_collision,
    n_kept = length(keep),
    n_flipped = length(flip)
  )
}

rewrite_bim <- function(bim_path, flip_snplist_path, pos_override_path, out_path) {
  if (normalizePath(bim_path, mustWork = FALSE) == normalizePath(out_path, mustWork = FALSE)) {
    stop("STOP: --out must be a new path, never overwrite input .bim in place", call. = FALSE)
  }

  flip_lines <- if (file.exists(flip_snplist_path) && file.info(flip_snplist_path)$size > 0) {
    trimws(readLines(flip_snplist_path, warn = FALSE))
  } else {
    character(0L)
  }
  flip_set <- flip_lines[nzchar(flip_lines)]

  if (file.exists(pos_override_path) && file.info(pos_override_path)$size > 0) {
    po <- data.table::fread(
      pos_override_path, sep = "\t", header = FALSE,
      col.names = c("rsid", "chrom", "pos"),
      colClasses = "character", na.strings = character(0),
      data.table = FALSE, showProgress = FALSE
    )
    pos_chrom_map <- setNames(po$chrom, po$rsid)
    pos_bp_map <- setNames(po$pos, po$rsid)
  } else {
    pos_chrom_map <- setNames(character(0L), character(0L))
    pos_bp_map <- setNames(character(0L), character(0L))
  }

  if (file.info(bim_path)$size == 0) {
    out_dir <- dirname(out_path)
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    writeLines(character(0L), out_path)
    return(list(n_flipped = 0L, n_repositioned = 0L, n_total = 0L))
  }

  bim <- data.table::fread(
    bim_path, sep = "\t", header = FALSE,
    col.names = c("chrom", "rsid", "cm", "pos", "a1", "a2"),
    colClasses = "character", na.strings = character(0),
    data.table = FALSE, showProgress = FALSE
  )

  flip_mask <- bim$rsid %in% flip_set
  n_flipped <- sum(flip_mask)
  if (n_flipped > 0L) {
    comp_all <- c(A = "T", T = "A", C = "G", G = "C",
                  a = "t", t = "a", c = "g", g = "c")
    new_a1 <- unname(comp_all[bim$a1[flip_mask]])
    new_a2 <- unname(comp_all[bim$a2[flip_mask]])
    if (anyNA(new_a1) || anyNA(new_a2)) {
      stop("Non-ACGT allele encountered in flip set during rewrite_bim", call. = FALSE)
    }
    bim$a1[flip_mask] <- new_a1
    bim$a2[flip_mask] <- new_a2
  }

  ov_idx <- match(bim$rsid, names(pos_chrom_map))
  has_ov <- !is.na(ov_idx)
  n_repositioned <- 0L
  if (any(has_ov)) {
    new_c <- unname(pos_chrom_map[ov_idx[has_ov]])
    new_p <- unname(pos_bp_map[ov_idx[has_ov]])
    changed <- (new_c != bim$chrom[has_ov]) | (new_p != bim$pos[has_ov])
    n_repositioned <- sum(changed)
    bim$chrom[has_ov] <- new_c
    bim$pos[has_ov] <- new_p
  }

  out_dir <- dirname(out_path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  data.table::fwrite(bim, out_path, sep = "\t", col.names = FALSE, quote = FALSE)

  list(n_flipped = n_flipped, n_repositioned = n_repositioned, n_total = nrow(bim))
}

main <- function() {
  subcommands <- list(
    plan = list(
      help = "Work out the harmonization plan between two .bim files",
      spec = list(
        opt_def("--bim-a", "bim_a", required = TRUE, help = "First PLINK .bim file"),
        opt_def("--bim-b", "bim_b", required = TRUE, help = "Second PLINK .bim file"),
        opt_def("--out-prefix", "out_prefix", required = TRUE, help = "Output file prefix"),
        opt_def("--reference-side", "reference_side", default = "a", choices = c("a", "b"),
                help = "Which side's build/strand/position becomes the target"),
        opt_def("--allow-non-autosomal", "allow_non_autosomal", type = "logical",
                help = "Include non-autosomal chromosomes")
      )
    ),
    rewrite = list(
      help = "Apply a harmonization plan to produce a new .bim",
      spec = list(
        opt_def("--bim", "bim", required = TRUE, help = "Non-reference-side .bim to rewrite"),
        opt_def("--flip", "flip", required = TRUE, help = "<prefix>.flip.snplist from plan step"),
        opt_def("--pos-override", "pos_override", required = TRUE, help = "<prefix>.pos_override.txt from plan step"),
        opt_def("--out", "out", required = TRUE, help = "New harmonized .bim path (input is never modified)")
      )
    )
  )

  args <- parse_subcommand_cli(
    subcommands,
    description = "Cross-build SNP harmonization between two PLINK .bim files."
  )

  if (args$cmd == "plan") {
    stats <- harmonize(
      args$bim_a, args$bim_b, args$out_prefix,
      reference_side = args$reference_side,
      autosomal_only = !args$allow_non_autosomal
    )
    for (nm in names(stats)) {
      msg("%s: %d", nm, stats[[nm]])
    }
    msg("\nWrote %s.{keep,flip}.snplist, %s.pos_override.txt", args$out_prefix, args$out_prefix)
  } else {
    stats <- rewrite_bim(args$bim, args$flip, args$pos_override, args$out)
    msg("flipped %d, repositioned %d (of %d total) -- wrote %s",
        stats$n_flipped, stats$n_repositioned, stats$n_total, args$out)
  }
}

if (sys.nframe() == 0L) {
  main()
}
