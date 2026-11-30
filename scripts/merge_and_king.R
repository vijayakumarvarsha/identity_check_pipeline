#!/usr/bin/env Rscript
# Generic driver: merge two PLINK filesets (optionally on different genome
# builds) via VCF round-trip + bcftools merge, then run plink2 --make-king-table
# to produce a .kin0 file for king_identity_check.R.
#
# Usage (same-build pair):
#   Rscript merge_and_king.R \
#     --fileset-a-bfile a --fileset-a-tag COHORT_A \
#     --fileset-b-bfile b --fileset-b-tag COHORT_B \
#     --keep-snplist panel.keep.snplist \
#     --out-prefix work/combo
#
# Usage (cross-build pair, after harmonize_build.R plan):
#   Rscript merge_and_king.R \
#     --fileset-a-bfile hist --fileset-a-tag HIST \
#     --fileset-b-bfile curr --fileset-b-tag CURR \
#     --keep-snplist work/icicle.keep.snplist \
#     --flip-snplist work/icicle.flip.snplist \
#     --pos-override work/icicle.pos_override.txt \
#     --harmonize-side b \
#     --out-prefix work/icicle_combo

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
if (!exists("rewrite_bim", mode = "function")) {
  source(file.path(.script_dir, "harmonize_build.R"))
}

run_cmd <- function(cmd, dry_run = FALSE) {
  msg("+ %s", paste(cmd, collapse = " "))
  if (dry_run) {
    return(invisible(0L))
  }
  bin <- cmd[1L]
  args <- cmd[-1L]
  status <- system2(bin, args = shQuote(args))
  if (!identical(status, 0L)) {
    stop(sprintf("Command failed with exit code %d: %s", status, paste(cmd, collapse = " ")), call. = FALSE)
  }
  invisible(status)
}

sort_vars <- function(bfile, out, dry_run = FALSE) {
  run_cmd(c("plink2", "--bfile", bfile, "--make-pgen", "--sort-vars", "--out", out, "--silent"), dry_run)
  out
}

extract_and_filter <- function(pfile, keep_snplist, out, keep_samples = NULL, dry_run = FALSE) {
  cmd <- c("plink2", "--pfile", pfile, "--extract", keep_snplist)
  if (!is.null(keep_samples)) {
    cmd <- c(cmd, "--keep", keep_samples)
  }
  cmd <- c(cmd, "--make-bed", "--out", out, "--silent")
  run_cmd(cmd, dry_run)
  out
}

apply_harmonization <- function(bfile, flip_snplist, pos_override, out, dry_run = FALSE) {
  out_dir <- dirname(out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  if (!dry_run) {
    stats <- rewrite_bim(paste0(bfile, ".bim"), flip_snplist, pos_override, paste0(out, "_unsorted.bim"))
    msg("  harmonization rewrite: flipped=%d repositioned=%d total=%d",
        stats$n_flipped, stats$n_repositioned, stats$n_total)
    if (!file.copy(paste0(bfile, ".bed"), paste0(out, "_unsorted.bed"), overwrite = TRUE)) {
      stop(sprintf("Failed to copy %s.bed", bfile), call. = FALSE)
    }
    if (!file.copy(paste0(bfile, ".fam"), paste0(out, "_unsorted.fam"), overwrite = TRUE)) {
      stop(sprintf("Failed to copy %s.fam", bfile), call. = FALSE)
    }
  }
  run_cmd(c("plink2", "--bfile", paste0(out, "_unsorted"), "--make-pgen", "--sort-vars",
            "--out", paste0(out, "_sorted"), "--silent"), dry_run)
  run_cmd(c("plink2", "--pfile", paste0(out, "_sorted"), "--make-bed", "--out", out, "--silent"), dry_run)
  out
}

tag_ids <- function(fam_path, tag, out_idmap_path) {
  lines <- readLines(fam_path, warn = FALSE)
  lines <- lines[nzchar(trimws(lines))]
  if (length(lines) == 0L) {
    writeLines(character(0L), out_idmap_path)
    return(0L)
  }
  parts <- strsplit(trimws(lines), "\\s+")
  fids <- vapply(parts, `[`, character(1L), 1L)
  iids <- vapply(parts, `[`, character(1L), 2L)
  new_ids <- paste0(tag, "__", iids)
  out_lines <- paste(fids, iids, new_ids, new_ids)
  out_dir <- dirname(out_idmap_path)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  writeLines(out_lines, out_idmap_path)
  length(out_lines)
}

apply_idmap <- function(bfile, idmap_path, out, dry_run = FALSE) {
  run_cmd(c("plink2", "--bfile", bfile, "--update-ids", idmap_path, "--make-bed", "--out", out, "--silent"), dry_run)
  out
}

vcf_merge <- function(bfile_a, bfile_b, out, ref_allele_source, dry_run = FALSE) {
  ref_allele_txt <- paste0(out, ".ref_allele.txt")
  if (!dry_run) {
    bim <- data.table::fread(
      paste0(ref_allele_source, ".bim"),
      sep = "\t", header = FALSE,
      colClasses = "character", na.strings = character(0),
      data.table = FALSE, showProgress = FALSE
    )
    out_dir <- dirname(ref_allele_txt)
    if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
    writeLines(paste(bim[[2L]], bim[[6L]]), ref_allele_txt)
  }

  run_cmd(c("plink2", "--bfile", bfile_a, "--ref-allele", ref_allele_txt, "--make-pgen",
            "--out", paste0(bfile_a, "_ro"), "--silent"), dry_run)
  run_cmd(c("plink2", "--bfile", bfile_b, "--ref-allele", ref_allele_txt, "--make-pgen",
            "--out", paste0(bfile_b, "_ro"), "--silent"), dry_run)
  run_cmd(c("plink2", "--pfile", paste0(bfile_a, "_ro"), "--export", "vcf", "bgz",
            "--out", paste0(bfile_a, "_vcf"), "--silent"), dry_run)
  run_cmd(c("plink2", "--pfile", paste0(bfile_b, "_ro"), "--export", "vcf", "bgz",
            "--out", paste0(bfile_b, "_vcf"), "--silent"), dry_run)
  run_cmd(c("bcftools", "index", "-t", "-f", paste0(bfile_a, "_vcf.vcf.gz")), dry_run)
  run_cmd(c("bcftools", "index", "-t", "-f", paste0(bfile_b, "_vcf.vcf.gz")), dry_run)
  run_cmd(c("bcftools", "merge", paste0(bfile_a, "_vcf.vcf.gz"), paste0(bfile_b, "_vcf.vcf.gz"),
            "-Oz", "-o", paste0(out, ".vcf.gz")), dry_run)
  run_cmd(c("plink2", "--vcf", paste0(out, ".vcf.gz"), "--double-id", "--make-bed",
            "--out", out, "--silent"), dry_run)
  out
}

run_king <- function(bfile, king_table_filter, out_prefix, threads = 8L, dry_run = FALSE) {
  run_cmd(c("plink2", "--bfile", bfile, "--make-king-table",
            "--king-table-filter", as.character(king_table_filter),
            "--out", out_prefix, "--threads", as.character(threads)), dry_run)
  paste0(out_prefix, ".kin0")
}

.strip_sbatch_flags <- function(argv) {
  kept <- character()
  skip_next <- FALSE
  val_flags <- c("--sbatch-out", "--r-module", "--job-name", "--partition", "--time", "--mem", "--log-dir")
  for (tok in argv) {
    if (skip_next) {
      skip_next <- FALSE
      next
    }
    if (tok == "--sbatch" || startsWith(tok, "--sbatch=")) {
      next
    }
    matched_val_flag <- FALSE
    for (vf in val_flags) {
      if (tok == vf) {
        skip_next <- TRUE
        matched_val_flag <- TRUE
        break
      }
      if (startsWith(tok, paste0(vf, "="))) {
        matched_val_flag <- TRUE
        break
      }
    }
    if (!matched_val_flag) {
      kept <- c(kept, tok)
    }
  }
  kept
}

render_sbatch <- function(args, raw_argv, script_path) {
  inner_argv <- .strip_sbatch_flags(raw_argv)
  command <- shell_quote(c("Rscript", script_path, inner_argv))
  r_mod_line <- if (!is.null(args$r_module) && nzchar(args$r_module)) {
    paste0("module load ", args$r_module, "\n")
  } else {
    ""
  }
  sprintf(
    paste0(
      "#!/bin/bash -l\n",
      "#SBATCH --job-name=%s\n",
      "#SBATCH --partition=%s\n",
      "#SBATCH --time=%s\n",
      "#SBATCH --cpus-per-task=%d\n",
      "#SBATCH --mem=%s\n",
      "#SBATCH --output=%s/%s_%%j.out\n",
      "#SBATCH --error=%s/%s_%%j.err\n\n",
      "set -euo pipefail\n",
      "module load plink2/2.0.0-a.6.9\n",
      "module load bcftools/1.23.1\n",
      "%s\n",
      "%s\n"
    ),
    args$job_name, args$partition, args$time, args$threads, args$mem,
    args$log_dir, args$job_name, args$log_dir, args$job_name,
    r_mod_line, command
  )
}

run_pipeline <- function(args) {
  out <- args$out_prefix
  out_dir <- dirname(out)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  dry <- args$dry_run

  a_sorted <- sort_vars(args$fileset_a_bfile, paste0(out, "_a_sorted"), dry)
  b_sorted <- sort_vars(args$fileset_b_bfile, paste0(out, "_b_sorted"), dry)

  a_shared <- extract_and_filter(a_sorted, args$keep_snplist, paste0(out, "_a_shared"),
                                 args$keep_samples_a, dry)
  b_shared <- extract_and_filter(b_sorted, args$keep_snplist, paste0(out, "_b_shared"),
                                 args$keep_samples_b, dry)

  if (!is.null(args$flip_snplist) && !is.null(args$pos_override)) {
    if (args$harmonize_side == "a") {
      a_shared <- apply_harmonization(a_shared, args$flip_snplist, args$pos_override,
                                      paste0(out, "_a_harm"), dry)
    } else {
      b_shared <- apply_harmonization(b_shared, args$flip_snplist, args$pos_override,
                                      paste0(out, "_b_harm"), dry)
    }
  }

  a_idmap <- paste0(out, "_a.idmap")
  b_idmap <- paste0(out, "_b.idmap")
  if (!dry) {
    tag_ids(paste0(a_shared, ".fam"), args$fileset_a_tag, a_idmap)
    tag_ids(paste0(b_shared, ".fam"), args$fileset_b_tag, b_idmap)
  }
  a_tagged <- apply_idmap(a_shared, a_idmap, paste0(out, "_a_tagged"), dry)
  b_tagged <- apply_idmap(b_shared, b_idmap, paste0(out, "_b_tagged"), dry)

  combo <- vcf_merge(a_tagged, b_tagged, paste0(out, "_combo"), ref_allele_source = a_shared, dry_run = dry)
  kin0 <- run_king(combo, args$king_table_filter, paste0(out, "_king"), args$threads, dry)
  msg("\nWrote %s", kin0)
  kin0
}

main <- function() {
  spec <- list(
    opt_def("--fileset-a-bfile", "fileset_a_bfile", required = TRUE, help = "PLINK bfile prefix for fileset A"),
    opt_def("--fileset-a-tag", "fileset_a_tag", required = TRUE, help = "Tag prefix for fileset A sample IDs"),
    opt_def("--fileset-b-bfile", "fileset_b_bfile", required = TRUE, help = "PLINK bfile prefix for fileset B"),
    opt_def("--fileset-b-tag", "fileset_b_tag", required = TRUE, help = "Tag prefix for fileset B sample IDs"),
    opt_def("--keep-snplist", "keep_snplist", required = TRUE, help = "SNP keep list"),
    opt_def("--flip-snplist", "flip_snplist", help = "Optional flip snplist for cross-build merge"),
    opt_def("--pos-override", "pos_override", help = "Optional pos_override file for cross-build merge"),
    opt_def("--harmonize-side", "harmonize_side", default = "b", choices = c("a", "b"),
            help = "Fileset to apply flip/pos-override to"),
    opt_def("--keep-samples-a", "keep_samples_a", help = "Optional plink2 --keep file for fileset A"),
    opt_def("--keep-samples-b", "keep_samples_b", help = "Optional plink2 --keep file for fileset B"),
    opt_def("--king-table-filter", "king_table_filter", type = "numeric", default = 0.08,
            help = "Minimum KING kinship passed to --king-table-filter"),
    opt_def("--threads", "threads", type = "integer", default = 8L, help = "Thread count for plink2"),
    opt_def("--out-prefix", "out_prefix", required = TRUE, help = "Output prefix"),
    opt_def("--dry-run", "dry_run", type = "logical", help = "Print commands without executing"),
    opt_def("--sbatch", "sbatch", type = "logical", help = "Emit SLURM sbatch script instead of running"),
    opt_def("--sbatch-out", "sbatch_out", help = "Write sbatch script to file instead of stdout"),
    opt_def("--r-module", "r_module", help = "Optional R environment module name for sbatch (e.g. r/4.3.0)"),
    opt_def("--job-name", "job_name", default = "merge_and_king", help = "SLURM job name"),
    opt_def("--partition", "partition", default = "interruptible_cpu", help = "SLURM partition"),
    opt_def("--time", "time", default = "06:00:00", help = "SLURM walltime"),
    opt_def("--mem", "mem", default = "32G", help = "SLURM memory"),
    opt_def("--log-dir", "log_dir", default = ".", help = "SLURM log directory")
  )
  raw_argv <- commandArgs(trailingOnly = TRUE)
  args <- parse_cli_args(
    spec,
    description = "Merge two PLINK filesets via VCF + bcftools and run plink2 --make-king-table.",
    args = raw_argv
  )

  if (is.null(args$flip_snplist) != is.null(args$pos_override)) {
    stop("STOP: --flip-snplist and --pos-override must be given together, or not at all", call. = FALSE)
  }

  if (args$sbatch) {
    script_path <- get_script_path() %||% file.path(getwd(), "scripts", "merge_and_king.R")
    script <- render_sbatch(args, raw_argv, script_path)
    if (!is.null(args$sbatch_out)) {
      out_dir <- dirname(args$sbatch_out)
      if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
      cat(script, file = args$sbatch_out)
      msg("Wrote sbatch script to %s", args$sbatch_out)
    } else {
      cat(script)
    }
    return(invisible(NULL))
  }

  run_pipeline(args)
}

if (sys.nframe() == 0L) {
  main()
}
