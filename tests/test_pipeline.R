#!/usr/bin/env Rscript
# Pure-R synthetic test suite for identity_check_pipeline.
# Run from the repository root:
#   Rscript tests/test_pipeline.R

suppressPackageStartupMessages(library(data.table))

repo_root <- normalizePath(getwd(), mustWork = TRUE)
scripts_dir <- file.path(repo_root, "scripts")
fixtures_dir <- file.path(repo_root, "tests", "fixtures")

# Source libraries/functions for direct unit tests
source(file.path(scripts_dir, "cli_utils.R"))
source(file.path(scripts_dir, "build_shared_panel.R"))
source(file.path(scripts_dir, "harmonize_build.R"))
source(file.path(scripts_dir, "identity_check_engine.R"))
source(file.path(scripts_dir, "king_identity_check.R"))
source(file.path(scripts_dir, "parse_manifests.R"))
source(file.path(scripts_dir, "merge_and_king.R"))

.n_pass <- 0L
assert_true <- function(cond, msg_txt = "assertion failed") {
  if (!isTRUE(cond)) {
    stop(sprintf("ASSERTION FAILED: %s", msg_txt), call. = FALSE)
  }
}

assert_equal <- function(actual, expected, msg_txt = "values differ") {
  if (!isTRUE(all.equal(actual, expected, check.attributes = FALSE))) {
    stop(sprintf("ASSERTION FAILED (%s):\n  actual:   %s\n  expected: %s",
                 msg_txt, paste(capture.output(str(actual)), collapse = " "),
                 paste(capture.output(str(expected)), collapse = " ")), call. = FALSE)
  }
}

run_rscript <- function(script_name, args_vec) {
  script_path <- file.path(scripts_dir, script_name)
  out_file <- tempfile()
  err_file <- tempfile()
  on.exit(unlink(c(out_file, err_file)), add = TRUE)
  status <- system2("Rscript", args = shQuote(c(script_path, args_vec)),
                    stdout = out_file, stderr = err_file)
  list(
    status = status,
    stdout = paste(readLines(out_file, warn = FALSE), collapse = "\n"),
    stderr = paste(readLines(err_file, warn = FALSE), collapse = "\n")
  )
}

run_test <- function(name, fn) {
  tmp <- tempfile("icp_test_")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  fn(tmp)
  .n_pass <<- .n_pass + 1L
  cat(sprintf("[PASS] %s\n", name))
}

run_test("build_shared_panel filtering and --allow-non-autosomal", function(tmp) {
  bim_a <- file.path(tmp, "a.bim")
  bim_b <- file.path(tmp, "b.bim")
  writeLines(c(
    "1\trs1\t0\t100\tA\tG",
    "2\trs2\t0\t200\tC\tT",
    "3\trs_at\t0\t300\tA\tT",
    "4\trs_cg\t0\t400\tC\tG",
    "X\trs_x\t0\t500\tA\tG",
    "5\trs_indel\t0\t600\tAT\tA",
    "6\trs_cmis\t0\t700\tA\tG",
    "7\trs_amis\t0\t800\tA\tG",
    "8\trs_rev\t0\t900\ta\tc"
  ), bim_a)
  writeLines(c(
    "1\trs1\t0\t105\tG\tA",
    "2\trs2\t0\t205\tC\tT",
    "3\trs_at\t0\t300\tA\tT",
    "4\trs_cg\t0\t400\tC\tG",
    "X\trs_x\t0\t500\tA\tG",
    "5\trs_indel\t0\t600\tAT\tA",
    "7\trs_cmis\t0\t700\tA\tG",
    "7\trs_amis\t0\t800\tA\tC",
    "8\trs_rev\t0\t900\tC\tA"
  ), bim_b)

  out_panel <- file.path(tmp, "panel.txt")
  res <- run_rscript("build_shared_panel.R", c("--bim-a", bim_a, "--bim-b", bim_b, "--out", out_panel))
  assert_equal(res$status, 0L, "CLI exit status")
  assert_equal(readLines(out_panel), c("rs1", "rs2", "rs_rev"), "autosomal kept rsIDs")

  out_na <- file.path(tmp, "panel_na.txt")
  res2 <- run_rscript("build_shared_panel.R", c("--bim-a", bim_a, "--bim-b", bim_b, "--allow-non-autosomal", "--out", out_na))
  assert_equal(res2$status, 0L, "CLI exit status non-autosomal")
  assert_equal(readLines(out_na), c("rs1", "rs2", "rs_rev", "rs_x"), "non-autosomal kept rsIDs")
})

run_test("harmonize_build plan and rewrite (plus in-place protection)", function(tmp) {
  bim_a <- file.path(tmp, "hist.bim")
  bim_b <- file.path(tmp, "curr.bim")
  writeLines(c(
    "1\trs_ok\t0\t1000\tA\tG",
    "1\trs_flip\t0\t2000\tA\tG",
    "2\trs_col1\t0\t3000\tA\tC",
    "2\trs_col2\t0\t3000\tG\tT",
    "3\trs_pal\t0\t4000\tA\tT",
    "4\trs_mis\t0\t5000\tA\tG",
    "5\trs_dup\t0\t6000\tA\tG",
    "5\trs_dup\t0\t6001\tA\tG"
  ), bim_a)
  writeLines(c(
    "1\trs_ok\t0\t1050\tG\tA",
    "1\trs_flip\t0\t2050\tT\tC",
    "2\trs_col1\t0\t3050\tA\tC",
    "2\trs_col2\t0\t3060\tG\tT",
    "3\trs_pal\t0\t4050\tA\tT",
    "4\trs_mis\t0\t5050\tA\tT",
    "5\trs_dup\t0\t6000\tA\tG"
  ), bim_b)

  prefix <- file.path(tmp, "harm")
  res_plan <- run_rscript("harmonize_build.R", c(
    "plan", "--bim-a", bim_a, "--bim-b", bim_b, "--out-prefix", prefix, "--reference-side", "a"
  ))
  assert_equal(res_plan$status, 0L, "plan exit status")
  assert_equal(sort(readLines(paste0(prefix, ".keep.snplist"))), c("rs_flip", "rs_ok"), "keep snplist")
  assert_equal(readLines(paste0(prefix, ".flip.snplist")), "rs_flip", "flip snplist")
  pos_lines <- sort(readLines(paste0(prefix, ".pos_override.txt")))
  assert_equal(pos_lines, c("rs_flip\t1\t2000", "rs_ok\t1\t1000"), "pos_override")

  out_bim <- file.path(tmp, "curr_harm.bim")
  res_rw <- run_rscript("harmonize_build.R", c(
    "rewrite", "--bim", bim_b, "--flip", paste0(prefix, ".flip.snplist"),
    "--pos-override", paste0(prefix, ".pos_override.txt"), "--out", out_bim
  ))
  assert_equal(res_rw$status, 0L, "rewrite exit status")
  rew <- fread(out_bim, sep = "\t", header = FALSE, colClasses = "character", data.table = FALSE)
  assert_equal(rew$V4[rew$V2 == "rs_ok"], "1000", "rs_ok repositioned")
  assert_equal(rew$V4[rew$V2 == "rs_flip"], "2000", "rs_flip repositioned")
  assert_equal(c(rew$V5[rew$V2 == "rs_flip"], rew$V6[rew$V2 == "rs_flip"]), c("A", "G"), "rs_flip complemented")

  # Verify in-place overwrite is rejected
  res_inplace <- run_rscript("harmonize_build.R", c(
    "rewrite", "--bim", bim_b, "--flip", paste0(prefix, ".flip.snplist"),
    "--pos-override", paste0(prefix, ".pos_override.txt"), "--out", bim_b
  ))
  assert_true(res_inplace$status != 0L, "in-place rewrite must fail")
})

run_test("run_identity_check declared, undeclared, and within-cohort modes", function(tmp) {
  q_raw <- file.path(tmp, "query.raw")
  r_raw <- file.path(tmp, "ref.raw")
  writeLines(c(
    "FID IID PAT MAT SEX PHENOTYPE rs1_A AFFX_2_C rs3_G rs4_A rs5_T",
    "F1 001 0 0 1 -9 0 1 2 0 1",
    "F2 002 0 0 1 -9 2 0 1 2 NA",
    "F3 003 0 0 1 -9 1 1 0 1 2",
    "F4 004 0 0 1 -9 0 0 0 0 0",
    "F5 005 0 0 1 -9 NA NA NA NA NA"
  ), q_raw)
  writeLines(c(
    "FID IID PAT MAT SEX PHENOTYPE rs5_T rs4_A rs3_A AFFX_2_C rs1_G",
    "R1 R_01 0 0 1 -9 1 0 0 1 2",
    "R2 R_02 0 0 1 -9 1 2 1 0 0",
    "R3 R_03 0 0 1 -9 2 1 2 1 1",
    "R4 R_99 0 0 1 -9 2 2 2 2 2"
  ), r_raw)

  q_decl <- file.path(tmp, "q_decl.tsv")
  r_id <- file.path(tmp, "r_id.tsv")
  writeLines(c("001\tST1", "002\tST1", "003\tST3", "004\tST4", "005\tST5"), q_decl)
  writeLines(c("R_01\tST1", "R_02\tST2", "R_03\t", "R_99\tST99"), r_id)

  # declared
  out_dec <- file.path(tmp, "dec.csv")
  res_dec <- run_rscript("run_identity_check.R", c(
    "--query", q_raw, "--reference", r_raw, "--mode", "declared",
    "--declared-identity", q_decl, "--reference-identity", r_id, "--out", out_dec
  ))
  assert_equal(res_dec$status, 0L, "declared exit status")
  df_dec <- fread(out_dec, colClasses = list(character = c("query_id", "declared_identity", "matched_reference_id", "matched_identity", "status")), na.strings = "", data.table = FALSE)
  assert_equal(df_dec$query_id, c("001", "002", "003", "004", "005"), "leading zeros preserved")
  assert_equal(df_dec$status, c("CONFIRMED", "DIFFERENT_study_id", "matched_chip_has_no_known_studyid", "no_old_chip_matches", "no_old_chip_matches"), "declared statuses")
  assert_equal(df_dec$concordance[1:3], c(1.0, 1.0, 1.0), "perfect concordance after flip/reorder")

  # undeclared
  out_undec <- file.path(tmp, "undec.csv")
  res_undec <- run_rscript("run_identity_check.R", c(
    "--query", q_raw, "--reference", r_raw, "--mode", "undeclared", "--out", out_undec
  ))
  assert_equal(res_undec$status, 0L, "undeclared exit status")
  df_undec <- fread(out_undec, na.strings = "", data.table = FALSE)
  assert_equal(df_undec$status, c("MATCHED", "MATCHED", "MATCHED", "no_match", "no_match"), "undeclared statuses")

  # within-cohort
  w_raw <- file.path(tmp, "cohort.raw")
  w_grp <- file.path(tmp, "grp.tsv")
  writeLines(c(
    "FID IID PAT MAT SEX PHENOTYPE rs1_A rs2_C rs3_G rs4_A rs5_T",
    "F1 S1 0 0 1 -9 0 1 2 0 1",
    "F2 S2 0 0 1 -9 0 1 2 0 1",
    "F3 S3 0 0 1 -9 2 0 1 2 0",
    "F4 S4 0 0 1 -9 1 1 0 1 2",
    "F5 S5 0 0 1 -9 1 1 0 1 2",
    "F6 S6 0 0 1 -9 NA NA NA NA NA"
  ), w_raw)
  writeLines(c("S1\tG1", "S2\tG1", "S3\tG2", "S4\tG3", "S5\tG4", "S6\tG5"), w_grp)
  out_wc <- file.path(tmp, "wc.csv")
  res_wc <- run_rscript("run_identity_check.R", c(
    "--query", w_raw, "--mode", "within-cohort", "--declared-identity", w_grp, "--out", out_wc
  ))
  assert_equal(res_wc$status, 0L, "within-cohort exit status")
  df_wc <- fread(out_wc, na.strings = "", data.table = FALSE)
  assert_equal(df_wc$status, c(
    "CONFIRMED_declared_replicate", "CONFIRMED_declared_replicate",
    "UNIQUE_NO_ISSUE", "UNEXPECTED_MATCH", "UNEXPECTED_MATCH", "no_match_found"
  ), "within-cohort statuses")
})

run_test("king_identity_check declared, reciprocal_swap, and undeclared-duplicates", function(tmp) {
  kin0 <- file.path(tmp, "test.kin0")
  writeLines(c(
    "#FID1\tIID1\tFID2\tIID2\tNSNP\tHETHET\tIBS0\tKINSHIP",
    "0\tCURR__Q1_CURR__Q1\t0\tHIST__H1_HIST__H1\t1000\t0.2\t0.0\t0.49",
    "0\tCURR__Q2_CURR__Q2\t0\tHIST__H3_HIST__H3\t1000\t0.2\t0.0\t0.48",
    "0\tCURR__Q3_CURR__Q3\t0\tHIST__H2_HIST__H2\t1000\t0.2\t0.0\t0.47",
    "0\tCURR__Q4_CURR__Q4\t0\tHIST__H4_HIST__H4\t1000\t0.1\t0.05\t0.12",
    "0\tHIST__H1_HIST__H1\t0\tHIST__H9_HIST__H9\t1000\t0.2\t0.0\t0.46"
  ), kin0)
  k_decl <- file.path(tmp, "k_decl.tsv")
  k_ref <- file.path(tmp, "k_ref.tsv")
  k_pairs <- file.path(tmp, "k_pairs.tsv")
  writeLines(c("Q1\tST1", "Q2\tST2", "Q3\tST3", "Q4\tST4"), k_decl)
  writeLines(c("H1\tST1", "H2\tST2", "H3\tST3", "H4\t"), k_ref)
  writeLines("Q1\tH1", k_pairs)

  regex <- "^(?P<tag>[A-Za-z_]+)__(?P<id>.+?)_(?P=tag)__.*$"
  out_dec <- file.path(tmp, "kdec.csv")
  res_dec <- run_rscript("king_identity_check.R", c(
    "--kin0", kin0, "--id-strip-regex", regex,
    "--query-tag", "CURR", "--reference-tag", "HIST",
    "--declared-identity", k_decl, "--reference-identity", k_ref,
    "--known-pairs", k_pairs, "--out", out_dec
  ))
  assert_equal(res_dec$status, 0L, "king declared exit status")
  df <- fread(out_dec, na.strings = "", data.table = FALSE)
  assert_equal(df$status, c("CONFIRMED", "DIFFERENT_study_id", "DIFFERENT_study_id", "no_old_chip_matches"), "king statuses")
  assert_equal(df$reciprocal_swap, c(FALSE, TRUE, TRUE, FALSE), "reciprocal swap flags")

  # undeclared duplicates with --restrict-tags HIST,HIST
  out_und <- file.path(tmp, "kund.csv")
  res_und <- run_rscript("king_identity_check.R", c(
    "--kin0", kin0, "--id-strip-regex", regex,
    "--undeclared-duplicates", "--known-pairs", k_pairs,
    "--restrict-tags", "HIST,HIST", "--out", out_und
  ))
  assert_equal(res_und$status, 0L, "king undeclared exit status")
  df_und <- fread(out_und, na.strings = "", data.table = FALSE)
  assert_equal(nrow(df_und), 1L, "one HIST-HIST duplicate")
  assert_equal(c(df_und$id1, df_und$id2), c("H1", "H9"), "HIST-HIST ids")

  # headerless .kin0 without regex
  kin0_nohdr <- file.path(tmp, "nohdr.kin0")
  writeLines("0\tQ1\t0\tH1\t1000\t0.2\t0.0\t0.49", kin0_nohdr)
  df_nh <- load_kin0(kin0_nohdr)
  assert_equal(nrow(df_nh), 1L, "headerless kin0 row count")
  assert_equal(df_nh$id1, "Q1", "headerless id1")
})

run_test("parse_manifests direct and linkage modes", function(tmp) {
  manifest_xlsx <- file.path(fixtures_dir, "manifest.xlsx")
  linkage_xlsx <- file.path(fixtures_dir, "linkage.xlsx")

  out_dir_prefix <- file.path(tmp, "direct")
  res1 <- run_rscript("parse_manifests.R", c(
    "--manifest", manifest_xlsx, "--sheet", "samples",
    "--id-col", "SAMPLE_ID", "--uid-col", "uniqueID",
    "--uid-regex", "^COHORT-(.+)$", "--out-prefix", out_dir_prefix
  ))
  assert_equal(res1$status, 0L, "parse_manifests direct exit status")
  assert_equal(
    readLines(paste0(out_dir_prefix, "_declared_identity.tsv")),
    c("CF001\tST01", "CF002\tST02", "CF003\tST02", "CF004\t"),
    "direct declared_identity"
  )
  assert_equal(
    readLines(paste0(out_dir_prefix, "_declared_duplicate_pairs.tsv")),
    "CF002\tCF003",
    "duplicate pairs"
  )

  out_lnk_prefix <- file.path(tmp, "linked")
  res2 <- run_rscript("parse_manifests.R", c(
    "--manifest", manifest_xlsx, "--sheet", "samples",
    "--id-col", "SAMPLE_ID", "--uid-col", "uniqueID",
    "--uid-regex", "^COHORT-(.+)$",
    "--linkage-file", linkage_xlsx, "--linkage-sheet", "linkage",
    "--linkage-key-col", "LINKAGE_ID", "--linkage-val-col", "STUDYID",
    "--out-prefix", out_lnk_prefix
  ))
  assert_equal(res2$status, 0L, "parse_manifests linkage exit status")
  assert_equal(
    readLines(paste0(out_lnk_prefix, "_declared_identity.tsv")),
    c("CF001\tCHIP_A", "CF002\tCHIP_B1;CHIP_B2", "CF003\tCHIP_B1;CHIP_B2", "CF004\t"),
    "linkage declared_identity with multi-key join"
  )
})

run_test("merge_and_king tag_ids, --dry-run, and --sbatch", function(tmp) {
  fam <- file.path(tmp, "test.fam")
  idmap <- file.path(tmp, "test.idmap")
  writeLines(c("F1 S1 0 0 1 -9", "F2 S2 0 0 2 -9"), fam)
  n_tagged <- tag_ids(fam, "COHORT_A", idmap)
  assert_equal(n_tagged, 2L, "tag_ids count")
  assert_equal(readLines(idmap), c("F1 S1 COHORT_A__S1 COHORT_A__S1", "F2 S2 COHORT_A__S2 COHORT_A__S2"), "idmap lines")

  res_dry <- run_rscript("merge_and_king.R", c(
    "--fileset-a-bfile", "a", "--fileset-a-tag", "A",
    "--fileset-b-bfile", "b", "--fileset-b-tag", "B",
    "--keep-snplist", "k.snplist", "--flip-snplist", "f.snplist",
    "--pos-override", "p.txt", "--out-prefix", file.path(tmp, "out"), "--dry-run"
  ))
  assert_equal(res_dry$status, 0L, "merge_and_king dry-run exit status")
  assert_true(grepl("bcftools merge", res_dry$stderr, fixed = TRUE), "dry-run emits bcftools merge")
  assert_true(grepl("--make-king-table", res_dry$stderr, fixed = TRUE), "dry-run emits --make-king-table")

  sb_file <- file.path(tmp, "job.sbatch")
  res_sb <- run_rscript("merge_and_king.R", c(
    "--fileset-a-bfile", "a", "--fileset-a-tag", "A",
    "--fileset-b-bfile", "b", "--fileset-b-tag", "B",
    "--keep-snplist", "k.snplist", "--out-prefix", "work/combo",
    "--sbatch", "--sbatch-out", sb_file, "--r-module", "r/4.6.0"
  ))
  assert_equal(res_sb$status, 0L, "sbatch exit status")
  sb_txt <- paste(readLines(sb_file), collapse = "\n")
  assert_true(grepl("module load r/4.6.0", sb_txt, fixed = TRUE), "sbatch includes --r-module")
  assert_true(grepl("Rscript ", sb_txt, fixed = TRUE), "sbatch invokes Rscript")
  assert_true(!grepl("--sbatch", sb_txt, fixed = TRUE), "sbatch strips --sbatch flags from inner command")
  assert_true(!grepl("--r-module", sb_txt, fixed = TRUE), "sbatch strips --r-module from inner command")
})

cat(sprintf("\nAll %d test suites passed.\n", .n_pass))
