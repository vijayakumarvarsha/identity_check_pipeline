# Identity Check Pipeline (R)

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

A self-contained R pipeline for genotype-based sample identity verification, cross-cohort matching, and replicate/duplicate detection across PLINK filesets and `.raw` dosage exports.

It supports two complementary matching methods:

1. **Genotype-concordance engine** (`run_identity_check.R` / `identity_check_engine.R`) — computes all-pairs genotype concordance via one-hot matrix multiplication over shared, non-ambiguous SNPs exported with `plink2 --export A`.
2. **KING-robust kinship pipeline** (`merge_and_king.R` / `king_identity_check.R`) — merges two PLINK filesets (with optional cross-build harmonization via `harmonize_build.R`), computes `--make-king-table` kinship via `plink2` and `bcftools`, and classifies matches or sweeps for undeclared duplicates.

## Background

This started as a one-off check for a recurring problem in longitudinal cohort studies: a cohort gets genotyped once, then re-genotyped years later on a different array/build as new samples are added, and the two genotyping rounds need to be confirmed as referring to the same people before any downstream analysis treats them as linked. Manual ID reconciliation (matching study IDs across the legacy and current manifests) answers "do the labels match?" but not "is the genetic data actually the same person?" — mislabeling, sample swaps, and manifest-entry errors can all produce a clean ID match on the wrong sample, or a mismatch on the right one.

The pipeline answers that second question directly from the genotype data: it cross-checks a legacy genotyped dataset against a newer genotyped dataset of the (nominally) same cohort, using genotype concordance and/or KING-robust kinship rather than trusting declared IDs alone, and flags cases where the genetic evidence and the manifest disagree. The original version was written for one specific legacy-vs-current dataset pair; this R port generalizes the CLI, manifest parsing, and build-harmonization steps so it can be pointed at any two PLINK filesets without cohort-specific code.

## Highlights

- **All-pairs concordance via one-hot matrix multiplication** — genotype classes (`0`/`1`/`2`) are one-hot encoded and compared with `tcrossprod`, turning an $O(n^2 \times p)$ pairwise comparison into a handful of matrix products.
- **Zero-dependency CLI layer** (`cli_utils.R`) — a small base-R argument parser (flags, types, choices, subcommands, `--help`) written without `optparse`/`argparse`, so the pipeline has no CLI-framework dependency at all.
- **Cross-build/strand harmonization** — detects allele-flip vs. direct-match vs. mismatch between two genome builds using strand complementation logic, before filesets are merged.
- **End-to-end bioinformatics tooling integration** — drives `plink2` and `bcftools` through a VCF-merge round trip, with a `--dry-run` mode that prints every shell command without executing it, and a `--sbatch` mode that emits a ready-to-submit SLURM script for HPC clusters.
- **Synthetic, pure-R test suite** (`tests/test_pipeline.R`) — exercises every script's CLI surface with no external binaries required; `merge_and_king.R`'s actual `plink2`/`bcftools` calls are covered only via its `--dry-run` command-emission path, not real execution — see [Testing & Verification Status](#testing--verification-status) for the HPC caveat.

## Requirements

- **R** (`>= 4.0`, verified on R 4.6.0)
- **CRAN packages**: `data.table`, `readxl` (CLI parsing uses zero-dependency base R in `scripts/cli_utils.R`)
- **External binaries** (only required for `merge_and_king.R` without `--dry-run`, and for exporting `.raw` inputs):
  - `plink2` (e.g., `2.0.0-a.6.9`)
  - `bcftools` (e.g., `1.23.1`)

## Repository Structure

```text
identity_check_pipeline/
├── README.md
├── scripts/
│   ├── cli_utils.R              # Shared base-R CLI parser, path helpers, and TSV ID-map loader
│   ├── parse_manifests.R        # Excel manifest -> declared-identity & duplicate-pair TSVs
│   ├── build_shared_panel.R     # Shared, non-ambiguous, autosomal SNP panel from two .bim files
│   ├── harmonize_build.R        # Cross-build/strand harmonization plan & non-destructive .bim rewrite
│   ├── identity_check_engine.R  # Core concordance engine (load_raw, align_to, matmul concordance, classifiers)
│   ├── run_identity_check.R     # CLI entry point for concordance checks (declared / undeclared / within-cohort)
│   ├── merge_and_king.R         # PLINK2 + bcftools VCF-round-trip merge and --make-king-table driver
│   └── king_identity_check.R    # KING .kin0 calibration, classification, swap detection, and duplicate sweep
└── tests/
    ├── test_pipeline.R          # Self-contained synthetic test suite (all scripts)
    └── fixtures/
        ├── manifest.xlsx        # Synthetic sample manifest fixture
        └── linkage.xlsx         # Synthetic linkage workbook fixture
```

## Pipeline Overview

```mermaid
flowchart LR
    M["Excel Manifest(s)"] -->|parse_manifests.R| TSV["declared_identity.tsv &amp; declared_duplicate_pairs.tsv"]
    B1["Fileset A (.bim)"] --> P["build_shared_panel.R"]
    B2["Fileset B (.bim)"] --> P
    P -->|panel rsIDs| R1["plink2 --export A (.raw)"]
    R1 --> RIC["run_identity_check.R"]
    TSV --> RIC
    RIC --> OUT1["Concordance CSV"]

    B1 --> HB["harmonize_build.R plan/rewrite"]
    B2 --> HB
    HB -->|keep / flip / pos_override| MK["merge_and_king.R"]
    MK -->|.kin0| KIC["king_identity_check.R"]
    TSV --> KIC
    KIC --> OUT2["KING CSV"]
```

---

## Method 1: Genotype-Concordance Pipeline

### 1. Build a shared SNP panel (`scripts/build_shared_panel.R`)

Finds SNPs present in both PLINK `.bim` files (matched by rsID) with matching chromosomes, autosomal coordinates (`1–22` by default), non-ambiguous alleles (drops `A/T`, `C/G`, indels, and non-ACGT alleles), and identical unordered allele sets.

```bash
Rscript scripts/build_shared_panel.R \
  --bim-a cohort_a.bim \
  --bim-b cohort_b.bim \
  --out work/shared_panel.txt
```

Options:
- `--bim-a`, `--bim-b` *(required)*: Input PLINK `.bim` files.
- `--out` *(required)*: Output file path (sorted rsIDs, one per line).
- `--allow-non-autosomal`: Include non-autosomal chromosomes (e.g. `X`); excluded by default.

Export each cohort at this panel using `plink2 --extract work/shared_panel.txt --export A` to produce `.raw` files.

### 2. Run concordance check (`scripts/run_identity_check.R`)

Aligns query and reference `.raw` files by rsID (automatically reordering columns and flipping dosage `2 - x` where counted alleles differ), computes all-pairs concordance (`matches / valid_sites`) via one-hot matrix multiplication (`identity_check_engine.R`), selects each row's best match, and classifies against `--thresh` (default `0.85`).

#### Mode A: `declared` (confirm/refute declared query identities)

```bash
Rscript scripts/run_identity_check.R \
  --query query.raw \
  --reference reference.raw \
  --mode declared \
  --declared-identity query_declared_ids.tsv \
  --reference-identity reference_ids.tsv \
  --out results/declared_check.csv
```

Output columns: `query_id`, `declared_identity`, `concordance`, `matched_reference_id`, `matched_identity`, `status`
- `CONFIRMED`: best match ≥ threshold and `matched_identity == declared_identity`
- `DIFFERENT_study_id`: best match ≥ threshold but `matched_identity != declared_identity`
- `matched_chip_has_no_known_studyid`: best match ≥ threshold, but reference ID has no resolvable identity (`NA` / empty in `--reference-identity`)
- `no_old_chip_matches`: no reference sample cleared `--thresh` (or all sites missing)

#### Mode B: `undeclared` (cross-cohort / best-match report without declared IDs)

```bash
Rscript scripts/run_identity_check.R \
  --query cohort_a.raw \
  --reference cohort_b.raw \
  --mode undeclared \
  --out results/undeclared_check.csv
```

Output columns: `query_id`, `concordance`, `matched_reference_id`, `status` (`MATCHED` or `no_match`).

#### Mode C: `within-cohort` (self-comparison duplicate/replicate check)

Compares `--query` against itself (excluding the diagonal self-match) using `--declared-identity` as a replicate group-key map:

```bash
Rscript scripts/run_identity_check.R \
  --query cohort.raw \
  --mode within-cohort \
  --declared-identity cohort_group_key.tsv \
  --out results/within_cohort.csv
```

Output columns: `id`, `group`, `best_match_id`, `concordance`, `status`
- `CONFIRMED_declared_replicate`: sample has ≥1 declared partner in its group, best match shares the same group, and concordance ≥ `--thresh`
- `REPLICATE_DISCORDANT`: sample has ≥1 declared partner in its group, but best match is below `--thresh`
- `UNEXPECTED_MATCH`: sample has no declared partner in its group, yet best match ≥ `--thresh`
- `UNIQUE_NO_ISSUE`: unique sample with best match below `--thresh`
- `no_match_found`: all pairwise comparisons were `NA`

---

## Method 2: KING-Kinship Pipeline

### 1. Cross-build harmonization (`scripts/harmonize_build.R`, optional)

Use when the two PLINK filesets are on different genome builds or strand conventions:

```bash
# Step 1: Plan keep list, strand flips, and position overrides
Rscript scripts/harmonize_build.R plan \
  --bim-a hist.bim \
  --bim-b curr.bim \
  --reference-side a \
  --out-prefix work/harmonize

# Step 2 (optional standalone rewrite): Apply plan to produce a new .bim (never overwrites input)
Rscript scripts/harmonize_build.R rewrite \
  --bim curr.bim \
  --flip work/harmonize.flip.snplist \
  --pos-override work/harmonize.pos_override.txt \
  --out work/curr_harmonized.bim
```

`plan` drops duplicate rsIDs, non-autosomal/invalid positions (unless `--allow-non-autosomal`), indels, palindromic SNPs (`A/T`, `C/G`), allele mismatches, and any rsIDs that collide on `(chrom, pos)` after position override (required for `bcftools merge`).

### 2. Merge filesets and compute `.kin0` (`scripts/merge_and_king.R`)

Sorts variants, extracts shared SNPs (and optional `--keep-samples-{a,b}`), applies cross-build harmonization if provided, tags sample IDs as `TAG__IID`, forces aligned REF/ALT orientation, merges via `bcftools merge`, and runs `plink2 --make-king-table`.

```bash
Rscript scripts/merge_and_king.R \
  --fileset-a-bfile hist --fileset-a-tag HIST \
  --fileset-b-bfile curr --fileset-b-tag CURR \
  --keep-snplist work/harmonize.keep.snplist \
  --flip-snplist work/harmonize.flip.snplist \
  --pos-override work/harmonize.pos_override.txt \
  --harmonize-side b \
  --out-prefix work/combo
```

For HPC clusters, add `--sbatch` (and optionally `--sbatch-out job.sbatch` and `--r-module r/4.6.0`) to emit a SLURM submission script instead of executing locally, or `--dry-run` to inspect all shell commands without running them.

### 3. Classify KING `.kin0` output (`scripts/king_identity_check.R`)

Default kinship cutoff is `--thresh 0.354` (KING duplicate/MZ-twin threshold).

**Declared-identity mode** (with `--known-pairs` calibration and reciprocal A↔B swap detection):

```bash
Rscript scripts/king_identity_check.R \
  --kin0 work/combo_king.kin0 \
  --id-strip-regex '^(?P<tag>[A-Za-z_]+)__(?P<id>.+?)_(?P=tag)__.*$' \
  --query-tag CURR \
  --reference-tag HIST \
  --declared-identity query_declared_ids.tsv \
  --reference-identity historical_ids.tsv \
  --known-pairs known_same_person_pairs.tsv \
  --out results/king_declared.csv
```

**Undeclared-duplicate sweep** (`--undeclared-duplicates`, optionally restricted with `--restrict-tags TAG1,TAG2`, e.g. `HIST,HIST` for within-cohort historical duplicates):

```bash
Rscript scripts/king_identity_check.R \
  --kin0 work/combo_king.kin0 \
  --id-strip-regex '^(?P<tag>[A-Za-z_]+)__(?P<id>.+?)_(?P=tag)__.*$' \
  --undeclared-duplicates \
  --known-pairs known_same_person_pairs.tsv \
  --restrict-tags HIST,HIST \
  --out results/king_duplicates.csv
```

> **Note on `--id-strip-regex`**: Passing `--double-id` after `TAG__IID` tagging during VCF round-trip can produce doubled sample IDs such as `HIST__6903999073_R02C02_HIST__6903999073_R02C02`. Pass a PCRE regex with named groups `tag` and `id` via `--id-strip-regex` to recover both cleanly; omit it if your `.kin0` IDs are already unprefixed.

---

## Manifest Preparation (`scripts/parse_manifests.R`)

Converts an Excel sample manifest into the two headerless TSVs consumed by `run_identity_check.R` and `king_identity_check.R`:

```bash
# Direct capture (regex capture group IS the declared identity)
Rscript scripts/parse_manifests.R \
  --manifest study_a_samples.xlsx --sheet samples \
  --id-col SAMPLE_ID --uid-col uniqueID --uid-regex '^STUDY_A-(TG\d+|CG\d+)$' \
  --out-prefix work/study_a

# Linkage-table indirection (regex capture resolves through a linkage workbook)
Rscript scripts/parse_manifests.R \
  --manifest study_b_samples.xlsx --sheet sample_sheet \
  --id-col SAMPLE_ID --uid-col uniqueID --uid-regex '^STUDY_B-(.+)$' \
  --linkage-file linkage.xlsx --linkage-sheet "STUDYID and ChipID" \
  --linkage-key-col LINKAGE_ID --linkage-val-col STUDYID \
  --out-prefix work/study_b
```

Produces:
- `<out-prefix>_declared_identity.tsv` (`id<TAB>declared_identity`, empty value if unresolved)
- `<out-prefix>_declared_duplicate_pairs.tsv` (`id1<TAB>id2` for rows sharing `--uid-col`)

---

## Input File Formats

- **ID maps** (`--declared-identity`, `--reference-identity`): Headerless 2-column TSV (`id<TAB>value`). An empty value after the tab indicates an unresolvable identity (`NA`).
- **Known pairs** (`--known-pairs`): Headerless 2-column TSV (`id1<TAB>id2`).
- **PLINK `.raw`**: Output of `plink2 --export A` with standard metadata columns (`FID`, `IID`, `PAT`, `MAT`, `SEX`, `PHENOTYPE`) followed by `<rsid>_<counted_allele>` dosage columns (`0`/`1`/`2`/`NA`).
- **PLINK `.kin0`**: Output of `plink2 --make-king-table` (`#FID1 IID1 FID2 IID2 NSNP HETHET IBS0 KINSHIP`), accepted with or without the header line.

---

## Testing & Verification Status

Run the synthetic test suite from the repository root:

```bash
Rscript tests/test_pipeline.R
```

This exercises `build_shared_panel.R`, `harmonize_build.R`, `run_identity_check.R` (all three modes), `king_identity_check.R` (declared, reciprocal swap, and undeclared-duplicate modes), `parse_manifests.R` (direct and linkage modes), and `merge_and_king.R` (`tag_ids`, `--dry-run`, and `--sbatch`).

**HPC caveat**: `merge_and_king.R` stages that shell out to `plink2` and `bcftools` have only been verified with `--dry-run` locally. Before trusting `.kin0` results on a new dataset, run `merge_and_king.R` on a small subsampled fileset containing known duplicate samples and verify via `king_identity_check.R --known-pairs` that known duplicates calibrate near `~0.5` kinship.
