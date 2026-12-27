#!/usr/bin/env Rscript
# Phase 1: Outcome-Blinded Schema Inspection & Data Map Verification
#
# PURPOSE:
#   Run immediately after `scripts/00_download_data.R` completes (once Synapse
#   ACT access is approved) and BEFORE `docs/protocol.md` is finalized/committed.
#
# STRICT OUTCOME-BLINDING GUARDRAIL:
#   This script NEVER reads values, summaries, or distributions of any outcome,
#   progression, death, or follow-up censoring variable. All outcome columns are
#   dropped immediately upon table load after recording column names only.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
})

crc_dir <- file.path("data", "raw", "CRC_v2.0")
if (!dir.exists(crc_dir)) {
  stop("Directory not found: ", crc_dir, ". Run scripts/00_download_data.R first.", call. = FALSE)
}

# Explicit regex matching all survival, progression, death, TTNT, and response
# assessment columns across GENIE BPC CRC v2.0-public tables.
OUTCOME_COL_PATTERN <- paste(
  c(
    "^os_",
    "^tt_os_",
    "^pfs_",
    "^tt_pfs_",
    "^ttnt_",
    "^hybrid_death_",
    "^age_death_",
    "^dob_lastalive_",
    "^age_last_fu_",
    "^last_alive_",
    "^last_oncvisit_",
    "^last_anyvisit_",
    "^enroll_hospice_",
    "^image_overall$",
    "^md_ca_status$"
  ),
  collapse = "|"
)

strip_outcomes <- function(df) {
  outcome_cols <- grep(OUTCOME_COL_PATTERN, names(df), value = TRUE)
  list(
    blinded_df = df[, setdiff(names(df), outcome_cols), drop = FALSE],
    blinded_cols = outcome_cols,
    total_cols = ncol(df)
  )
}

expected_clinical <- tribble(
  ~genie_name,         ~file_name,                                ~pk_cols,
  "pt_char",           "patient_level_dataset.csv",               c("cohort", "record_id"),
  "ca_dx_index",       "cancer_level_dataset_index.csv",          c("cohort", "record_id", "ca_seq"),
  "ca_dx_non_index",   "cancer_level_dataset_non_index.csv",      c("cohort", "record_id", "ca_seq"),
  "ca_drugs",          "regimen_cancer_level_dataset.csv",        c("cohort", "record_id", "ca_seq", "regimen_number"),
  "prissmm_pathology", "pathology_report_level_dataset.csv",      c("cohort", "record_id", "path_proc_number", "path_rep_number"),
  "prissmm_imaging",   "imaging_level_dataset.csv",               c("cohort", "record_id", "scan_number"),
  "prissmm_md",        "med_onc_note_level_dataset.csv",          c("cohort", "record_id", "md_visit_number"),
  "tumor_marker",      "tm_level_dataset.csv",                    c("cohort", "record_id", "tm_number"),
  "cpt",               "cancer_panel_test_level_dataset.csv",     c("cohort", "record_id", "ca_seq", "cpt_number")
)

message("=== 1. Loading Clinical & PRISSMM Tables (Outcome-Blinded) ===")
loaded_blinded <- list()
summary_rows <- list()

for (i in seq_len(nrow(expected_clinical))) {
  row_info <- expected_clinical[i, ]
  fpath <- file.path(crc_dir, row_info$file_name)
  if (!file.exists(fpath)) {
    warning("Missing expected clinical file: ", fpath)
    next
  }
  raw_df <- readr::read_csv(fpath, show_col_types = FALSE, progress = FALSE)
  n_rows <- nrow(raw_df)
  res <- strip_outcomes(raw_df)
  rm(raw_df) # Immediately discard unblinded object

  bdf <- res$blinded_df
  loaded_blinded[[row_info$genie_name]] <- bdf

  pk <- row_info$pk_cols[[1]]
  pk_present <- all(pk %in% names(bdf))
  pk_unique <- if (pk_present) {
    nrow(distinct(bdf, across(all_of(pk)))) == n_rows
  } else {
    NA
  }
  n_pts <- if ("record_id" %in% names(bdf)) n_distinct(bdf$record_id) else NA_integer_

  summary_rows[[i]] <- tibble(
    table_key = row_info$genie_name,
    file_name = row_info$file_name,
    n_rows = n_rows,
    n_cols = res$total_cols,
    n_outcome_cols_blinded = length(res$blinded_cols),
    n_distinct_patients = n_pts,
    pk_cols = paste(pk, collapse = " + "),
    pk_is_unique = pk_unique
  )
}

clinical_summary <- bind_rows(summary_rows)
print(clinical_summary, n = 20, width = 140)

message("\n=== 2. Inspecting Genomic & Supplementary Files (Schema & Row Counts Only) ===")
all_files <- list.files(crc_dir, recursive = TRUE, full.names = TRUE)
other_files <- setdiff(
  all_files,
  file.path(crc_dir, expected_clinical$file_name)
)

genomic_summary <- map_dfr(other_files, function(fp) {
  rel_name <- sub(paste0("^", gsub("\\\\", "/", crc_dir), "/?"), "", gsub("\\\\", "/", fp))
  fsize_mb <- round(file.info(fp)$size / (1024^2), 2)
  ext <- tolower(tools::file_ext(fp))
  n_lines <- if (ext %in% c("csv", "txt", "tsv", "maf")) {
    length(readr::read_lines(fp, progress = FALSE))
  } else {
    NA_integer_
  }
  tibble(file = rel_name, size_mb = fsize_mb, total_lines = n_lines)
})
print(genomic_summary, n = 50, width = 120)

message("\n=== 3. Outcome-Blinded Feasibility Check (Arm Sizes & Panel Coverage Only) ===")
# Verify baseline eligibility & exposure counts WITHOUT any outcome columns
if (all(c("pt_char", "ca_dx_index", "ca_drugs", "cpt") %in% names(loaded_blinded))) {
  idx <- loaded_blinded$ca_dx_index |>
    arrange(record_id, ca_seq) |>
    group_by(record_id) |>
    slice(1) |>
    ungroup()

  cat("First index CRC patients:", nrow(idx), "\n")
  cat("Derived stage_dx distribution:\n")
  print(count(idx, stage_dx, dmets_stage_i_iii))

  cat("\nObserved NGS panels (cpt_seq_assay_id) in cpt:\n")
  print(count(loaded_blinded$cpt, institution, cpt_seq_assay_id, sort = TRUE), n = 30)
}

dir.create(file.path("data", "derived"), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(clinical_summary, file.path("data", "derived", "phase1_table_summary.csv"))
message("\nSaved table summary to data/derived/phase1_table_summary.csv (zero outcome values accessed).")
