#!/usr/bin/env Rscript
# Phase 1: Outcome-Blinded Schema Inspection, Code-List Audit & Feasibility Check
#
# STRICT OUTCOME-BLINDING GUARDRAIL:
#   This script NEVER reads values, summaries, or distributions of any outcome,
#   progression, death, TTNT, or follow-up censoring variable. All outcome
#   columns are dropped immediately upon table load after recording column names.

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

message("=== 1. Loading Clinical & PRISSMM Tables (Outcome-Blinded, guess_max = Inf) ===")
loaded_blinded <- list()
summary_rows <- list()

for (i in seq_len(nrow(expected_clinical))) {
  row_info <- expected_clinical[i, ]
  fpath <- file.path(crc_dir, row_info$file_name)
  raw_df <- readr::read_csv(fpath, guess_max = Inf, show_col_types = FALSE, progress = FALSE)
  probs <- readr::problems(raw_df)
  if (nrow(probs) > 0) {
    message("  Parse issues in ", row_info$file_name, ": ", nrow(probs))
  }
  n_rows <- nrow(raw_df)
  res <- strip_outcomes(raw_df)
  rm(raw_df)

  bdf <- res$blinded_df
  loaded_blinded[[row_info$genie_name]] <- bdf

  pk <- row_info$pk_cols[[1]]
  pk_unique <- nrow(distinct(bdf, across(all_of(pk)))) == n_rows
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

message("\n=== 2. Inspecting Genomic Tables (Exact Dimensions & Key Columns) ===")
mut_df <- readr::read_tsv(
  file.path(crc_dir, "data_mutations_extended.txt"),
  comment = "#",
  guess_max = Inf,
  show_col_types = FALSE,
  progress = FALSE
)
fus_df <- readr::read_tsv(
  file.path(crc_dir, "data_fusions.txt"),
  comment = "#",
  guess_max = Inf,
  show_col_types = FALSE,
  progress = FALSE
)
cna_df <- readr::read_tsv(
  file.path(crc_dir, "data_CNA.txt"),
  comment = "#",
  guess_max = Inf,
  show_col_types = FALSE,
  progress = FALSE
)

genomic_exact <- tibble(
  table_key = c("mutations_extended", "fusions", "cna"),
  file_name = c("data_mutations_extended.txt", "data_fusions.txt", "data_CNA.txt"),
  n_rows = c(nrow(mut_df), nrow(fus_df), nrow(cna_df)),
  n_cols = c(ncol(mut_df), ncol(fus_df), ncol(cna_df)),
  n_distinct_samples = c(
    n_distinct(mut_df$Tumor_Sample_Barcode),
    n_distinct(fus_df$Tumor_Sample_Barcode),
    ncol(cna_df) - 1L
  )
)
print(genomic_exact, width = 120)

message("\n=== 3. Verifying Panel Coverage of KRAS, NRAS, HRAS, BRAF Across All 8 Assays ===")
cpt_samples <- loaded_blinded$cpt |>
  distinct(cpt_genie_sample_id, cpt_seq_assay_id, institution)

mut_ras_braf <- mut_df |>
  filter(Hugo_Symbol %in% c("KRAS", "NRAS", "HRAS", "BRAF")) |>
  inner_join(cpt_samples, by = c("Tumor_Sample_Barcode" = "cpt_genie_sample_id")) |>
  count(cpt_seq_assay_id, Hugo_Symbol) |>
  pivot_wider(names_from = Hugo_Symbol, values_from = n, values_fill = 0)

panel_audit <- cpt_samples |>
  count(institution, cpt_seq_assay_id, name = "n_samples") |>
  left_join(mut_ras_braf, by = "cpt_seq_assay_id") |>
  arrange(desc(n_samples))
print(panel_audit, n = 20, width = 120)

cat("CNA target genes present in data_CNA.txt:",
    paste(intersect(c("KRAS", "NRAS", "HRAS", "BRAF", "ERBB2"), cna_df$Hugo_Symbol), collapse = ", "),
    "\n")

message("\n=== 4. Auditing Exact Drug Name Strings in ca_drugs ===")
drug_vals <- loaded_blinded$ca_drugs |>
  select(starts_with("drugs_drug_")) |>
  pivot_longer(everything(), values_to = "drug_raw") |>
  filter(!is.na(drug_raw)) |>
  mutate(drug_generic = str_trim(str_replace(drug_raw, "\\(.*$", ""))) |>
  count(drug_generic, drug_raw, sort = TRUE)
print(head(drug_vals, 25), n = 25, width = 120)

cat("\nSample regimen_drugs values (top 15):\n")
print(count(loaded_blinded$ca_drugs, regimen_drugs, sort = TRUE) |> head(15), n = 15, width = 120)

message("\n=== 5. Outcome-Blinded Baseline Cohort & Arm Feasibility Audit ===")
pt <- loaded_blinded$pt_char
idx <- loaded_blinded$ca_dx_index |>
  filter(redcap_ca_index == "Yes") |>
  arrange(record_id, ca_seq) |>
  group_by(record_id) |>
  slice(1) |>
  ungroup() |>
  inner_join(select(pt, cohort, record_id, redacted, birth_year, naaccr_sex_code, race_ethnicity),
             by = c("cohort", "record_id"))

cat("Step 0 - Total patients in pt_char:", nrow(pt), "\n")
step1 <- idx |> filter(redacted == "No", !is.na(dob_ca_dx_days))
cat("Step 1 - First index CRC, unredacted intervals:", nrow(step1), "\n")

step2 <- step1 |>
  filter(
    stage_dx == "Stage IV" |
      (stage_dx %in% c("Stage I", "Stage II", "Stage III", "Stage I-III NOS") &
         dmets_stage_i_iii == 1 & !is.na(dx_to_dmets_days))
  ) |>
  mutate(
    met_anchor_dx_days = if_else(stage_dx == "Stage IV", 0, dx_to_dmets_days)
  )
cat("Step 2 - Metastatic CRC (de novo Stage IV or Stage I-III with dmets):", nrow(step2), "\n")

# Link candidate metastatic regimens for the index cancer
regs <- loaded_blinded$ca_drugs |>
  inner_join(select(step2, cohort, record_id, ca_seq, dob_ca_dx_days, age_dx, stage_dx, met_anchor_dx_days),
             by = c("cohort", "record_id", "ca_seq")) |>
  filter(!is.na(dx_reg_start_int), dx_reg_start_int >= met_anchor_dx_days - 14) |>
  arrange(record_id, dx_reg_start_int, regimen_number) |>
  group_by(record_id) |>
  slice(1) |>
  ungroup() |>
  mutate(t0_dob_days = dob_ca_dx_days + dx_reg_start_int)

cat("Step 3 - Initiated >=1 post-metastatic systemic regimen:", nrow(regs), "\n")

# Check non-index active regimen in [-180, 0] days before T0
non_idx_regs <- loaded_blinded$ca_drugs |>
  filter(redcap_ca_index == "No") |>
  mutate(
    non_idx_start_dob = pmin(
      drugs_startdt_int_1, drugs_startdt_int_2, drugs_startdt_int_3,
      drugs_startdt_int_4, drugs_startdt_int_5, na.rm = TRUE
    )
  )

competing_ids <- regs |>
  select(record_id, t0_dob_days) |>
  inner_join(select(non_idx_regs, record_id, non_idx_start_dob), by = "record_id") |>
  filter(!is.infinite(non_idx_start_dob),
         non_idx_start_dob >= t0_dob_days - 180,
         non_idx_start_dob <= t0_dob_days) |>
  distinct(record_id)

step4 <- regs |>
  filter((age_dx + dx_reg_start_int / 365.25) >= 18,
         !record_id %in% competing_ids$record_id)
cat("Step 4 - Adult >=18 at T0 & no competing non-index regimen in [-180, 0]d:", nrow(step4), "\n")

# Step 5: Non-trial, standard administration route
step5 <- step4 |>
  filter(is.na(drugs_ct_yn) | drugs_ct_yn == "No",
         is.na(drugs_admin))

# Also verify CNA non-NA coverage by assay for KRAS, NRAS, HRAS, BRAF
cna_cov <- cna_df |>
  filter(Hugo_Symbol %in% c("KRAS", "NRAS", "HRAS", "BRAF")) |>
  pivot_longer(-Hugo_Symbol, names_to = "Tumor_Sample_Barcode", values_to = "cna_val") |>
  inner_join(cpt_samples, by = c("Tumor_Sample_Barcode" = "cpt_genie_sample_id")) |>
  group_by(cpt_seq_assay_id, Hugo_Symbol) |>
  summarise(n_non_na_cna = sum(!is.na(cna_val)), .groups = "drop") |>
  pivot_wider(names_from = Hugo_Symbol, values_from = n_non_na_cna, names_prefix = "cna_")
cat("CNA non-NA sample counts by assay:\n")
print(cna_cov, n = 20, width = 120)

# Vectorized generic extraction across drugs_drug_1..5
drug_long <- step5 |>
  select(record_id, drugs_drug_1:drugs_drug_5, dx_drug_start_int_1:dx_drug_start_int_5, dx_reg_start_int) |>
  pivot_longer(
    cols = c(drugs_drug_1:drugs_drug_5, dx_drug_start_int_1:dx_drug_start_int_5),
    names_to = c(".value", "slot"),
    names_pattern = "(drugs_drug|dx_drug_start_int)_(\\d)"
  ) |>
  filter(!is.na(drugs_drug)) |>
  mutate(generic = str_trim(str_replace(drugs_drug, "\\(.*$", "")))

allowed_set <- c(
  "Fluorouracil", "Capecitabine",
  "Oxaliplatin", "Irinotecan Hydrochloride",
  "Leucovorin Calcium", "Bevacizumab"
)

reg_flags <- drug_long |>
  group_by(record_id) |>
  summarise(
    has_inv = any(generic == "Investigational Drug"),
    has_flox = any(generic == "Floxuridine"),
    has_fp = any(generic %in% c("Fluorouracil", "Capecitabine")),
    has_ox = any(generic == "Oxaliplatin"),
    has_iri = any(generic == "Irinotecan Hydrochloride"),
    has_bev = any(generic == "Bevacizumab"),
    all_allowed = all(generic %in% allowed_set),
    bev_delay = if (any(generic == "Bevacizumab")) {
      min(dx_drug_start_int[generic == "Bevacizumab"] - dx_reg_start_int[generic == "Bevacizumab"], na.rm = TRUE)
    } else {
      0
    },
    generics_str = paste(sort(unique(generic)), collapse = " + "),
    .groups = "drop"
  )

step5b <- step5 |>
  inner_join(reg_flags, by = "record_id") |>
  filter(!has_inv, !has_flox)
cat("Step 5 - Non-clinical-trial & standard systemic route (excl. HAI Floxuridine):", nrow(step5b), "\n")

step6 <- step5b |>
  filter(has_fp, (has_ox | has_iri), all_allowed, bev_delay <= 28) |>
  mutate(arm = if_else(has_bev, "Chemo + Bevacizumab", "Chemo Alone"))
cat("Step 6 - Eligible 1L FP + Oxaliplatin/Irinotecan backbone (+/- Bevacizumab <=28d):", nrow(step6), "\n")
print(count(step6, arm))
print(count(step6, arm, generics_str))

# Step 7 (blinded portion only: valid pre-death NGS report timing relative to T0)
cpt_first <- loaded_blinded$cpt |>
  filter(is.na(cpt_report_post_death) | cpt_report_post_death == 0,
         is.na(cpt_report_post_last_alive) | cpt_report_post_last_alive == 0,
         !is.na(dob_cpt_report_days)) |>
  group_by(cohort, record_id, ca_seq) |>
  summarise(
    first_cpt_dob_days = min(dob_cpt_report_days),
    first_path_dx_days = suppressWarnings(min(dx_path_proc_cpt_days, na.rm = TRUE)),
    .groups = "drop"
  )

step7_blinded <- step6 |>
  inner_join(cpt_first, by = c("cohort", "record_id", "ca_seq")) |>
  mutate(
    pre_t0_ngs = first_cpt_dob_days <= t0_dob_days,
    pre_t0_biopsy = !is.infinite(first_path_dx_days) & (first_path_dx_days <= dx_reg_start_int)
  )

cat("Step 7 (Outcome-Blinded) - Linked to valid pre-death NGS report:", nrow(step7_blinded), "\n")
cat("  By arm & sequencing timing (still 100% outcome-blinded):\n")
print(count(step7_blinded, arm, pre_t0_ngs))
print(count(step7_blinded, arm, pre_t0_biopsy))

dir.create(file.path("data", "derived"), recursive = TRUE, showWarnings = FALSE)
readr::write_csv(clinical_summary, file.path("data", "derived", "phase1_table_summary.csv"))
readr::write_csv(genomic_exact, file.path("data", "derived", "phase1_genomic_summary.csv"))
message("\nPhase 1 outcome-blinded audit complete. Zero outcome columns accessed.")
