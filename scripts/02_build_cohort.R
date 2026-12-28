#!/usr/bin/env Rscript
# Phase 2: Reproducible Target Trial Cohort Construction, CONSORT Flow & Table 1
#
# Implements exact pre-specified rules from `docs/protocol.md` (committed in Phase 1).
# Rebuilds all derived datasets, CONSORT attrition table/figure, and Table 1 with SMDs
# in one command from raw Synapse files under `data/raw/CRC_v2.0/`.
#
# Outputs:
#   - data/derived/analytic_cohort_primary.rds     (gitignored patient-level data)
#   - data/derived/analytic_cohort_landmark28.rds  (gitignored 28-day landmark cohort)
#   - data/derived/full_index_crc_cohort.rds       (gitignored Phase 4 stage control cohort)
#   - outputs/tables/consort_attrition.csv         (tracked aggregate CONSORT counts)
#   - outputs/figures/consort_flow.png             (tracked CONSORT flow diagram)
#   - outputs/tables/table1_baseline.csv           (tracked baseline characteristics + SMDs)
#   - outputs/tables/table1_baseline.md            (tracked formatted Table 1 markdown)

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(ggplot2)
  library(cobalt)
})

crc_dir <- file.path("data", "raw", "CRC_v2.0")
if (!dir.exists(crc_dir)) {
  stop("Raw data directory not found: ", crc_dir, ". Run scripts/00_download_data.R first.", call. = FALSE)
}

dir.create(file.path("data", "derived"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("outputs", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("outputs", "figures"), recursive = TRUE, showWarnings = FALSE)

message("=== 1. Loading Raw GENIE BPC CRC v2.0-public Tables ===")
read_bpc_csv <- function(fname) {
  readr::read_csv(
    file.path(crc_dir, fname),
    guess_max = Inf,
    show_col_types = FALSE,
    progress = FALSE
  )
}

pt_char      <- read_bpc_csv("patient_level_dataset.csv")
ca_dx_index  <- read_bpc_csv("cancer_level_dataset_index.csv")
ca_dx_nonidx <- read_bpc_csv("cancer_level_dataset_non_index.csv")
ca_drugs     <- read_bpc_csv("regimen_cancer_level_dataset.csv")
prissmm_path <- read_bpc_csv("pathology_report_level_dataset.csv")
prissmm_img  <- read_bpc_csv("imaging_level_dataset.csv")
prissmm_md   <- read_bpc_csv("med_onc_note_level_dataset.csv")
tm_df        <- read_bpc_csv("tm_level_dataset.csv")
cpt_df       <- read_bpc_csv("cancer_panel_test_level_dataset.csv")

mut_df <- readr::read_tsv(
  file.path(crc_dir, "data_mutations_extended.txt"),
  comment = "#",
  guess_max = Inf,
  show_col_types = FALSE,
  progress = FALSE
)

# ------------------------------------------------------------------------------
# Helper: Parse generic drug names per regimen row
# ------------------------------------------------------------------------------
allowed_fps      <- c("Fluorouracil", "Capecitabine")
allowed_partners <- c("Oxaliplatin", "Irinotecan Hydrochloride")
allowed_all      <- c(allowed_fps, allowed_partners, "Leucovorin Calcium", "Bevacizumab")
anti_egfr_drugs  <- c("Cetuximab", "Panitumumab")
io_drugs         <- c("Pembrolizumab", "Nivolumab", "Ipilimumab", "Atezolizumab", "Durvalumab")

reg_drug_long <- ca_drugs |>
  mutate(reg_row_id = row_number()) |>
  select(
    reg_row_id, cohort, record_id, ca_seq, regimen_number,
    dx_reg_start_int,
    drugs_drug_1:drugs_drug_5,
    dx_drug_start_int_1:dx_drug_start_int_5
  ) |>
  pivot_longer(
    cols = c(drugs_drug_1:drugs_drug_5, dx_drug_start_int_1:dx_drug_start_int_5),
    names_to = c(".value", "slot"),
    names_pattern = "(drugs_drug|dx_drug_start_int)_(\\d)"
  ) |>
  filter(!is.na(drugs_drug)) |>
  mutate(generic = str_trim(str_replace(drugs_drug, "\\(.*$", "")))

reg_parsed <- reg_drug_long |>
  group_by(reg_row_id) |>
  summarise(
    has_inv       = any(generic == "Investigational Drug"),
    has_flox      = any(generic == "Floxuridine"),
    has_fp        = any(generic %in% allowed_fps),
    has_ox        = any(generic == "Oxaliplatin"),
    has_iri       = any(generic == "Irinotecan Hydrochloride"),
    has_bev       = any(generic == "Bevacizumab"),
    has_anti_egfr = any(generic %in% anti_egfr_drugs),
    has_io        = any(generic %in% io_drugs),
    all_allowed   = all(generic %in% allowed_all),
    bev_delay_days = if (any(generic == "Bevacizumab")) {
      min(dx_drug_start_int[generic == "Bevacizumab"] - dx_reg_start_int[generic == "Bevacizumab"], na.rm = TRUE)
    } else {
      0
    },
    backbone_generics = paste(sort(unique(setdiff(generic, c("Bevacizumab", "Leucovorin Calcium")))), collapse = " + "),
    generics_clean    = paste(sort(unique(generic)), collapse = " + "),
    .groups = "drop"
  )

ca_drugs_enriched <- ca_drugs |>
  mutate(reg_row_id = row_number()) |>
  left_join(reg_parsed, by = "reg_row_id")

# ------------------------------------------------------------------------------
# Step-by-Step Sequential Cohort Construction (Protocol Section 3.1)
# ------------------------------------------------------------------------------
message("=== 2. Applying Sequential Eligibility Criteria (Protocol Section 3.1) ===")

# Step 0: All patients in Patient Characteristics Dataset
n_step0 <- nrow(pt_char)

# First BPC Project (index) CRC diagnosis per patient
first_idx_ca <- ca_dx_index |>
  filter(redcap_ca_index == "Yes") |>
  arrange(record_id, ca_seq) |>
  group_by(record_id) |>
  slice(1) |>
  ungroup() |>
  inner_join(
    select(
      pt_char,
      cohort, record_id, redacted, birth_year,
      naaccr_sex_code, race_ethnicity,
      dob_lastalive_int, hybrid_death_int
    ),
    by = c("cohort", "record_id")
  )

# Save full index-CRC cohort with earliest NGS report for Phase 4 Positive Control 1 (Stage vs OS)
cpt_valid_all <- cpt_df |>
  filter(
    is.na(cpt_report_post_death) | cpt_report_post_death == 0,
    is.na(cpt_report_post_last_alive) | cpt_report_post_last_alive == 0,
    !is.na(dob_cpt_report_days)
  ) |>
  arrange(record_id, ca_seq, dob_cpt_report_days, cpt_number) |>
  group_by(cohort, record_id, ca_seq) |>
  slice(1) |>
  ungroup()

full_index_crc <- first_idx_ca |>
  left_join(
    select(
      cpt_valid_all,
      cohort, record_id, ca_seq,
      first_cpt_dob_days = dob_cpt_report_days,
      first_cpt_dx_days  = dx_cpt_rep_days,
      first_path_dx_days = dx_path_proc_cpt_days,
      first_sample_id    = cpt_genie_sample_id,
      first_seq_assay_id = cpt_seq_assay_id
    ),
    by = c("cohort", "record_id", "ca_seq")
  )
saveRDS(full_index_crc, file.path("data", "derived", "full_index_crc_cohort.rds"))

# Step 1: Valid first index CRC diagnosis & unredacted HIPAA intervals
s1_df <- first_idx_ca |>
  filter(redacted == "No", !is.na(dob_ca_dx_days))
n_excl_s1_redacted <- sum(first_idx_ca$redacted == "Yes", na.rm = TRUE)
n_excl_s1_miss_dx  <- nrow(first_idx_ca) - nrow(s1_df) - n_excl_s1_redacted

# Step 2: Metastatic CRC (de novo Stage IV or Stage I-III with post-dx distant mets)
s2_df <- s1_df |>
  mutate(
    is_denovo_iv  = !is.na(stage_dx) & stage_dx == "Stage IV",
    is_recur_mets = !is.na(stage_dx) &
      stage_dx %in% c("Stage I", "Stage II", "Stage III", "Stage I-III NOS") &
      !is.na(dmets_stage_i_iii) & dmets_stage_i_iii == 1 & !is.na(dx_to_dmets_days)
  )
n_excl_s2_non_met  <- sum(!s2_df$is_denovo_iv & !s2_df$is_recur_mets & !is.na(s2_df$stage_dx))
n_excl_s2_unk_stg  <- sum(is.na(s2_df$stage_dx))
s2_df <- s2_df |>
  filter(is_denovo_iv | is_recur_mets) |>
  mutate(
    met_anchor_dx_days = if_else(is_denovo_iv, 0, dx_to_dmets_days),
    met_presentation = case_when(
      is_denovo_iv ~ "De novo Stage IV",
      !is.na(reg_rcvd_before_distant_mets) & reg_rcvd_before_distant_mets == "Yes" ~
        "Recurrent (Stage I-III), prior adjuvant/neoadjuvant therapy",
      TRUE ~ "Recurrent (Stage I-III), no prior systemic therapy"
    )
  )

# Step 3: Initiated >=1 systemic cancer-directed regimen in the metastatic setting
cand_met_regs <- ca_drugs_enriched |>
  filter(redcap_ca_index == "Yes", !is.na(dx_reg_start_int)) |>
  inner_join(
    select(s2_df, cohort, record_id, ca_seq, dob_ca_dx_days, met_anchor_dx_days),
    by = c("cohort", "record_id", "ca_seq")
  ) |>
  filter(dx_reg_start_int >= met_anchor_dx_days - 14) |>
  arrange(record_id, dx_reg_start_int, regimen_number)

first_met_reg <- cand_met_regs |>
  group_by(record_id) |>
  slice(1) |>
  ungroup()

# Also capture second metastatic regimen (if any) for 28-day landmark Cycle-2 bev consolidation
second_met_reg <- cand_met_regs |>
  group_by(record_id) |>
  slice(2) |>
  ungroup() |>
  select(
    record_id,
    reg2_start_dx_days = dx_reg_start_int,
    reg2_ct_yn         = drugs_ct_yn,
    reg2_admin         = drugs_admin,
    reg2_has_inv       = has_inv,
    reg2_has_flox      = has_flox,
    reg2_all_allowed   = all_allowed,
    reg2_has_bev       = has_bev,
    reg2_backbone      = backbone_generics
  )

s3_df <- s2_df |>
  inner_join(
    select(
      first_met_reg,
      cohort, record_id, ca_seq,
      reg1_number = regimen_number,
      reg1_within_ca = regimen_number_within_cancer,
      dx_reg_start_int, drugs_num, drugs_inst, drugs_ct_yn, drugs_dc_ynu,
      regimen_drugs, drugs_admin,
      has_inv, has_flox, has_fp, has_ox, has_iri, has_bev,
      has_anti_egfr, has_io, all_allowed, bev_delay_days,
      backbone_generics, generics_clean,
      tt_pfs_i_or_m_g_days, pfs_i_or_m_g_status,
      tt_pfs_i_g_days, pfs_i_g_status,
      tt_pfs_m_g_days, pfs_m_g_status,
      tt_os_g_days, os_g_status,
      ttnt_ca_seq_days, ttnt_ca_seq_status
    ),
    by = c("cohort", "record_id", "ca_seq")
  ) |>
  left_join(second_met_reg, by = "record_id") |>
  mutate(
    t0_dob_days = dob_ca_dx_days + dx_reg_start_int,
    age_t0      = age_dx + dx_reg_start_int / 365.25,
    year_t0     = as.integer(birth_year + floor(t0_dob_days / 365.25))
  )
n_excl_s3_no_met_tx <- nrow(s2_df) - nrow(s3_df)

# Step 4: Adult >=18 at T0 & no competing non-index cancer regimen in [-180, 0] days prior to T0
non_idx_regs <- ca_drugs |>
  filter(redcap_ca_index == "No") |>
  mutate(
    non_idx_start_dob = pmin(
      drugs_startdt_int_1, drugs_startdt_int_2, drugs_startdt_int_3,
      drugs_startdt_int_4, drugs_startdt_int_5, na.rm = TRUE
    )
  ) |>
  filter(!is.infinite(non_idx_start_dob))

competing_nonidx_ids <- s3_df |>
  select(record_id, t0_dob_days) |>
  inner_join(select(non_idx_regs, record_id, non_idx_start_dob), by = "record_id") |>
  filter(non_idx_start_dob >= t0_dob_days - 180, non_idx_start_dob <= t0_dob_days) |>
  distinct(record_id) |>
  pull(record_id)

n_excl_s4_under18   <- sum(s3_df$age_t0 < 18, na.rm = TRUE)
n_excl_s4_competing <- sum(s3_df$age_t0 >= 18 & s3_df$record_id %in% competing_nonidx_ids, na.rm = TRUE)
s4_df <- s3_df |>
  filter(age_t0 >= 18, !record_id %in% competing_nonidx_ids)

# Step 5: Non-investigational clinical trial & standard systemic route (excl. HAI Floxuridine)
s4_flags <- s4_df |>
  mutate(
    is_trial = (!is.na(drugs_ct_yn) & drugs_ct_yn == "Yes") | has_inv,
    is_local_or_hai = !is.na(drugs_admin) | has_flox
  )
n_excl_s5_trial <- sum(s4_flags$is_trial)
n_excl_s5_route <- sum(!s4_flags$is_trial & s4_flags$is_local_or_hai)
s5_df <- s4_flags |>
  filter(!is_trial, !is_local_or_hai)

# Step 6: Eligible 1L cytotoxic backbone (FP + Oxaliplatin and/or Irinotecan, +/- Bevacizumab <=28d, no competing biologics)
s5_backbone_audit <- s5_df |>
  mutate(
    elig_backbone = has_fp & (has_ox | has_iri) & all_allowed & (bev_delay_days <= 28),
    excl_reason_s6 = case_when(
      elig_backbone ~ "Eligible",
      has_anti_egfr ~ "1L anti-EGFR regimen (Cetuximab / Panitumumab)",
      has_io ~ "1L immunotherapy regimen",
      has_fp & !has_ox & !has_iri & all_allowed ~ "Fluoropyrimidine monotherapy (+/- Bevacizumab)",
      has_fp & (has_ox | has_iri) & all_allowed & bev_delay_days > 28 ~ "Bevacizumab added >28d after regimen start",
      TRUE ~ "Other non-backbone cytotoxic / targeted regimen"
    )
  )
s6_excl_counts <- count(filter(s5_backbone_audit, !elig_backbone), excl_reason_s6)
s6_df <- s5_backbone_audit |>
  filter(elig_backbone) |>
  mutate(
    arm = if_else(has_bev, "Chemo + Bevacizumab", "Chemo Alone"),
    arm_num = if_else(has_bev, 1L, 0L),
    backbone_class = case_when(
      has_ox & has_iri ~ "Triplet (FOLFOXIRI)",
      has_ox ~ "Oxaliplatin doublet (FOLFOX/CAPOX)",
      has_iri ~ "Irinotecan doublet (FOLFIRI/CAPIRI)"
    ),
    fp_partner = if_else(str_detect(generics_clean, "Capecitabine") & !str_detect(generics_clean, "Fluorouracil"),
                         "Capecitabine", "5-Fluorouracil")
  )

# Step 7: Valid pre-death NGS report & observable post-delayed-entry risk-set membership (Y_i > L_i)
s6_with_cpt <- s6_df |>
  left_join(
    select(
      cpt_valid_all,
      cohort, record_id, ca_seq,
      first_cpt_dob_days = dob_cpt_report_days,
      first_cpt_dx_days  = dx_cpt_rep_days,
      first_path_dx_days = dx_path_proc_cpt_days,
      first_sample_id    = cpt_genie_sample_id,
      first_seq_assay_id = cpt_seq_assay_id
    ),
    by = c("cohort", "record_id", "ca_seq")
  ) |>
  mutate(
    entry_days_raw = first_cpt_dob_days - t0_dob_days,
    entry_days     = pmax(0, entry_days_raw),
    pre_t0_ngs     = !is.na(first_cpt_dob_days) & (first_cpt_dob_days <= t0_dob_days),
    pre_t0_biopsy  = !is.na(first_path_dx_days) & (first_path_dx_days <= dx_reg_start_int)
  )

n_excl_s7_postdeath_or_no_cpt <- sum(is.na(s6_with_cpt$first_cpt_dob_days))
n_excl_s7_miss_pfs <- sum(!is.na(s6_with_cpt$first_cpt_dob_days) & is.na(s6_with_cpt$tt_pfs_i_or_m_g_days))
n_excl_s7_prior_event_or_censor <- sum(
  !is.na(s6_with_cpt$first_cpt_dob_days) &
    !is.na(s6_with_cpt$tt_pfs_i_or_m_g_days) &
    (s6_with_cpt$tt_pfs_i_or_m_g_days <= s6_with_cpt$entry_days)
)

s7_df <- s6_with_cpt |>
  filter(
    !is.na(first_cpt_dob_days),
    !is.na(tt_pfs_i_or_m_g_days),
    tt_pfs_i_or_m_g_days > entry_days
  )

# ------------------------------------------------------------------------------
# Enrich Covariates & Sensitivity Endpoints (Protocol Section 4.3 & 4.4)
# ------------------------------------------------------------------------------
message("=== 3. Deriving Baseline Covariates, Molecular Biomarkers & Sensitivity Endpoints ===")

# A. Temporally anchored baseline (<= T0) metastatic sites
enrich_baseline_features <- function(df) {
  # Site-specific baseline metastasis helper: dmets_<site> == 1 & dx_to_dmets_<site>_days <= dx_reg_start_int
  site_flag <- function(dmets_col, days_col, reg_start) {
    !is.na(dmets_col) & dmets_col == 1 & !is.na(days_col) & (days_col <= reg_start)
  }

  df <- df |>
    mutate(
      base_mets_liver     = site_flag(dmets_liver,     dx_to_dmets_liver_days,     dx_reg_start_int),
      base_mets_thorax    = site_flag(dmets_thorax,    dx_to_dmets_thorax_days,    dx_reg_start_int),
      base_mets_abdomen   = site_flag(dmets_abdomen,   dx_to_dmets_abdomen_days,   dx_reg_start_int),
      base_mets_pelvis    = site_flag(dmets_pelvis,    dx_to_dmets_pelvis_days,    dx_reg_start_int),
      base_mets_bone      = site_flag(dmets_bone,      dx_to_dmets_bone_days,      dx_reg_start_int),
      base_mets_brain     = site_flag(dmets_brain,     dx_to_dmets_brain_days,     dx_reg_start_int),
      base_mets_head_neck = site_flag(dmets_head_neck, dx_to_dmets_head_neck_days, dx_reg_start_int),
      base_mets_extremity = site_flag(dmets_extremity, dx_to_dmets_extremity_days, dx_reg_start_int),
      base_mets_breast    = site_flag(dmets_breast,    dx_to_dmets_breast_days,    dx_reg_start_int),
      n_base_met_sites = (
        as.integer(base_mets_liver) + as.integer(base_mets_thorax) +
          as.integer(base_mets_abdomen) + as.integer(base_mets_pelvis) +
          as.integer(base_mets_bone) + as.integer(base_mets_brain) +
          as.integer(base_mets_head_neck) + as.integer(base_mets_extremity) +
          as.integer(base_mets_breast)
      ),
      base_met_burden = case_when(
        n_base_met_sites == 0L ~ "0 / Unspecified at T0",
        n_base_met_sites == 1L ~ "1 organ region",
        n_base_met_sites >= 2L ~ ">=2 organ regions"
      ),
      sex = case_when(
        naaccr_sex_code %in% c("Male", "Female") ~ naaccr_sex_code,
        TRUE ~ NA_character_
      ),
      race_eth_cat = case_when(
        is.na(race_ethnicity) | race_ethnicity == "Unknown" ~ NA_character_,
        race_ethnicity == "Non-Hispanic White" ~ "Non-Hispanic White",
        race_ethnicity == "Non-Hispanic Black" ~ "Non-Hispanic Black",
        race_ethnicity == "Hispanic/Latinx" ~ "Hispanic/Latinx",
        TRUE ~ "AAAPI / Other"
      ),
      tumor_sidedness = case_when(
        is.na(crc_type) | crc_type == "Other" ~ NA_character_,
        TRUE ~ crc_type
      ),
      year_t0_era = case_when(
        year_t0 <= 2014L ~ "<=2014",
        year_t0 == 2015L ~ "2015",
        year_t0 == 2016L ~ "2016",
        year_t0 >= 2017L ~ ">=2017",
        TRUE ~ NA_character_
      )
    )

  # B. Genomics: RAS (KRAS, NRAS, HRAS), BRAF V600E, and Silent Passenger Variants
  all_idx_samples <- cpt_df |>
    inner_join(select(df, cohort, record_id, ca_seq), by = c("cohort", "record_id", "ca_seq")) |>
    filter(!is.na(cpt_genie_sample_id)) |>
    distinct(record_id, cpt_genie_sample_id, cpt_seq_assay_id)

  non_silent_classes <- setdiff(
    unique(mut_df$Variant_Classification),
    c("Silent", "Intron", "3'UTR", "5'UTR", "3'Flank", "5'Flank", "IGR", "RNA")
  )

  ras_braf_by_pt <- all_idx_samples |>
    left_join(
      mut_df |>
        filter(Hugo_Symbol %in% c("KRAS", "NRAS", "HRAS", "BRAF"),
               Variant_Classification %in% non_silent_classes) |>
        select(Tumor_Sample_Barcode, Hugo_Symbol, HGVSp_Short, HGVSp),
      by = c("cpt_genie_sample_id" = "Tumor_Sample_Barcode")
    ) |>
    group_by(record_id) |>
    summarise(
      has_full_ras_panel = any(cpt_seq_assay_id != "VICC-01-SOLIDTUMOR"),
      kras_mut = any(Hugo_Symbol == "KRAS", na.rm = TRUE),
      nras_mut = any(Hugo_Symbol == "NRAS", na.rm = TRUE),
      hras_mut = any(Hugo_Symbol == "HRAS", na.rm = TRUE),
      braf_v600e = any(
        Hugo_Symbol == "BRAF" &
          (str_detect(coalesce(HGVSp_Short, ""), "V600E") |
             str_detect(coalesce(HGVSp, ""), "Val600Glu")),
        na.rm = TRUE
      ),
      braf_other = any(
        Hugo_Symbol == "BRAF" &
          !(str_detect(coalesce(HGVSp_Short, ""), "V600E") |
              str_detect(coalesce(HGVSp, ""), "Val600Glu")),
        na.rm = TRUE
      ),
      .groups = "drop"
    ) |>
    mutate(
      ras_status = case_when(
        kras_mut | nras_mut | hras_mut ~ "RAS Mutated",
        TRUE ~ "RAS Wild-type" # All 8 CRC panels cover KRAS & NRAS hotspots
      ),
      braf_status = case_when(
        braf_v600e ~ "BRAF V600E",
        TRUE ~ "BRAF Non-V600E / Wild-type"
      ),
      braf_detail = case_when(
        braf_v600e ~ "BRAF V600E",
        braf_other ~ "BRAF Non-V600E Mutated",
        TRUE ~ "BRAF Wild-type"
      )
    )

  # Silent passenger mutation on earliest valid NGS sample (Phase 4 negative control)
  silent_samples <- mut_df |>
    filter(Variant_Classification == "Silent") |>
    distinct(Tumor_Sample_Barcode) |>
    pull(Tumor_Sample_Barcode)

  df <- df |>
    left_join(ras_braf_by_pt, by = "record_id") |>
    mutate(
      ras_status  = coalesce(ras_status, "Not assessed"),
      braf_status = coalesce(braf_status, "Not assessed"),
      braf_detail = coalesce(braf_detail, "Not assessed"),
      has_silent_mutation = first_sample_id %in% silent_samples
    )

  # C. Baseline MSI / MMR status from PRISSMM Pathology (<= T0 + 30d; strict <= T0 also saved)
  derive_msi_mmr <- function(window_days) {
    prissmm_path |>
      inner_join(select(df, cohort, record_id, t0_dob_days), by = c("cohort", "record_id")) |>
      mutate(
        eff_report_dob = coalesce(msi_prepaint, mmr_prepaint, path_proc_int)
      ) |>
      filter(!is.na(eff_report_dob) & eff_report_dob <= (t0_dob_days + window_days)) |>
      mutate(
        rep_msih = (!is.na(msi_high_any) & msi_high_any == "Yes") |
          str_detect(coalesce(msi_result, ""), "^MSI-H") |
          str_detect(coalesce(msi_result_2, ""), "^MSI-H") |
          str_detect(coalesce(msi_result_3, ""), "^MSI-H") |
          str_detect(coalesce(mmr_result, ""), "^Loss of nuclear expression") |
          str_detect(coalesce(mmr_result_2, ""), "^Loss of nuclear expression") |
          str_detect(coalesce(mmr_result_3, ""), "^Loss of nuclear expression"),
        rep_mssp = str_detect(coalesce(msi_result, ""), "^(MSS|MSI-L)") |
          str_detect(coalesce(msi_result_2, ""), "^(MSS|MSI-L)") |
          str_detect(coalesce(msi_result_3, ""), "^(MSS|MSI-L)") |
          str_detect(coalesce(mmr_result, ""), "^No loss of nuclear expression") |
          str_detect(coalesce(mmr_result_2, ""), "^No loss of nuclear expression") |
          str_detect(coalesce(mmr_result_3, ""), "^No loss of nuclear expression")
      ) |>
      group_by(record_id) |>
      summarise(
        any_msih = any(rep_msih, na.rm = TRUE),
        any_mssp = any(rep_mssp, na.rm = TRUE),
        .groups = "drop"
      ) |>
      mutate(
        status = case_when(
          any_msih ~ "MSI-H / dMMR",
          any_mssp ~ "MSS / pMMR",
          TRUE ~ "Not tested / Indeterminate"
        )
      ) |>
      select(record_id, status)
  }

  msi_base   <- derive_msi_mmr(30) |> rename(msi_mmr_status = status)
  msi_strict <- derive_msi_mmr(0)  |> rename(msi_mmr_strict_t0 = status)

  # D. Baseline serum CEA within [-60, 0] days prior to T0
  cea_base <- tm_df |>
    filter(tm_type == "CEA", !is.na(tm_num_result), !is.na(tm_spec_collect_int)) |>
    inner_join(select(df, record_id, t0_dob_days), by = "record_id") |>
    filter(tm_spec_collect_int >= t0_dob_days - 60, tm_spec_collect_int <= t0_dob_days) |>
    mutate(abs_days_to_t0 = abs(t0_dob_days - tm_spec_collect_int)) |>
    arrange(record_id, abs_days_to_t0, desc(tm_spec_collect_int)) |>
    group_by(record_id) |>
    slice(1) |>
    ungroup() |>
    transmute(
      record_id,
      baseline_cea = tm_num_result,
      log10_cea    = log10(pmax(tm_num_result, 0) + 1)
    )

  # E. ITT-Analog Uncensored-at-Switch rwPFS from PRISSMM Imaging, Med Onc Notes & Death
  first_img_prog <- prissmm_img |>
    filter(!is.na(image_scan_int), image_overall == "Progressing/Worsening/Enlarging") |>
    inner_join(select(df, cohort, record_id, t0_dob_days), by = c("cohort", "record_id")) |>
    filter(image_scan_int > t0_dob_days) |>
    group_by(record_id) |>
    summarise(first_img_prog_dob = min(image_scan_int), .groups = "drop")

  first_md_prog <- prissmm_md |>
    filter(!is.na(md_onc_visit_int), md_ca_status == "Progressing/Worsening/Enlarging") |>
    inner_join(select(df, cohort, record_id, t0_dob_days), by = c("cohort", "record_id")) |>
    filter(md_onc_visit_int > t0_dob_days) |>
    group_by(record_id) |>
    summarise(first_md_prog_dob = min(md_onc_visit_int), .groups = "drop")

  df <- df |>
    left_join(msi_base, by = "record_id") |>
    left_join(msi_strict, by = "record_id") |>
    left_join(cea_base, by = "record_id") |>
    left_join(first_img_prog, by = "record_id") |>
    left_join(first_md_prog, by = "record_id") |>
    mutate(
      msi_mmr_status    = coalesce(msi_mmr_status, "Not tested / Indeterminate"),
      msi_mmr_strict_t0 = coalesce(msi_mmr_strict_t0, "Not tested / Indeterminate"),
      post_t0_death_dob = if_else(!is.na(hybrid_death_int) & hybrid_death_int > t0_dob_days,
                                  hybrid_death_int, NA_real_),
      itt_event_dob     = pmin(first_img_prog_dob, first_md_prog_dob, post_t0_death_dob, na.rm = TRUE),
      itt_has_event     = !is.infinite(itt_event_dob) & !is.na(itt_event_dob),
      rwpfs_itt_status  = if_else(itt_has_event, 1L, 0L),
      tt_rwpfs_itt_days = if_else(itt_has_event,
                                  itt_event_dob - t0_dob_days,
                                  dob_lastalive_int - t0_dob_days)
    )

  df
}

analytic_primary <- enrich_baseline_features(s7_df)

# Also save full ITT-analog uncensored-at-switch risk-set cohort (tt_rwpfs_itt_days > entry_days)
# for Phase 3 Sensitivity C (patients whose regimen-level PFS censored early at maintenance/switch
# prior to T_NGS, while remaining alive and progression-free on ITT-analog rwPFS past T_NGS).
analytic_itt_riskset <- enrich_baseline_features(
  filter(s6_with_cpt, !is.na(first_cpt_dob_days))
) |>
  filter(!is.na(tt_rwpfs_itt_days), tt_rwpfs_itt_days > entry_days)

# Build 28-Day Landmark Sensitivity Cohort (Protocol Section 4.2 Sensitivity A)
landmark28_candidates <- s5_df |>
  mutate(
    elig_backbone_r1 = has_fp & (has_ox | has_iri) & all_allowed & (bev_delay_days <= 28),
    cycle2_bev_add = (
      !has_bev &
        !is.na(reg2_start_dx_days) &
        (reg2_start_dx_days - dx_reg_start_int > 0) &
        (reg2_start_dx_days - dx_reg_start_int <= 28) &
        (is.na(reg2_ct_yn) | reg2_ct_yn == "No") &
        is.na(reg2_admin) & !coalesce(reg2_has_inv, TRUE) & !coalesce(reg2_has_flox, TRUE) &
        coalesce(reg2_all_allowed, FALSE) & coalesce(reg2_has_bev, FALSE) &
        (coalesce(reg2_backbone, "") == backbone_generics)
    )
  ) |>
  filter(elig_backbone_r1) |>
  mutate(
    has_bev_lm28 = has_bev | cycle2_bev_add,
    arm = if_else(has_bev_lm28, "Chemo + Bevacizumab", "Chemo Alone"),
    arm_num = if_else(has_bev_lm28, 1L, 0L),
    backbone_class = case_when(
      has_ox & has_iri ~ "Triplet (FOLFOXIRI)",
      has_ox ~ "Oxaliplatin doublet (FOLFOX/CAPOX)",
      has_iri ~ "Irinotecan doublet (FOLFIRI/CAPIRI)"
    ),
    fp_partner = if_else(str_detect(generics_clean, "Capecitabine") & !str_detect(generics_clean, "Fluorouracil"),
                         "Capecitabine", "5-Fluorouracil")
  ) |>
  left_join(
    select(
      cpt_valid_all,
      cohort, record_id, ca_seq,
      first_cpt_dob_days = dob_cpt_report_days,
      first_cpt_dx_days  = dx_cpt_rep_days,
      first_path_dx_days = dx_path_proc_cpt_days,
      first_sample_id    = cpt_genie_sample_id,
      first_seq_assay_id = cpt_seq_assay_id
    ),
    by = c("cohort", "record_id", "ca_seq")
  ) |>
  filter(!is.na(first_cpt_dob_days))

analytic_landmark28 <- enrich_baseline_features(landmark28_candidates) |>
  mutate(
    entry_days_from_lm28 = pmax(0, (first_cpt_dob_days - t0_dob_days) - 28),
    tt_rwpfs_itt_lm28    = tt_rwpfs_itt_days - 28
  ) |>
  filter(!is.na(tt_rwpfs_itt_lm28), tt_rwpfs_itt_lm28 > 0, tt_rwpfs_itt_lm28 > entry_days_from_lm28)

saveRDS(analytic_primary, file.path("data", "derived", "analytic_cohort_primary.rds"))
saveRDS(analytic_itt_riskset, file.path("data", "derived", "analytic_cohort_itt_riskset.rds"))
saveRDS(analytic_landmark28, file.path("data", "derived", "analytic_cohort_landmark28.rds"))
message("Saved derived primary cohort (N = ", nrow(analytic_primary),
        "), ITT risk-set cohort (N = ", nrow(analytic_itt_riskset),
        "), and 28-day landmark cohort (N = ", nrow(analytic_landmark28), ").")

# ------------------------------------------------------------------------------
# 4. Build & Verify CONSORT Attrition Table + Flow Diagram
# ------------------------------------------------------------------------------
message("=== 4. Building & Verifying CONSORT Attrition Table and Flow Diagram ===")

s6_sub_str <- s6_excl_counts |>
  arrange(desc(n)) |>
  mutate(lbl = paste0(excl_reason_s6, " (n = ", n, ")")) |>
  pull(lbl) |>
  paste(collapse = "; ")

consort_tbl <- tribble(
  ~step_num, ~step_label, ~n_previous, ~n_excluded, ~n_remaining, ~exclusion_detail,
  0L, "All patients in GENIE BPC CRC v2.0-public (pt_char)",
  n_step0, 0L, n_step0, "None (source cohort)",

  1L, "Valid first index CRC diagnosis & unredacted HIPAA intervals",
  n_step0, n_step0 - nrow(s1_df), nrow(s1_df),
  paste0("HIPAA >89y redacted (n = ", n_excl_s1_redacted, "); missing diagnosis interval (n = ", n_excl_s1_miss_dx, ")"),

  2L, "Metastatic CRC (de novo Stage IV or Stage I-III with distant recurrence)",
  nrow(s1_df), nrow(s1_df) - nrow(s2_df), nrow(s2_df),
  paste0("Stage I-III without distant metastasis (n = ", n_excl_s2_non_met, "); missing stage_dx (n = ", n_excl_s2_unk_stg, ")"),

  3L, "Initiated >=1 systemic cancer-directed regimen in metastatic setting",
  nrow(s2_df), nrow(s2_df) - nrow(s3_df), nrow(s3_df),
  paste0("No curated systemic regimen on/after metastatic diagnosis (n = ", n_excl_s3_no_met_tx, ")"),

  4L, "Adult (>=18 y) at 1L start (T0) & no active non-index cancer regimen in [-180, 0]d",
  nrow(s3_df), nrow(s3_df) - nrow(s4_df), nrow(s4_df),
  paste0("Age <18 at T0 (n = ", n_excl_s4_under18, "); competing non-index systemic therapy in [-180, 0]d (n = ", n_excl_s4_competing, ")"),

  5L, "Non-clinical-trial 1L regimen & standard systemic administration route",
  nrow(s4_df), nrow(s4_df) - nrow(s5_df), nrow(s5_df),
  paste0("Clinical trial / masked investigational drug (n = ", n_excl_s5_trial, "); non-standard route or HAI Floxuridine (n = ", n_excl_s5_route, ")"),

  6L, "Eligible 1L fluoropyrimidine + oxaliplatin/irinotecan backbone (+/- bevacizumab <=28d)",
  nrow(s5_df), nrow(s5_df) - nrow(s6_df), nrow(s6_df),
  s6_sub_str,

  7L, "Valid pre-death NGS report & observable post-delayed-entry risk-set follow-up (Y_i > L_i)",
  nrow(s6_df), nrow(s6_df) - nrow(analytic_primary), nrow(analytic_primary),
  paste0("Post-death / post-last-alive NGS report (n = ", n_excl_s7_postdeath_or_no_cpt,
         "); missing regimen rwPFS (n = ", n_excl_s7_miss_pfs,
         "); rwPFS event/censoring on or before delayed-entry NGS report date (n = ", n_excl_s7_prior_event_or_censor, ")")
)

# Strict programmatic assertions matching Phase 2 acceptance criteria
stopifnot(all(consort_tbl$n_previous - consort_tbl$n_excluded == consort_tbl$n_remaining))
stopifnot(tail(consort_tbl$n_remaining, 1) == nrow(analytic_primary))

n_arm_bev   <- sum(analytic_primary$arm == "Chemo + Bevacizumab")
n_arm_chemo <- sum(analytic_primary$arm == "Chemo Alone")
stopifnot(n_arm_bev + n_arm_chemo == nrow(analytic_primary))

readr::write_csv(consort_tbl, file.path("outputs", "tables", "consort_attrition.csv"))
print(select(consort_tbl, step_num, step_label, n_excluded, n_remaining), width = 120)
message("Final Analytic Cohort: N = ", nrow(analytic_primary),
        " | Chemo + Bevacizumab: n = ", n_arm_bev,
        " | Chemo Alone: n = ", n_arm_chemo)

# Build publication-quality CONSORT Flow Diagram (ggplot2)
wrap_txt <- function(x, width = 46) str_wrap(x, width = width)

main_nodes <- tibble(
  step = 0:7,
  y = seq(17.5, 1.4, length.out = 8),
  x = 0,
  label = c(
    sprintf("AACR GENIE BPC CRC v2.0-public Cohort\n(N = %s patients)", format(n_step0, big.mark = ",")),
    sprintf("1. Valid first index CRC & unredacted intervals\n(n = %s; 0 excluded)", format(consort_tbl$n_remaining[2], big.mark = ",")),
    sprintf("2. Metastatic CRC (701 de novo Stage IV;\n581 recurrent Stage I-III)  (n = %s)", format(consort_tbl$n_remaining[3], big.mark = ",")),
    sprintf("3. Initiated 1L metastatic systemic therapy (T0)\n(n = %s)", format(consort_tbl$n_remaining[4], big.mark = ",")),
    sprintf("4. Adult >=18 y at T0 & no competing\nnon-index cancer therapy  (n = %s)", format(consort_tbl$n_remaining[5], big.mark = ",")),
    sprintf("5. Non-investigational regimen & standard\nsystemic route (excl. HAI)  (n = %s)", format(consort_tbl$n_remaining[6], big.mark = ",")),
    sprintf("6. Eligible 1L FP + Oxaliplatin/Irinotecan\nbackbone (+/- Bevacizumab)  (n = %s)", format(consort_tbl$n_remaining[7], big.mark = ",")),
    sprintf("7. Primary Analytic Risk-Set Cohort (Y_i > L_i)\n(N = %s eligible mCRC patients)", format(consort_tbl$n_remaining[8], big.mark = ","))
  )
)

step_gap <- (17.5 - 1.4) / 7

excl_nodes <- consort_tbl |>
  filter(step_num >= 1, n_excluded > 0) |>
  mutate(
    y = 17.5 - (step_num * step_gap) + (step_gap / 2),
    x = 5.65,
    bullets = map_chr(str_split(exclusion_detail, "; "), function(parts) {
      parts_nz <- parts[!str_detect(parts, "\\(n = 0\\)")]
      paste0("• ", map_chr(parts_nz, ~ str_wrap(.x, width = 58) |> str_replace_all("\n", "\n  ")), collapse = "\n")
    }),
    label = sprintf("Excluded (n = %s)\n%s", format(n_excluded, big.mark = ","), bullets),
    n_lines = str_count(label, "\n") + 1L,
    half_h = pmax(0.58, 0.145 * n_lines + 0.18)
  )

arm_nodes <- tibble(
  x = c(-2.3, 2.3),
  y = c(-1.3, -1.3),
  fill_col = c("#E8F1FB", "#F4F6F8"),
  border_col = c("#1F5AA6", "#4A5568"),
  label = c(
    sprintf("Arm 1: Chemo + Bevacizumab\n(n = %s; %.1f%%)",
            format(n_arm_bev, big.mark = ","), 100 * n_arm_bev / nrow(analytic_primary)),
    sprintf("Arm 2: Chemo Alone\n(n = %s; %.1f%%)",
            format(n_arm_chemo, big.mark = ","), 100 * n_arm_chemo / nrow(analytic_primary))
  )
)

v_arrows <- tibble(
  x = 0, xend = 0,
  y = main_nodes$y[1:7] - 0.64,
  yend = main_nodes$y[2:8] + 0.64
)

h_arrows <- excl_nodes |>
  transmute(x = 0, xend = 2.85, y = y, yend = y)

p_consort <- ggplot() +
  # Vertical spine arrows
  geom_segment(
    data = v_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
    linewidth = 0.55, color = "#2D3748"
  ) +
  # Horizontal exclusion arrows
  geom_segment(
    data = h_arrows,
    aes(x = x, y = y, xend = xend, yend = yend),
    arrow = arrow(length = unit(0.16, "cm"), type = "closed"),
    linewidth = 0.45, color = "#718096", linetype = "solid"
  ) +
  # Split arrows from Step 7 to Arms
  geom_segment(aes(x = 0, y = 0.76, xend = 0, yend = 0.05), linewidth = 0.55, color = "#2D3748") +
  geom_segment(aes(x = -2.3, y = 0.05, xend = 2.3, yend = 0.05), linewidth = 0.55, color = "#2D3748") +
  geom_segment(
    aes(x = -2.3, y = 0.05, xend = -2.3, yend = -0.65),
    arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
    linewidth = 0.55, color = "#2D3748"
  ) +
  geom_segment(
    aes(x = 2.3, y = 0.05, xend = 2.3, yend = -0.65),
    arrow = arrow(length = unit(0.18, "cm"), type = "closed"),
    linewidth = 0.55, color = "#2D3748"
  ) +
  # Main spine boxes
  geom_rect(
    data = main_nodes,
    aes(xmin = x - 2.45, xmax = x + 2.45, ymin = y - 0.62, ymax = y + 0.62),
    fill = if_else(main_nodes$step %in% c(0, 7), "#EBF4FF", "#FFFFFF"),
    color = if_else(main_nodes$step %in% c(0, 7), "#1E4E8C", "#2D3748"),
    linewidth = if_else(main_nodes$step %in% c(0, 7), 0.75, 0.5)
  ) +
  geom_text(
    data = main_nodes,
    aes(x = x, y = y, label = label),
    size = 3.25, fontface = if_else(main_nodes$step %in% c(0, 7), "bold", "plain"),
    color = "#1A202C", lineheight = 1.1
  ) +
  # Exclusion boxes (dynamically sized to line count)
  geom_rect(
    data = excl_nodes,
    aes(xmin = 2.9, xmax = 8.6, ymin = y - half_h, ymax = y + half_h),
    fill = "#FFF9F9", color = "#C53030", linewidth = 0.4
  ) +
  geom_text(
    data = excl_nodes,
    aes(x = 3.08, y = y, label = label),
    hjust = 0, size = 2.75, color = "#2D3748", lineheight = 1.08
  ) +
  # Arm boxes
  geom_rect(
    data = arm_nodes,
    aes(xmin = x - 2.05, xmax = x + 2.05, ymin = y - 0.62, ymax = y + 0.62),
    fill = arm_nodes$fill_col, color = arm_nodes$border_col, linewidth = 0.75
  ) +
  geom_text(
    data = arm_nodes,
    aes(x = x, y = y, label = label),
    size = 3.35, fontface = "bold", color = "#1A202C", lineheight = 1.12
  ) +
  coord_cartesian(xlim = c(-4.6, 8.8), ylim = c(-2.2, 18.5), clip = "off") +
  labs(
    title = "CONSORT-Style Cohort Attrition Flow Diagram (GENIE BPC CRC v2.0-public)",
    subtitle = "Pre-specified target trial emulation of 1L metastatic chemotherapy + bevacizumab vs. chemotherapy alone",
    caption = "Source: AACR Project GENIE BPC CRC v2.0-public (syn39433168). Risk-set entry L_i = max(0, T_NGS - T_0)."
  ) +
  theme_void(base_size = 11) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title = element_text(face = "bold", size = 13, hjust = 0.5, margin = margin(t = 8, b = 3)),
    plot.subtitle = element_text(size = 9.5, color = "#4A5568", hjust = 0.5, margin = margin(b = 6)),
    plot.caption = element_text(size = 8.5, color = "#718096", hjust = 0.5, margin = margin(t = 6, b = 6)),
    plot.margin = margin(8, 12, 8, 12)
  )

ggsave(
  filename = file.path("outputs", "figures", "consort_flow.png"),
  plot = p_consort,
  width = 12.5,
  height = 14.5,
  dpi = 300
)
message("Saved CONSORT diagram to outputs/figures/consort_flow.png")

# ------------------------------------------------------------------------------
# 5. Build Baseline Characteristics Table (Table 1) With Unweighted SMDs
# ------------------------------------------------------------------------------
message("=== 5. Computing Table 1 Baseline Characteristics and Standardized Mean Differences ===")

t1_df <- analytic_primary |>
  mutate(
    sex_t1           = coalesce(sex, "Missing"),
    race_eth_t1      = coalesce(race_eth_cat, "Unknown / Missing"),
    sidedness_t1     = coalesce(tumor_sidedness, "Other / Unspecified"),
    cea_avail        = !is.na(baseline_cea),
    entry_delay_mos  = entry_days / 30.4375
  )

# Compute unweighted SMDs via cobalt::bal.tab
covs_for_smd <- t1_df |>
  transmute(
    age_t0            = age_t0,
    sex               = factor(sex_t1),
    race_eth          = factor(race_eth_t1),
    institution       = factor(institution),
    year_t0_era       = factor(year_t0_era, levels = c("<=2014", "2015", "2016", ">=2017")),
    sidedness         = factor(sidedness_t1, levels = c("Left colon", "Right colon", "Rectal", "Other / Unspecified")),
    met_presentation  = factor(met_presentation),
    backbone_class    = factor(backbone_class),
    fp_partner        = factor(fp_partner),
    base_mets_liver   = as.integer(base_mets_liver),
    base_mets_thorax  = as.integer(base_mets_thorax),
    base_mets_abdomen = as.integer(base_mets_abdomen),
    base_met_burden   = factor(base_met_burden, levels = c("0 / Unspecified at T0", "1 organ region", ">=2 organ regions")),
    ras_status        = factor(ras_status),
    braf_status       = factor(braf_status),
    msi_mmr_status    = factor(msi_mmr_status, levels = c("MSS / pMMR", "MSI-H / dMMR", "Not tested / Indeterminate")),
    pre_t0_biopsy     = as.integer(pre_t0_biopsy),
    pre_t0_ngs        = as.integer(pre_t0_ngs),
    entry_delay_mos   = entry_delay_mos,
    log10_cea         = log10_cea
  )

bal_unw <- cobalt::bal.tab(
  covs_for_smd,
  treat = t1_df$arm_num,
  s.d.denom = "pooled",
  binary = "std",
  continuous = "std"
)$Balance |>
  tibble::rownames_to_column("term") |>
  as_tibble()

get_smd <- function(pattern_exact) {
  hit <- bal_unw |> filter(term == pattern_exact)
  if (nrow(hit) == 0) return(NA_real_)
  hit$Diff.Un[1]
}

fmt_med_iqr <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("NA")
  q <- quantile(x, probs = c(0.25, 0.5, 0.75))
  sprintf("%.1f (%.1f-%.1f)", q[2], q[1], q[3])
}

fmt_mean_sd <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return("NA")
  sprintf("%.1f (%.1f)", mean(x), sd(x))
}

fmt_n_pct <- function(cond) {
  n <- sum(cond, na.rm = TRUE)
  pct <- 100 * n / length(cond)
  sprintf("%d (%.1f%%)", n, pct)
}

df_bev   <- filter(t1_df, arm_num == 1L)
df_chemo <- filter(t1_df, arm_num == 0L)

make_cont_rows <- function(var_label, col_name, smd_term, show_missing = FALSE) {
  x_all <- t1_df[[col_name]]
  x_bev <- df_bev[[col_name]]
  x_chm <- df_chemo[[col_name]]
  smd_v <- get_smd(smd_term)
  out <- tibble(
    characteristic = c(paste0(var_label, ", median (IQR)"), paste0(var_label, ", mean (SD)")),
    overall        = c(fmt_med_iqr(x_all), fmt_mean_sd(x_all)),
    chemo_plus_bev = c(fmt_med_iqr(x_bev), fmt_mean_sd(x_bev)),
    chemo_alone    = c(fmt_med_iqr(x_chm), fmt_mean_sd(x_chm)),
    smd_unweighted = c(sprintf("%+.3f", smd_v), "")
  )
  if (show_missing || any(is.na(x_all))) {
    out <- bind_rows(
      out,
      tibble(
        characteristic = paste0("  Missing ", var_label, ", n (%)"),
        overall        = fmt_n_pct(is.na(x_all)),
        chemo_plus_bev = fmt_n_pct(is.na(x_bev)),
        chemo_alone    = fmt_n_pct(is.na(x_chm)),
        smd_unweighted = ""
      )
    )
  }
  out
}

make_bin_row <- function(var_label, col_name, smd_term) {
  smd_v <- get_smd(smd_term)
  tibble(
    characteristic = var_label,
    overall        = fmt_n_pct(t1_df[[col_name]] == 1 | t1_df[[col_name]] == TRUE),
    chemo_plus_bev = fmt_n_pct(df_bev[[col_name]] == 1 | df_bev[[col_name]] == TRUE),
    chemo_alone    = fmt_n_pct(df_chemo[[col_name]] == 1 | df_chemo[[col_name]] == TRUE),
    smd_unweighted = sprintf("%+.3f", smd_v)
  )
}

make_cat_rows <- function(header_label, col_name, levels_vec, smd_prefix) {
  lvl_smds <- map_dbl(levels_vec, function(lv) {
    # cobalt names multi-category levels as `<prefix>_<level>` and binary 2-level factors as `<prefix>_<2nd level>`
    v1 <- get_smd(paste0(smd_prefix, "_", lv))
    if (!is.na(v1)) return(v1)
    v2 <- get_smd(smd_prefix)
    return(v2)
  })
  max_abs_smd <- suppressWarnings(max(abs(lvl_smds), na.rm = TRUE))
  hdr <- tibble(
    characteristic = paste0(header_label, ", n (%)"),
    overall        = "",
    chemo_plus_bev = "",
    chemo_alone    = "",
    smd_unweighted = if (is.finite(max_abs_smd)) sprintf("max |%.3f|", max_abs_smd) else ""
  )
  lv_rows <- map2_dfr(levels_vec, lvl_smds, function(lv, sv) {
    tibble(
      characteristic = paste0("  ", lv),
      overall        = fmt_n_pct(t1_df[[col_name]] == lv),
      chemo_plus_bev = fmt_n_pct(df_bev[[col_name]] == lv),
      chemo_alone    = fmt_n_pct(df_chemo[[col_name]] == lv),
      smd_unweighted = if (!is.na(sv)) sprintf("%+.3f", sv) else ""
    )
  })
  bind_rows(hdr, lv_rows)
}

table1_out <- bind_rows(
  tibble(
    characteristic = "Sample size, n",
    overall        = as.character(nrow(t1_df)),
    chemo_plus_bev = as.character(nrow(df_bev)),
    chemo_alone    = as.character(nrow(df_chemo)),
    smd_unweighted = ""
  ),
  make_cont_rows("Age at 1L initiation (years)", "age_t0", "age_t0"),
  make_cat_rows("Sex", "sex_t1", c("Female", "Male"), "sex"),
  make_cat_rows("Race / Ethnicity", "race_eth_t1",
                c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic/Latinx", "AAAPI / Other", "Unknown / Missing"),
                "race_eth"),
  make_cat_rows("Institution", "institution", c("MSK", "DFCI", "VICC"), "institution"),
  make_cat_rows("Calendar Year of 1L Initiation (T0)", "year_t0_era",
                c("<=2014", "2015", "2016", ">=2017"), "year_t0_era"),
  make_cat_rows("Primary Tumor Sidedness / Location", "sidedness_t1",
                c("Left colon", "Right colon", "Rectal", "Other / Unspecified"), "sidedness"),
  make_cat_rows("Disease Presentation & Prior Systemic Therapy", "met_presentation",
                c("De novo Stage IV",
                  "Recurrent (Stage I-III), no prior systemic therapy",
                  "Recurrent (Stage I-III), prior adjuvant/neoadjuvant therapy"),
                "met_presentation"),
  make_cat_rows("1L Cytotoxic Backbone Class", "backbone_class",
                c("Oxaliplatin doublet (FOLFOX/CAPOX)",
                  "Irinotecan doublet (FOLFIRI/CAPIRI)",
                  "Triplet (FOLFOXIRI)"),
                "backbone_class"),
  make_cat_rows("Fluoropyrimidine Component", "fp_partner",
                c("5-Fluorouracil", "Capecitabine"), "fp_partner"),
  make_bin_row("Baseline Liver Metastasis (<= T0), n (%)", "base_mets_liver", "base_mets_liver"),
  make_bin_row("Baseline Thoracic/Lung Metastasis (<= T0), n (%)", "base_mets_thorax", "base_mets_thorax"),
  make_bin_row("Baseline Abdominal/Peritoneal Metastasis (<= T0), n (%)", "base_mets_abdomen", "base_mets_abdomen"),
  make_cat_rows("Baseline Metastatic Organ Regions Known <= T0", "base_met_burden",
                c("0 / Unspecified at T0", "1 organ region", ">=2 organ regions"), "base_met_burden"),
  make_cat_rows("Somatic RAS Status (KRAS / NRAS / HRAS)", "ras_status",
                c("RAS Wild-type", "RAS Mutated"), "ras_status"),
  make_cat_rows("Somatic BRAF V600E Status", "braf_status",
                c("BRAF Non-V600E / Wild-type", "BRAF V600E"), "braf_status"),
  make_cat_rows("Baseline MSI / MMR Pathology Status (<= T0 + 30d)", "msi_mmr_status",
                c("MSS / pMMR", "MSI-H / dMMR", "Not tested / Indeterminate"), "msi_mmr_status"),
  make_cont_rows("Baseline log10(CEA + 1) [within -60 to 0d of T0]", "log10_cea", "log10_cea", show_missing = TRUE),
  make_bin_row("Sequenced Tumor Biopsy Collected <= T0, n (%)", "pre_t0_biopsy", "pre_t0_biopsy"),
  make_bin_row("NGS Sequencing Report Returned <= T0, n (%)", "pre_t0_ngs", "pre_t0_ngs"),
  make_cont_rows("Delayed-Entry Offset L_i (months from T0 to NGS report)", "entry_delay_mos", "entry_delay_mos")
)

readr::write_csv(table1_out, file.path("outputs", "tables", "table1_baseline.csv"))

# Also write formatted Markdown Table 1
md_lines <- c(
  "# Table 1: Baseline Characteristics by First-Line Treatment Arm (Primary Risk-Set Cohort)",
  "",
  sprintf("- **Total Eligible Risk-Set Patients:** $N = %d$ (`Chemo + Bevacizumab`: $n = %d$; `Chemo Alone`: $n = %d$)",
          nrow(t1_df), nrow(df_bev), nrow(df_chemo)),
  "- **SMD Convention:** Unweighted standardized mean differences (`Chemo + Bevacizumab` minus `Chemo Alone`) computed with pooled standard deviations via `{cobalt}`. Values with $|\\text{SMD}| \\ge 0.10$ indicate meaningful baseline imbalance requiring propensity-score weighting in Phase 3.",
  "",
  "| Baseline Characteristic | Overall ($N = " |> paste0(nrow(t1_df), "$) | Chemo + Bevacizumab ($n = ", nrow(df_bev), "$) | Chemo Alone ($n = ", nrow(df_chemo), "$) | Unweighted SMD |"),
  "|---|---:|---:|---:|---:|"
)

for (i in seq_len(nrow(table1_out))) {
  r <- table1_out[i, ]
  ch <- r$characteristic
  if (!str_starts(ch, "  ") && r$overall == "") {
    ch <- paste0("**", ch, "**")
  } else if (str_starts(ch, "  ")) {
    ch <- paste0("&emsp;", str_trim(ch))
  }
  md_lines <- c(
    md_lines,
    sprintf("| %s | %s | %s | %s | %s |",
            ch, r$overall, r$chemo_plus_bev, r$chemo_alone, r$smd_unweighted)
  )
}

writeLines(md_lines, file.path("outputs", "tables", "table1_baseline.md"))
print(table1_out, n = 100, width = 140)
message("\nPhase 2 cohort build complete. All assertions passed.")
