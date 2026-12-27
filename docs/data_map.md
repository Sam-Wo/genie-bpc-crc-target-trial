# Data Map: AACR Project GENIE BPC Colorectal Cancer (CRC v2.0-public)

- **Synapse Release ID:** `syn39433168` (`CRC v2.0-public`, released October 2022)
- **Authoritative Reference:** *GENIE BPC Analytic Data Guide: CRC v2.0-public* (Statistical Coordinating Center, Memorial Sloan Kettering Cancer Center, August 2022 revision)
- **Contributing Institutions:** Dana-Farber Cancer Institute (`DFCI`), Memorial Sloan Kettering Cancer Center (`MSK`), Vanderbilt-Ingram Cancer Center (`VICC`)
- **Outcome-Blinding Status:** Schema and variable definitions documented strictly from the Analytic Data Guide and `{genieBPC}` v2.2.0 metadata prior to inspecting any patient-level survival or progression values. Exact row counts marked `[Pending ACT download]` will be populated automatically by [01_build_data_map.R](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/scripts/01_build_data_map.R) once Synapse ACT download approval completes.

---

## 1. Relational Architecture

```mermaid
erDiagram
    PATIENT_LEVEL ||--|{ CANCER_INDEX : "cohort + record_id"
    PATIENT_LEVEL ||--o{ CANCER_NON_INDEX : "cohort + record_id"
    CANCER_INDEX ||--o{ REGIMEN_CANCER : "cohort + record_id + ca_seq"
    CANCER_NON_INDEX ||--o{ REGIMEN_CANCER : "cohort + record_id + ca_seq"
    CANCER_INDEX ||--|{ CANCER_PANEL_TEST : "cohort + record_id + ca_seq"
    PATIENT_LEVEL ||--o{ PRISSMM_PATHOLOGY : "cohort + record_id"
    PRISSMM_PATHOLOGY ||--o{ CANCER_PANEL_TEST : "cohort + record_id + path_proc_number + path_rep_number"
    PATIENT_LEVEL ||--o{ PRISSMM_IMAGING : "cohort + record_id"
    PATIENT_LEVEL ||--o{ PRISSMM_MED_ONC : "cohort + record_id"
    PATIENT_LEVEL ||--o{ TUMOR_MARKER : "cohort + record_id"
    CANCER_PANEL_TEST ||--o{ MUTATIONS_CNA_FUSIONS : "cpt_genie_sample_id = Tumor_Sample_Barcode"
```

> **Note on Multi-Parent Rows:**
> - In `regimen_cancer_level_dataset.csv` (`ca_drugs`), if a single systemic regimen was associated with two distinct cancer diagnoses (`ca_seq`), it appears as two rows (same `regimen_number`, different `ca_seq`). If the associated cancer diagnosis was unknown, `ca_seq` is `NA` (Guide p. 80, 82).
> - In `cancer_panel_test_level_dataset.csv` (`cpt`), if an NGS test could potentially correspond to more than one cancer diagnosis (`cpt_n_ca_seq > 1`), one row appears per candidate `ca_seq` (Guide p. 130, 132).

---

## 2. Dataset Inventory (13 Release Entities)

### A. Clinical & PRISSMM Phenomic Tables (9 CSV Datasets)

| # | Dataset (`{genieBPC}` Name) | Synapse File Name (`Synapse ID`) | Unit of Analysis | Primary / Composite Key | Rows (`N` Patients) | Role in Study |
|---|---|---|---|---|---|---|
| 1 | **Patient Characteristics** (`pt_char`) | `patient_level_dataset.csv` (`syn39802589`) | 1 row per patient | `cohort`, `record_id` | `[Pending ACT download]` (expected 1,485 pts) | Demographics, institution, birth year, HIPAA redaction flag, composite last-alive & death intervals |
| 2 | **BPC Project Cancer Diagnosis** (`ca_dx_index`) | `cancer_level_dataset_index.csv` (`syn39802574`) | 1 row per index (BPC Project) CRC diagnosis per patient | `cohort`, `record_id`, `ca_seq` | `[Pending ACT download]` | Index CRC eligibility, `stage_dx`, `crc_type` (sidedness), diagnosis timing, post-dx distant metastasis (`dmets_stage_i_iii`, `dx_to_dmets_days`), baseline metastatic sites |
| 3 | **Non-BPC Project Cancer Diagnosis** (`ca_dx_non_index`) | `cancer_level_dataset_non_index.csv` (`syn39802575`) | 1 row per non-index cancer/tumor diagnosis per patient | `cohort`, `record_id`, `ca_seq` | `[Pending ACT download]` | Exclusion / characterization of concurrent active non-CRC malignancies |
| 4 | **Cancer-Directed Regimen** (`ca_drugs`) | `regimen_cancer_level_dataset.csv` (`syn39802591`) | 1 row per regimen-associated cancer diagnosis per patient | `cohort`, `record_id`, `ca_seq`, `regimen_number` | `[Pending ACT download]` | **Primary exposure & time-zero table** (1L mCRC backbone ± bevacizumab, drug start/end intervals, trial flag `drugs_ct_yn`, and regimen-level outcomes `tt_pfs_*_g_days`, `tt_os_g_days`, `ttnt_ca_seq_days`) |
| 5 | **PRISSMM Pathology** (`prissmm_pathology`) | `pathology_report_level_dataset.csv` (`syn39802586`) | 1 row per curated pathology report per patient | `cohort`, `record_id`, `path_proc_number`, `path_rep_number` | `[Pending ACT download]` | MSI PCR (`msi_testing`, `msi_result`, `msi_high_any`, `msi_prepaint`) and MMR IHC (`mmr_testing`, `mmr_result`, `mmr_prepaint`) biomarker status |
| 6 | **PRISSMM Imaging** (`prissmm_imaging`) | `imaging_level_dataset.csv` (`syn39802579`) | 1 row per curated imaging report per patient (from −30d of first index dx) | `cohort`, `record_id`, `scan_number` | `[Pending ACT download]` | Scan dates (`image_scan_int`, `dx_scan_days`) & radiologist cancer change (`image_overall`) for ITT-analog uncensored rwPFS sensitivity check |
| 7 | **PRISSMM Medical Oncologist Assessment** (`prissmm_md`) | `med_onc_note_level_dataset.csv` (`syn39802583`) | 1 row per monthly curated medical oncology visit note per patient | `cohort`, `record_id`, `md_visit_number` | `[Pending ACT download]` | Visit dates (`md_onc_visit_int`, `dx_md_visit_days`) & clinician status (`md_ca_status`) for ITT-analog uncensored rwPFS sensitivity check |
| 8 | **PRISSMM Tumor Marker** (`tumor_marker`) | `tm_level_dataset.csv` (`syn39802593`) | 1 row per curated serum tumor marker result per patient | `cohort`, `record_id`, `tm_number` | `[Pending ACT download]` | Baseline pre-$T_0$ CEA (`tm_type == "CEA"`, `tm_num_result`, `tm_spec_collect_int`) |
| 9 | **Cancer Panel Test (NGS)** (`cpt`) | `cancer_panel_test_level_dataset.csv` (`syn39802578`) | 1 row per curated NGS test × associated index cancer diagnosis | `cohort`, `record_id`, `ca_seq`, `cpt_number` | `[Pending ACT download]` | **Left-truncation / delayed-entry anchor** (`dob_cpt_report_days`, `dx_cpt_rep_days`, `cpt_report_post_death`), GENIE sample link (`cpt_genie_sample_id`), assay ID (`cpt_seq_assay_id`) |

### B. Genomic & Metadata Entities (4 Synapse Entities)

| # | Entity (`{genieBPC}` Name) | Synapse ID | Unit of Analysis | Join Key to Clinical Data | Rows / Dimensions | Role in Study |
|---|---|---|---|---|---|---|
| 10 | **Somatic Mutations** (`mutations_extended`) | `syn39802627` | 1 row per called somatic variant per sequenced sample (MAF format) | `Tumor_Sample_Barcode` ↔ `cpt$cpt_genie_sample_id` | `[Pending ACT download]` | Somatic *KRAS*, *NRAS*, *HRAS*, and *BRAF* (V600E vs. non-V600E) mutation calls |
| 11 | **Structural Fusions** (`fusions`) | `syn39802604` | 1 row per called gene fusion event | `Tumor_Sample_Barcode` ↔ `cpt$cpt_genie_sample_id` | `[Pending ACT download]` | Cataloged in data map; optional exploratory molecular annotation |
| 12 | **Copy Number Alterations** (`cna`) | `syn39802596` | Wide matrix: Hugo gene rows × sequenced sample columns | Column header ↔ `cpt$cpt_genie_sample_id` | `[Pending ACT download]` | Cataloged in data map; optional *ERBB2* amplification check |
| 13 | **Variable Synopsis** (`variable_synopsis`) | `syn39433163` | 1 row per dataset variable | Machine-readable dictionary | `[Pending ACT download]` | Automated schema cross-check against Analytic Data Guide |

---

## 3. Key Variable Reference & Time-Interval Conventions

### Time-Scale Architecture (HIPAA Date De-identification)
Exact calendar dates are omitted from GENIE BPC to protect patient privacy (Guide p. 4, 8). Instead, all temporal events are expressed as exact integer **days** (plus convenience `_mos` and `_yrs` variants) relative to two anchors:
1. **Days from Date of Birth (`dob_*` / `*_int`):**
   - Index CRC diagnosis: `dob_ca_dx_days` (`ca_dx_index`, p. 26)
   - Individual drug $k \in \{1..5\}$ start: `drugs_startdt_int_k` (`ca_drugs`, p. 86)
   - NGS sequencing report date: `dob_cpt_report_days` (`cpt`, p. 133)
   - Pathology / MSI / MMR dates: `path_proc_int`, `msi_prepaint`, `mmr_prepaint` (`prissmm_pathology`, pp. 98, 108, 110)
   - Imaging scan date: `image_scan_int` (`prissmm_imaging`, p. 115)
   - Medical oncology visit date: `md_onc_visit_int` (`prissmm_md`, p. 123)
   - Tumor marker specimen collection date: `tm_spec_collect_int` (`tumor_marker`, p. 127)
   - Last known alive composite censoring date: `dob_lastalive_int` (`pt_char`, p. 14)
   - Hybrid death date: `hybrid_death_int` (`pt_char`, p. 14–15)
2. **Days from Associated Cancer Diagnosis (`dx_*`):**
   - Distant metastasis after Stage I–III diagnosis: `dx_to_dmets_days` (`ca_dx_index`, p. 65)
   - Organ-specific distant metastasis ($0$ if present at Stage IV diagnosis): `dx_to_dmets_liver_days`, `dx_to_dmets_thorax_days`, `dx_to_dmets_abdomen_days`, `dx_to_dmets_pelvis_days`, `dx_to_dmets_bone_days`, `dx_to_dmets_brain_days` (`ca_dx_index`, pp. 66–73)
   - Regimen start (start of first drug in regimen): `dx_reg_start_int` (`ca_drugs`, p. 87)
   - Individual drug $k$ start/end: `dx_drug_start_int_k`, `dx_drug_end_int_k`, `dx_drug_end_or_lastadm_int_k` (`ca_drugs`, pp. 86–87)
   - NGS specimen pathology procedure & sequencing report: `dx_path_proc_cpt_days`, `dx_cpt_rep_days` (`cpt`, p. 134)
3. **HIPAA Age >89 Redaction (`redacted == "Yes"`):**
   - Patients whose intervals could reveal age >89 at any time point have affected time intervals redacted (`NA`) and `redacted == "Yes"` in `pt_char` (Guide p. 8).

### Preferred Derived Variables vs. Gray-Shaded Source Variables
Per Guide p. 5, source tumor-registry (green) and raw curated (blue) variables shaded in gray are superseded by composite derived (purple) variables:
- **Stage at diagnosis:** Use `stage_dx` (`"Stage 0"`, `"Stage I"`, `"Stage II"`, `"Stage III"`, `"Stage I-III NOS"`, `"Stage IV"`) or `stage_dx_iv` rather than `best_ajcc_stage_cd`, `ca_stage_iv`, or `ca_stage` (Guide pp. 33–36).
- **Primary CRC sidedness/location:** Use `crc_type` (`"Left colon"`, `"Right colon"`, `"Rectal"`, `"Other"`) (Guide p. 58).
- **Race/ethnicity:** Use `race_ethnicity` (Guide p. 12).
- **Last contact date:** Use `dob_lastalive_int` rather than `last_oncvisit_int`, `last_alive_int`, or `last_anyvisit_int` (Guide pp. 12–14).

### NGS Panel Coverage Across Institutions
Per `{genieBPC::genie_panels}` and Guide p. 136, CRC patients were sequenced across multiple institutional multi-gene assays (`cpt_seq_assay_id`), including:
- **DFCI:** `DFCI-ONCOPANEL-1` (304 genes), `DFCI-ONCOPANEL-2` (326 genes), `DFCI-ONCOPANEL-3` / `3.1` (446 genes)
- **MSK:** `MSK-IMPACT341` (343 genes), `MSK-IMPACT410` (412 genes), `MSK-IMPACT468` (470 genes)
- **VICC:** `VICC-01-SOLIDTUMOR` (31-gene hotspot panel), `VICC-01-T5A` (322 genes), `VICC-01-T7` (428 genes)

Because gene coverage varies substantially (notably the 31-gene `VICC-01-SOLIDTUMOR` assay vs. 300–470 gene panels), panel-level gene inclusion for `KRAS`, `NRAS`, `HRAS`, and `BRAF` is verified explicitly before coding wild-type status; unassayed genes are coded `"Not assessed"`, never `"Wild-type"`.

---

## 4. Programmatic Outcome-Blinding Manifest (Phase 1)

During Phase 1 schema verification ([01_build_data_map.R](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/scripts/01_build_data_map.R)), the following columns are programmatically stripped immediately upon file load so that zero survival, progression, or follow-up distributions can be inspected prior to committing [protocol.md](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/docs/protocol.md):
- `pt_char`: `dob_lastalive_*`, `age_last_fu_yrs`, `last_alive_int`, `last_oncvisit_int`, `last_anyvisit_int`, `enroll_hospice_int`, `hybrid_death_int`, `age_death_yrs`, `hybrid_death_source`
- `ca_dx_index` / `ca_dx_non_index`: `os_dx_status`, `tt_os_dx_*`, `os_adv_status`, `tt_os_adv_*`, `pfs_cohort`, `pfs_*_adv_status`, `tt_pfs_*_adv_*`
- `ca_drugs`: `os_d_status`, `tt_os_d*`, `os_g_status`, `tt_os_g_*`, `pfs_*_g_status`, `tt_pfs_*_g_*`, `ttnt_*`
- `prissmm_imaging`: `image_overall`
- `prissmm_md`: `md_ca_status`
