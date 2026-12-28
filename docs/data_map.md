# Data Map: AACR Project GENIE BPC Colorectal Cancer (CRC v2.0-public)

- **Synapse Release ID:** `syn39433168` (`CRC v2.0-public`, released October 2022)
- **Authoritative Reference:** *GENIE BPC Analytic Data Guide: CRC v2.0-public* (Statistical Coordinating Center, Memorial Sloan Kettering Cancer Center, August 2022 revision)
- **Contributing Institutions:** Dana-Farber Cancer Institute (`DFCI`), Memorial Sloan Kettering Cancer Center (`MSK`), Vanderbilt-Ingram Cancer Center (`VICC`)
- **Verification & Outcome-Blinding Status:** Verified directly against downloaded `CRC v2.0-public` files via [01_build_data_map.R](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/scripts/01_build_data_map.R) with **programmatic outcome blinding** (all 90 survival, progression, death, TTNT, and response-status columns across all tables were stripped immediately upon file load; zero outcome values or distributions were accessed). All 9 clinical/PRISSMM composite primary keys passed 100% uniqueness checks (`pk_is_unique == TRUE`).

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
> - In `regimen_cancer_level_dataset.csv` (`ca_drugs`), if a single systemic regimen was associated with two distinct cancer diagnoses (`ca_seq`), it appears as two rows (same `regimen_number`, different `ca_seq`). If the associated cancer diagnosis was unknown, `ca_seq` is `NA` (Guide pp. 80, 82).
> - In `cancer_panel_test_level_dataset.csv` (`cpt`), if an NGS test could potentially correspond to more than one cancer diagnosis (`cpt_n_ca_seq > 1`), one row appears per candidate `ca_seq` (Guide pp. 130, 132).

---

## 2. Dataset Inventory (Exact Verified Counts)

### A. Clinical & PRISSMM Phenomic Tables (9 CSV Datasets)

| # | Dataset (`{genieBPC}` Name) | Synapse File Name (`Synapse ID`) | Unit of Analysis | Primary / Composite Key (`Unique?`) | Exact Rows × Cols | Distinct Patients | Blinded Outcome Cols | Role in Study |
|---|---|---|---|---|---:|---:|---:|---|
| 1 | **Patient Characteristics** (`pt_char`) | `patient_level_dataset.csv` (`syn39802589`) | 1 row per patient | `cohort + record_id` (`TRUE`) | **1,485 × 51** | 1,485 | 11 | Demographics, `institution`, `birth_year`, `redacted`, composite last-alive & hybrid death intervals |
| 2 | **BPC Project Cancer Diagnosis** (`ca_dx_index`) | `cancer_level_dataset_index.csv` (`syn39802574`) | 1 row per index (BPC Project) CRC diagnosis per patient | `cohort + record_id + ca_seq` (`TRUE`) | **1,494 × 142** | 1,485 | 25 | Index CRC eligibility (9 patients have 2 index CRCs), `stage_dx`, `crc_type`, post-dx distant metastasis (`dmets_stage_i_iii`, `dx_to_dmets_days`), baseline metastatic sites |
| 3 | **Non-BPC Project Cancer Diagnosis** (`ca_dx_non_index`) | `cancer_level_dataset_non_index.csv` (`syn39802575`) | 1 row per non-index cancer/tumor diagnosis per patient | `cohort + record_id + ca_seq` (`TRUE`) | **336 × 106** | 254 | 8 | Identification of concurrent active non-CRC malignancies |
| 4 | **Cancer-Directed Regimen** (`ca_drugs`) | `regimen_cancer_level_dataset.csv` (`syn39802591`) | 1 row per regimen-associated cancer diagnosis per patient | `cohort + record_id + ca_seq + regimen_number` (`TRUE`) | **5,417 × 103** | 1,346 | 44 | **Primary exposure & time-zero table** (1L mCRC backbone ± bevacizumab, drug start/end intervals, trial flag `drugs_ct_yn`, and regimen-level outcomes `tt_pfs_*_g_days`, `tt_os_g_days`, `ttnt_ca_seq_days`) |
| 5 | **PRISSMM Pathology** (`prissmm_pathology`) | `pathology_report_level_dataset.csv` (`syn39802586`) | 1 row per curated pathology report per patient | `cohort + record_id + path_proc_number + path_rep_number` (`TRUE`) | **7,156 × 320** | 1,485 | 0 | MSI PCR (`msi_testing`, `msi_result`, `msi_high_any`, `msi_prepaint`) and MMR IHC (`mmr_testing`, `mmr_result`, `mmr_prepaint`) biomarker status |
| 6 | **PRISSMM Imaging** (`prissmm_imaging`) | `imaging_level_dataset.csv` (`syn39802579`) | 1 row per curated imaging report per patient (from −30d of first index dx) | `cohort + record_id + scan_number` (`TRUE`) | **26,260 × 42** | 1,475 | 1 | Scan dates (`image_scan_int`, `dx_scan_days`) & radiologist cancer change (`image_overall`) for ITT-analog uncensored rwPFS sensitivity check |
| 7 | **PRISSMM Medical Oncologist Assessment** (`prissmm_md`) | `med_onc_note_level_dataset.csv` (`syn39802583`) | 1 row per monthly curated medical oncology visit note per patient | `cohort + record_id + md_visit_number` (`TRUE`) | **28,164 × 12** | 1,447 | 1 | Visit dates (`md_onc_visit_int`, `dx_md_visit_days`) & clinician status (`md_ca_status`) for ITT-analog uncensored rwPFS sensitivity check |
| 8 | **PRISSMM Tumor Marker** (`tumor_marker`) | `tm_level_dataset.csv` (`syn39802593`) | 1 row per curated serum tumor marker result per patient | `cohort + record_id + tm_number` (`TRUE`) | **24,462 × 14** | 1,261 | 0 | Baseline pre-$T_0$ CEA (`tm_type == "CEA"`, `tm_num_result`, `tm_spec_collect_int`) |
| 9 | **Cancer Panel Test (NGS)** (`cpt`) | `cancer_panel_test_level_dataset.csv` (`syn39802578`) | 1 row per curated NGS test × associated index cancer diagnosis | `cohort + record_id + ca_seq + cpt_number` (`TRUE`) | **1,559 × 29** | 1,485 | 0 | **Left-truncation / delayed-entry anchor** (`dob_cpt_report_days`, `dx_cpt_rep_days`, `dx_path_proc_cpt_days`, `cpt_report_post_death`), sample ID (`cpt_genie_sample_id`), assay ID (`cpt_seq_assay_id`) |

> **CSV Parsing Note:** All 9 clinical CSVs parse with **zero** warnings when `readr::read_csv(..., guess_max = Inf)` is specified (default 1,000-row type guessing triggers minor column-type promotion warnings on wide sparse columns in `ca_dx_index` and `prissmm_pathology`). All downstream scripts therefore enforce `guess_max = Inf`.

### B. Genomic & Metadata Entities

| # | Entity (`{genieBPC}` Name) | Local File Name (`Synapse ID`) | Unit of Analysis | Join Key to Clinical Data | Exact Dimensions | Distinct Sequenced Samples | Role in Study |
|---|---|---|---|---|---:|---:|---|
| 10 | **Somatic Mutations** (`mutations_extended`) | `data_mutations_extended.txt` (`syn39802627`) | 1 row per called somatic variant per sequenced sample (MAF format) | `Tumor_Sample_Barcode` ↔ `cpt$cpt_genie_sample_id` | **23,225 × 64** | 1,532 | Somatic *KRAS*, *NRAS*, *HRAS*, and *BRAF* (`p.V600E` vs. non-V600E) mutation calls + silent passenger variants (Phase 4 negative control) |
| 11 | **Structural Fusions** (`fusions`) | `data_fusions.txt` (`syn39802604`) | 1 row per called gene fusion event | `Tumor_Sample_Barcode` ↔ `cpt$cpt_genie_sample_id` | **403 × 9** | 254 | Cataloged in data map; exploratory molecular annotation |
| 12 | **Copy Number Alterations** (`cna`) | `data_CNA.txt` (`syn39802596`) | Wide matrix: 965 Hugo gene rows × (1 Hugo column + 1,487 sample columns) | Column header ↔ `cpt$cpt_genie_sample_id` | **965 × 1,488** | 1,487 | Panel gene-coverage verification across full-exon panels + optional *ERBB2* amplification check |
| 13 | **Variable Synopsis** (`variable_synopsis`) | *(Synapse spreadsheet entity `syn39433163`; skipped by `genieBPC` CSV/TXT filter, superseded locally by full 150-page Analytic Data Guide PDF)* | 1 row per dataset variable | Reference dictionary | — | — | Variable definitions verified directly from Analytic Data Guide |

---

## 3. Verified NGS Panel Coverage & Key Code Lists

### Observed NGS Assay Panels in `cpt` (1,551 Unique `cpt_genie_sample_id` Across 1,559 Rows)

| Institution | `cpt_seq_assay_id` | Panel Gene Count (`genie_panels`) | Distinct Samples in `cpt` | CNA Coverage (`KRAS`/`NRAS`/`HRAS`/`BRAF`) | Observed Mutated Samples (`KRAS` / `NRAS` / `HRAS` / `BRAF`) | Panel Coverage Rule for Wild-Type Coding |
|---|---|---:|---:|---|---|---|
| `MSK` | `MSK-IMPACT468` | 470 | 374 | 374 / 374 (100%) | 162 / 18 / 2 / 46 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `MSK` | `MSK-IMPACT410` | 412 | 353 | 353 / 353 (100%) | 155 / 17 / 4 / 50 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `DFCI` | `DFCI-ONCOPANEL-2` | 326 | 290 | 290 / 290 (100%) | 114 / 16 / 1 / 41 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `DFCI` | `DFCI-ONCOPANEL-3` | 446 | 281 | 281 / 281 (100%) | 128 / 14 / 1 / 38 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `VICC` | `VICC-01-T7` | 428 | 181 | 180 / 181 (99.4%) | 90 / 16 / 3 / 19 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `VICC` | `VICC-01-SOLIDTUMOR` | 31 | 64 | 0 (hotspot amplicon panel; no CNA) | 30 / 1 / 0 / 6 | Hotspot coverage of `KRAS`, `NRAS`, `BRAF` (`HRAS` not covered on 31-gene panel) |
| `MSK` | `MSK-IMPACT341` | 343 | 7 | 7 / 7 (100%) | 3 / 0 / 0 / 0 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |
| `VICC` | `VICC-01-T5A` | 322 | 1 | 1 / 1 (100%) | 1 / 0 / 0 / 0 | Covers `KRAS`, `NRAS`, `HRAS`, `BRAF` |

> **Implication for Biomarker Coding:** All 8 assays observed in `CRC v2.0-public` cover `KRAS`, `NRAS`, and `BRAF` (`VICC-01-SOLIDTUMOR` covers hotspot exons of `KRAS`, `NRAS`, and `BRAF`, lacking only `HRAS` and CNA calls). Any patient without a matched valid sample or with restricted exon coverage where an extended gene is required is explicitly tracked rather than conflated with wild-type.

### Verified Drug Label Strings in `ca_drugs`
Per Section 4 of [01_build_data_map.R](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/scripts/01_build_data_map.R), stripping parenthetical synonyms from `drugs_drug_1`–`drugs_drug_5` yields exact NCI Thesaurus generic names matching [protocol.md](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/docs/protocol.md):
- Allowed backbone & biologic strings: `"Fluorouracil"` ($3,282$ drug-slot occurrences), `"Leucovorin Calcium"` ($3,143$), `"Oxaliplatin"` ($1,791$), `"Irinotecan Hydrochloride"` ($1,743$), `"Bevacizumab"` ($1,515$), `"Capecitabine"` ($576$).
- Excluded competing/masked strings confirmed present: `"Investigational Drug"` ($352$), `"Floxuridine"` ($286$, hepatic arterial infusion), `"Cetuximab"` ($243$), `"Panitumumab"` ($229$), `"Pembrolizumab"` ($48$), `"Nivolumab"` ($21$), `"Ziv Aflibercept"` ($18$).

---

## 4. Outcome-Blinded Baseline Feasibility Summary

Running the pre-specified baseline eligibility rules from [protocol.md](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/docs/protocol.md) while keeping all 90 outcome/follow-up variables stripped confirms strong sample size across both treatment arms (exceeding the pre-specified minimum gate of $\ge 40$ patients per arm by $>7\times$):

- **Total index CRC patients (`pt_char` / first `ca_dx_index`, all `redacted == "No"`):** $1,485$
- **Metastatic CRC (`stage_dx == "Stage IV"` [$n = 701$] or Stage I–III with `dmets_stage_i_iii == 1` [$n = 581$]):** $1,282$ ($86.3\%$)
- **Eligible 1L fluoropyrimidine + oxaliplatin/irinotecan backbone ($\pm$ bevacizumab $\le 28$d) linked to valid pre-death NGS report (prior to final post-entry `Y_i > L_i` risk-set check in Phase 2):** **$822$ patients**
  - **`Chemo + Bevacizumab`:** $288$ patients ($214$ [$74.3\%$] with sequenced biopsy specimen collected $\le T_0$; $29$ [$10.1\%$] with NGS report returned $\le T_0$)
  - **`Chemo Alone`:** $534$ patients ($377$ [$70.6\%$] with sequenced biopsy specimen collected $\le T_0$; $44$ [$8.2\%$] with NGS report returned $\le T_0$)

> **Methodological Takeaway Confirmed Before Unblinding:** Because $>90\%$ of 1L mCRC patients had their institutional NGS *report* returned after 1L therapy initiation (even though $>71\%$ had the sequenced *tumor specimen* biopsied on or before 1L initiation), our pre-specified primary strategy (**risk-set left truncation / delayed entry at `dob_cpt_report_days`**) paired with the **pre-$T_0$ biopsy specimen** ($n = 591$ before `Y_i > L_i` check) and **pre-$T_0$ NGS report** ($n = 73$) sensitivity subcohorts is essential to avoid discarding $>90\%$ of the cohort while rigorously addressing immortal time and selection bias.

---

## 5. Time-Interval & Outcome-Blinding Reference

### Time-Scale Architecture (HIPAA Date De-identification)
All temporal events are expressed as integer **days** (plus `_mos` and `_yrs` variants) relative to:
1. **Days from Date of Birth (`dob_*` / `*_int`):** `dob_ca_dx_days`, `drugs_startdt_int_1`–`5`, `dob_cpt_report_days`, `path_proc_int`, `msi_prepaint`, `mmr_prepaint`, `image_scan_int`, `md_onc_visit_int`, `tm_spec_collect_int`, `dob_lastalive_int`, `hybrid_death_int`.
2. **Days from Associated Cancer Diagnosis (`dx_*`):** `dx_to_dmets_days`, `dx_to_dmets_<site>_days`, `dx_reg_start_int`, `dx_drug_start_int_1`–`5`, `dx_path_proc_cpt_days`, `dx_cpt_rep_days`.

### Programmatic Outcome-Blinding Manifest (Phase 1)
During Phase 1 ([01_build_data_map.R](file:///c:/Users/SamWo/Desktop/projects/clin%20data%20project/scripts/01_build_data_map.R)), 90 columns matching `^os_|^tt_os_|^pfs_|^tt_pfs_|^ttnt_|^hybrid_death_|^age_death_|^dob_lastalive_|^age_last_fu_|^last_alive_|^last_oncvisit_|^last_anyvisit_|^enroll_hospice_|^image_overall$|^md_ca_status$` were stripped immediately upon file load prior to any inspection.
