# Pre-Specified Target Trial Emulation Protocol

**Title:** Association of Adding Bevacizumab to First-Line Fluoropyrimidine-Based Cytotoxic Chemotherapy With Real-World Progression-Free Survival in Metastatic Colorectal Cancer: A Target Trial Emulation in AACR Project GENIE BPC (`CRC v2.0-public`)

- **Protocol Version:** 1.0 (Pre-specified prior to outcome inspection)
- **Data Source:** AACR Project GENIE Biopharma Collaborative (BPC) Colorectal Cancer Public Release (`CRC v2.0-public`, Synapse ID `syn39433168`)
- **Dictionary Reference:** *GENIE BPC Analytic Data Guide: CRC v2.0-public* (MSK Statistical Coordinating Center, August 2022)
- **Causal Language Commitment:** Because treatment assignment is observational and unmeasured clinical factors (such as ECOG performance status and vascular contraindications) are absent from GENIE BPC, all estimates are interpreted strictly as **adjusted associations** under stated identifiability assumptions, never as definitive causal effects.

---

## 1. Research Question & Objectives

### Primary Question
Among adults with metastatic colorectal adenocarcinoma (de novo Stage IV or metachronous distant recurrence after Stage I–III diagnosis) initiating first-line metastatic fluoropyrimidine + oxaliplatin and/or irinotecan systemic chemotherapy at a GENIE BPC institution (MSK, DFCI, VICC), is adding **bevacizumab** to the first-line chemotherapy backbone associated with different **real-world progression-free survival (rwPFS)** compared with backbone chemotherapy alone?

### Secondary Objectives (Executed Only After Primary Analysis)
1. **Supportive clinical endpoints:** Evaluate the adjusted association of adding bevacizumab with **real-world overall survival (`rwOS`)** and **real-world time to next treatment (`rwTTNT`)** from first-line initiation.
2. **Exploratory molecular subgroup heterogeneity:** Assess whether the association differs across baseline somatic *RAS* (`KRAS`/`NRAS`/`HRAS`), *BRAF* V600E, and MSI/MMR subgroups—explicitly distinguishing `"Not assessed / Unknown"` (due to panel coverage or untested pathology) from `"Wild-type"` / `"MSS/pMMR"` and recognizing limited subgroup power.

### Pre-Specified Outcome-Blinded Feasibility Gate
Per Section 3 of the project brief, after downloading `syn39433168` and running **outcome-blinded** cohort enumeration (inspecting baseline treatment arm sizes and effective sample size only, prior to accessing any outcome variables):
- If either treatment arm contains fewer than **40 eligible risk-set patients** (or propensity-score weighted effective sample size $\text{ESS} < 30$ in either arm), primary power for treatment comparison will be flagged to the study lead before unblinding outcomes to decide whether to proceed as an explicitly exploratory treatment emulation alongside the alternative molecular prognostic question (*RAS*, *BRAF* V600E, MSI vs. rwPFS/rwOS in first-line mCRC).

---

## 2. Target Trial Specification vs. Observational Emulation

| Protocol Component | Hypothetical Target Randomized Trial | Observational Emulation in GENIE BPC (`CRC v2.0-public`) |
|---|---|---|
| **Eligibility Criteria** | Adults ($\ge 18$ y) with histologically confirmed metastatic colorectal adenocarcinoma (de novo Stage IV or recurrent metastatic), systemic-therapy naive in the metastatic setting, eligible for combination chemotherapy + bevacizumab, with no active competing systemic malignancy. | Adults (`age_dx` + years to $T_0 \ge 18$) on their first BPC Project CRC (`ca_dx_index`: `redcap_ca_index == "Yes"`, earliest index `ca_seq`); metastatic at or prior to $T_0$ (`stage_dx == "Stage IV"`, or `stage_dx %in% c("Stage I", "Stage II", "Stage III", "Stage I-III NOS")` with `dmets_stage_i_iii == 1`); initiating a first metastatic systemic regimen containing an eligible fluoropyrimidine + oxaliplatin/irinotecan backbone; non-redacted time intervals (`redacted == "No"`). Excluded if regimen involves clinical trial drugs (`drugs_ct_yn == "Yes"` or `"Investigational Drug"`), competing biologics/targeted/IO agents (e.g., cetuximab, panitumumab, pembrolizumab), non-standard routes (e.g., HAI pump `!is.na(drugs_admin)` or `"Floxuridine"`), or active systemic treatment for another primary cancer overlapping $[-180, 0]$ days prior to $T_0$. |
| **Treatment Strategies** | **Arm 1 (`Chemo + Bev`):** First-line fluoropyrimidine (`5-FU` or `capecitabine`, $\pm$ `leucovorin`) + `oxaliplatin` and/or `irinotecan` **plus intravenous `bevacizumab`**.<br>**Arm 2 (`Chemo Alone`):** Same first-line chemotherapy backbone **without `bevacizumab`** (and without other biologics). | Classified from `ca_drugs` (`regimen_drugs`, `drugs_drug_1`–`drugs_drug_5`) on the first eligible metastatic systemic regimen:<br>• **Backbone required:** (`"Fluorouracil"` or `"Capecitabine"`) AND (`"Oxaliplatin"` or `"Irinotecan Hydrochloride"`), optionally `"Leucovorin Calcium"` (`FOLFOX`, `CAPOX`, `FOLFIRI`, `CAPIRI`, `FOLFOXIRI`).<br>• **Arm 1 (`Chemo + Bev`):** Regimen drugs consist solely of eligible backbone + `"Bevacizumab"` (initiated within $\le 28$ days of `dx_reg_start_int`; strict Day-0 start tested in sensitivity analysis).<br>• **Arm 2 (`Chemo Alone`):** Regimen drugs consist solely of eligible backbone with no biologic, targeted, or immunotherapy agent. |
| **Treatment Assignment** | 1:1 stratified randomization at $T_0$ (stratified by center, backbone, tumor sidedness, and prior adjuvant therapy); open-label pragmatic trial. | Non-randomized clinician/patient choice at $T_0$. Emulated via propensity-score weighting adjusting for pre-$T_0$ confounders: stabilized IPTW (ATE, primary) and Overlap Weighting (ATO, co-primary/sensitivity). |
| **Time Zero ($T_0$) & Risk-Set Entry** | Date of randomization / first dose of first-line metastatic systemic therapy ($T_0$). All patients enter risk set at $t = 0$. | **Time origin ($t = 0$):** Start of first-line metastatic regimen (`T_0 = dob_ca_dx_days + dx_reg_start_int` in `ca_drugs`), aligned identically across both arms.<br>**Left-truncation / delayed entry:** Because GENIE enrollment requires tumor NGS (`cpt`), patients enter the analytic risk set at $L_i = \max(0, T_{\text{NGS},i} - T_{0,i})$ where $T_{\text{NGS},i}$ is the earliest valid index-CRC NGS report (`dob_cpt_report_days` with `cpt_report_post_death == 0`), restricted to patients still event-free and uncensored at $L_i$ ($Y_i > L_i$). |
| **Follow-Up & Censoring** | Followed from $T_0$ until first documented disease progression, death from any cause, loss to follow-up, or administrative cutoff. | Followed from risk-set entry $L_i$ (measured on time-since-$T_0$ scale) until composite rwPFS event or censoring.<br>• **Primary endpoint (`tt_pfs_i_or_m_g_days`):** Censored at initiation of a subsequent cancer-directed regimen or composite last known alive date (`dob_lastalive_int`) per MSK SCC PRISSMM convention (Guide p. 92).<br>• **ITT-analog sensitivity endpoint:** Censored *only* at `dob_lastalive_int` (not censored at maintenance de-escalation or subsequent line initiation). |
| **Primary Outcome** | Progression-free survival (RECIST v1.1 radiological progression or all-cause death). | **Real-world PFS (`rwPFS-I-or-M`):** `tt_pfs_i_or_m_g_days` and `pfs_i_or_m_g_status` in `ca_drugs` (Guide pp. 91–92)—time in days from $T_0$ to the earliest of:<br>1. Radiologist impression of `"Progressing/Worsening/Enlarging"` (`prissmm_imaging`),<br>2. Medical oncologist assessment of `"Progressing/Worsening/Enlarging"` (`prissmm_md`), or<br>3. All-cause death (`hybrid_death_int` in `pt_char`, incorporating EHR, Tumor Registry, and NDI). |
| **Causal Contrast** | Intention-to-treat (ITT) effect of assignment to `Chemo + Bev` vs. `Chemo Alone`. | Observational analog of baseline treatment-initiation strategy contrast (ATE via stabilized IPTW; clinical-equipoise ATO via overlap weighting). |

---

## 3. Detailed Operational Definitions (Exact Variables & Code Lists)

### 3.1 Eligibility Criteria (Sequential Attrition Steps for CONSORT Diagram)
Starting from all patients in `patient_level_dataset.csv` (`pt_char`):
1. **Valid index CRC diagnosis & unredacted intervals:** Link to `cancer_level_dataset_index.csv` (`ca_dx_index`) by `c("cohort", "record_id")` where `redcap_ca_index == "Yes"`. Select the earliest index CRC per patient (`min(ca_seq)`, verified via `is.na(first_index_ca_days)`). Exclude patients with `redacted == "Yes"` in `pt_char` (missing HIPAA-redacted age >89 intervals) or missing `dob_ca_dx_days`.
2. **Metastatic CRC disease status:** Retain patients meeting either:
   - *De novo Stage IV:* `stage_dx == "Stage IV"` (date of metastatic disease $T_{\text{adv}} = \text{dob\_ca\_dx\_days}$), OR
   - *Metachronous distant recurrence:* `stage_dx %in% c("Stage I", "Stage II", "Stage III", "Stage I-III NOS")` AND `dmets_stage_i_iii == 1` with non-missing `dx_to_dmets_days` ($T_{\text{adv}} = \text{dob\_ca\_dx\_days} + \text{dx\_to\_dmets\_days}$).
3. **Initiated systemic therapy in the metastatic setting:** Link `regimen_cancer_level_dataset.csv` (`ca_drugs`) by `c("cohort", "record_id", "ca_seq")` (`redcap_ca_index == "Yes"`). Identify regimens starting in the metastatic window:
   - For de novo Stage IV: `dx_reg_start_int >= -14` days relative to `dob_ca_dx_days` (allowing up to 14 days for treatment started immediately after clinical/imaging diagnosis prior to formal histologic sign-off; strict `>= 0` tested in sensitivity analysis).
   - For Stage I–III recurrent metastatic: `dx_reg_start_int >= dx_to_dmets_days - 14` (ensuring prior neoadjuvant/adjuvant regimens given before distant metastasis are excluded from 1L metastatic candidate regimens, consistent with Guide p. 92 note that regimen PFS for recurrent patients is defined for regimens starting after distant metastasis).
   - Select the **earliest** such metastatic regimen per patient (`min(dx_reg_start_int)`, tie-broken by `min(regimen_number)`) as the **first-line (1L) metastatic regimen**, with $T_0 = \text{dob\_ca\_dx\_days} + \text{dx\_reg\_start\_int}$.
4. **Adult at $T_0$ and no recent competing non-index systemic therapy:** Require age at $T_0$ (`age_dx + dx_reg_start_int / 365.25 >= 18`) and no cancer-directed regimen associated with a non-index malignancy (`ca_drugs` with `redcap_ca_index == "No"`) active or initiated within $[-180, 0]$ days prior to $T_0$.
5. **Non-investigational, standard-route regimen:** Exclude 1L regimens flagged as clinical trials (`drugs_ct_yn == "Yes"` or any `drugs_drug_1`–`drugs_drug_5 == "Investigational Drug"`, Guide p. 84) or administered via non-standard local routes (`!is.na(drugs_admin)`, e.g., intraperitoneal, or hepatic arterial infusion `"Floxuridine"`, Guide pp. 85–86, 140).
6. **Eligible 1L cytotoxic backbone without competing biologics:** Using exact generic names extracted from `drugs_drug_1`–`drugs_drug_5` (stripping parenthetical synonyms per Guide p. 85 & Appendix 2 pp. 139–142):
   - *Allowed fluoropyrimidines:* `"Fluorouracil"`, `"Capecitabine"`
   - *Allowed cytotoxic partners:* `"Oxaliplatin"`, `"Irinotecan Hydrochloride"`
   - *Allowed modulator:* `"Leucovorin Calcium"`
   - *Target biologic:* `"Bevacizumab"`
   - Require $\ge 1$ allowed fluoropyrimidine AND $\ge 1$ allowed cytotoxic partner (`Oxaliplatin` and/or `Irinotecan Hydrochloride`), and **zero** drugs outside the allowed set above (thereby excluding 1L anti-EGFR regimens containing `"Cetuximab"` or `"Panitumumab"`, immune checkpoint inhibitors `"Pembrolizumab"` / `"Nivolumab"` / `"Ipilimumab"`, alternative VEGF agents `"Ziv Aflibercept"` / `"Ramucirumab"`, fluoropyrimidine monotherapy, or irinotecan/oxaliplatin monotherapy).
   - If `"Bevacizumab"` is present in the 1L regimen, require its start delay relative to regimen start (`dx_drug_start_int_bev - dx_reg_start_int`) to be $\le 28$ days.
7. **Valid pre-death NGS risk-set entry & observable post-entry follow-up:** Link `cancer_panel_test_level_dataset.csv` (`cpt`) by `c("cohort", "record_id", "ca_seq")`. Identify the earliest valid NGS report (`min(dob_cpt_report_days)` where `cpt_report_post_death == 0` and `is.na(cpt_report_post_last_alive) | cpt_report_post_last_alive == 0`). Compute delayed-entry offset $L_i = \max(0, \text{dob\_cpt\_report\_days} - T_0)$. Require non-missing primary rwPFS time (`tt_pfs_i_or_m_g_days`) and observable risk-set membership ($Y_i = \text{tt\_pfs\_i\_or\_m\_g\_days} > L_i$).

---

## 4. Explicit Handling of the Four Core Observational Biases

### 4.1 Left Truncation / Immortal Time from Genomic Sequencing Selection
- **Problem:** Inclusion in GENIE BPC requires an institutional NGS report between Jan 1, 2015 and Apr 30, 2018 (Guide p. 4). When $T_{\text{NGS}} > T_0$, person-time in $[T_0, T_{\text{NGS}}]$ is **immortal** with respect to pre-sequencing mortality, and patients who died rapidly after 1L start before ever undergoing NGS are left-truncated out of the registry (Brown et al., *JAMA Oncol* 2022). Moreover, if disease progression occurred prior to $T_{\text{NGS}}$, the composite rwPFS endpoint has already occurred before study entry—and progression itself often prompts clinicians to order NGS for second-line trial matching.
- **Primary Solution (Risk-Set Left Truncation / Delayed Entry):** Time zero remains $T_0$ (1L start), and each patient enters the risk set at $L_i = \max(0, T_{\text{NGS},i} - T_{0,i})$ via `Surv(time = entry_days, time2 = rwpfs_days, event = rwpfs_status)` (requiring `rwpfs_days > entry_days`). Patients sequenced on or before $T_0$ enter at $L_i = 0$.
- **Sensitivity Solutions (Testing Independent Truncation):** Because delayed entry assumes $T_{\text{NGS}} \perp T_{\text{event}} \mid X$ among survivors, we pre-specify two stricter entry rules:
  1. *Pre-$T_0$ NGS Report Subcohort:* Restrict strictly to patients with `dob_cpt_report_days <= T_0` ($L_i = 0$ for all subjects; zero delayed entry).
  2. *Pre-$T_0$ Biopsy Specimen Subcohort:* Restrict to patients whose sequenced tumor specimen was collected on or before $T_0$ (`dx_path_proc_cpt_days <= dx_reg_start_int`), using `dob_cpt_report_days` delayed entry for lab-turnaround days.

### 4.2 Time Zero Alignment & Staggered Cycle-2 Bevacizumab Starts
- **Problem:** Both arms share the exact same time zero ($T_0 = \text{dob\_ca\_dx\_days} + \text{dx\_reg\_start\_int}$). However, in clinical practice, oncologists routinely hold bevacizumab on Cycle 1 (days 0–14) after recent port placement or primary tumor resection and add it on Cycle 2 (days 14–28). Depending on whether a treatment gap or drug addition occurred, curators may record bevacizumab inside Regimen 1 with `dx_drug_start_int_bev > dx_reg_start_int`, or as Regimen 2 starting $\le 28$ days after Regimen 1 on the exact same chemo backbone.
- **Primary & Sensitivity Rules:**
  - *Primary:* Classify exposure from the curated 1L regimen row (allowing `0 <= bev_delay <= 28` days within Regimen 1).
  - *Sensitivity A (28-Day Landmark Consolidation):* Set a landmark at $T_0 + 28$ days among patients alive, progression-free, and uncensored at Day 28; reclassify patients whose Regimen 1 was `Chemo Alone` and who transitioned to `Same Chemo + Bevacizumab` within $\le 28$ days into `Chemo + Bev`, eliminating both Cycle-2 misclassification and any $[0, 28]$-day immortal time.
  - *Sensitivity B (Strict Day-0 Simultaneous Start):* Restrict `Chemo + Bev` strictly to `dx_drug_start_int_bev == dx_reg_start_int`.

### 4.3 Treatment Censoring & Maintenance De-escalation Misclassification
- **Problem:** In GENIE BPC, regimen-level `tt_pfs_i_or_m_g_days` censors patients at the start of the *next* curated regimen (Guide p. 92). In 1L oxaliplatin-treated mCRC, standard "stop-and-go" maintenance (dropping oxaliplatin after 3–6 months to continue `5-FU/LV` or `Capecitabine` $\pm$ `Bevacizumab`) creates a new regimen row in `ca_drugs` even without disease progression, potentially inducing informative censoring.
- **Primary & Sensitivity Rules:**
  - *Primary:* MSK SCC-derived `tt_pfs_i_or_m_g_days` (`pfs_i_or_m_g_status`).
  - *Sensitivity C (ITT-Analog Uncensored-at-Switch rwPFS):* Reconstruct rwPFS directly from $T_0$ to the earliest post-$T_0$ radiologist progression (`prissmm_imaging`: `image_overall == "Progressing/Worsening/Enlarging"` with `image_scan_int > T_0`), medical oncologist progression (`prissmm_md`: `md_ca_status == "Progressing/Worsening/Enlarging"` with `md_onc_visit_int > T_0`), or death (`pt_char`: `hybrid_death_int`), **censoring only at `dob_lastalive_int`** (never censoring at maintenance de-escalation or subsequent regimen start).
  - *Sensitivity D (Imaging-Only rwPFS):* Use `tt_pfs_i_g_days` (`pfs_i_g_status`) to exclude clinician-note progression assessments.

### 4.4 Confounding by Indication & Directed Acyclic Graph (DAG)

```mermaid
flowchart TD
    AGE["Age at 1L Start & Sex"] --> TX["1L Treatment: Chemo + Bev vs Chemo Alone"]
    AGE --> Y["Outcome: rwPFS / Death"]
    INST["Institution (MSK, DFCI, VICC) & Calendar Year of 1L"] --> TX
    INST --> SEQ["NGS Timing & Assay Panel"]
    INST --> Y
    SIDE["Primary Tumor Location (Left, Right, Rectal)"] --> TX
    SIDE --> MOL["Molecular Profile (RAS, BRAF V600E, MSI/MMR)"]
    SIDE --> Y
    MOL --> TX
    MOL --> Y
    STAGE["De Novo Stage IV vs Recurrent + Prior Adjuvant Tx"] --> TX
    STAGE --> Y
    METS["Pre-T0 Metastatic Burden (Liver, Thorax, Abdomen/Peritoneum, Multi-site, CEA)"] --> TX
    METS --> Y
    BACK["1L Chemo Backbone (Oxaliplatin vs Irinotecan vs Triplet)"] --> TX
    BACK --> Y
    UNM["Unmeasured: ECOG PS, Recent Surgery/Bleeding/VTE Risk, CV Comorbidity"] -.-> TX
    UNM -.-> Y
```

#### Pre-Specified Baseline Confounders Included in the Propensity Score Model (All Measured $\le T_0$)
1. **Age at $T_0$ (years):** Continuous (`age_t0 = age_dx + dx_reg_start_int / 365.25`), modeled with a natural cubic spline (2 df) or linear + quadratic check if sample size is modest.
2. **Sex:** `naaccr_sex_code` (`"Male"` vs. `"Female"`).
3. **Race / Ethnicity:** `race_ethnicity` collapsed to `"Non-Hispanic White"`, `"Non-Hispanic Black"`, `"Hispanic/Latinx"`, `"AAAPI / Other"`, `"Unknown"` (avoiding sparse empty cells).
4. **Institution:** `institution` (`"MSK"`, `"DFCI"`, `"VICC"`).
5. **Calendar Year of $T_0$:** Derived integer year `year_t0 = birth_year + floor(T_0 / 365.25)`, grouped into clinical eras (`<= 2014`, `2015`, `2016`, `>= 2017`) reflecting post-CALGB 80405 practice shifts.
6. **Primary CRC Location (Sidedness):** `crc_type` (`"Left colon"`, `"Right colon"`, `"Rectal"`, `"Other"` / missing).
7. **Disease Presentation & Prior Adjuvant Therapy:** 3-level composite from `stage_dx`, `dmets_stage_i_iii`, and `reg_rcvd_before_distant_mets`:
   - `"De novo Stage IV"`
   - `"Recurrent (Stage I-III), no prior systemic therapy"`
   - `"Recurrent (Stage I-III), prior neoadjuvant/adjuvant systemic therapy"`
8. **Chemotherapy Backbone Class:** Derived from 1L `regimen_drugs`:
   - `"Oxaliplatin doublet (FOLFOX/CAPOX)"`
   - `"Irinotecan doublet (FOLFIRI/CAPIRI)"`
   - `"Triplet (FOLFOXIRI)"` (collapsed or excluded in doublet-only sensitivity if sparse).
9. **Baseline ($\le T_0$) Metastatic Organ Involvement:** Strictly temporally anchored using `dmets_<site> == 1 & dx_to_dmets_<site>_days <= dx_reg_start_int` (preventing conditioning on post-$T_0$ metastases):
   - Baseline liver metastasis (`base_mets_liver`: Yes/No)
   - Baseline thoracic/lung metastasis (`base_mets_thorax`: Yes/No)
   - Baseline abdominal/peritoneal metastasis (`base_mets_abdomen`: Yes/No)
   - Number of baseline distant metastatic organ regions (`1` vs. `>= 2` vs. `0/unspecified` among `liver`, `thorax`, `abdomen`, `pelvis`, `bone`, `brain`, `head_neck`, `extremity`, `breast`).
10. **Molecular Biomarkers (Explicitly Distinguishing Unassessed Panels):**
    - *RAS status (`KRAS`, `NRAS`, `HRAS` non-silent somatic mutation in `mutations_extended`):* `"RAS Mutated"`, `"RAS Wild-type"` (requires panel coverage of `KRAS`/`NRAS`), or `"Not assessed"`.
    - *BRAF V600E status (`BRAF` `p.V600E` in `mutations_extended`):* `"BRAF V600E"`, `"BRAF Non-V600E / Wild-type"` (requires `BRAF` panel coverage), or `"Not assessed"`.
    - *MSI / MMR status (from `prissmm_pathology` reports with procedure/report date $\le T_0 + 30$d; sensitivity strictly $\le T_0$):* `"MSI-H / dMMR"` (`msi_high_any == "Yes"` or `mmr_result` deficient), `"MSS / pMMR"`, or `"Not tested / Indeterminate"`.
    - *Note on Baseline CEA:* Because serum CEA (`tumor_marker`: `tm_type == "CEA"` within $[-60, 0]$ days of $T_0$) frequently exhibits substantial missingness across institutions, baseline $\log_{10}(\text{CEA} + 1)$ will be audited for missingness in Phase 2: included in multiple imputation + PS if missingness is $< 50\%$, or evaluated in a dedicated CEA-adjusted sensitivity model if missingness is $\ge 50\%$.

---

## 5. Statistical Analysis Plan (Phase 3)

### 5.1 Baseline Description & Unadjusted Survival
- **Table 1:** Baseline characteristics stratified by 1L arm (`Chemo + Bev` vs. `Chemo Alone`), reporting counts/percentages and medians (IQR), alongside unweighted **standardized mean differences (SMDs)** via `{cobalt}`.
- **Unadjusted Kaplan-Meier Curves:** Left-truncated (delayed-entry) Kaplan-Meier curves (`survival::survfit(Surv(entry_days, rwpfs_days, rwpfs_status) ~ arm)`) with numbers at risk over time and median rwPFS (in months, `days / 30.4375`) + 95% CIs. (Note: when delayed entry leaves very small risk sets near $t = 0$, conditional survival / minimum risk-set display rules will be documented clearly.)

### 5.2 Missing Data Strategy
- Document exact missingness counts and proportions for every baseline covariate by treatment arm and institution.
- Structural `"Not tested / Not assessed"` categories for panel-dependent or selectively ordered clinical tests (MSI/MMR) are modeled explicitly as distinct clinical states, whereas missing demographic/clinical covariates (e.g., `crc_type == "Other"`/NA, `race_ethnicity == "Unknown"`/NA, tumor grade, or baseline CEA when $<50\%$ missing) are handled via **Multiple Imputation by Chained Equations (`{mice}`)** ($m = 20$ imputations), including the Nelson-Aalen cumulative hazard estimator and event indicator in the imputation model (White & Royston, *Stat Med* 2009).
- **Within-imputation propensity weighting:** Fit the PS model and weighted outcome model within each imputed dataset $j = 1, \dots, m$ and pool log-hazard ratios and robust standard errors using Rubin's rules. Compare directly against a **Complete-Case Analysis**.

### 5.3 Propensity Score Estimation, Weighting & Diagnostics
- Estimate $e(X_i) = P(\text{Arm}_i = \text{Chemo + Bev} \mid X_i)$ via logistic regression (`WeightIt::weightit()`).
- **Primary Weighting (Stabilized IPTW for ATE):**
  $$w_i^{\text{sIPTW}} = \begin{cases} \dfrac{P(A=1)}{e(X_i)} & \text{if } A_i = 1 \\ \dfrac{P(A=0)}{1 - e(X_i)} & \text{if } A_i = 0 \end{cases}$$
  - *Positivity & Extreme-Weight Rule:* Plot overlapping PS distributions by arm. Report minimum, median, IQR, 99th percentile, maximum weight, and Effective Sample Size ($\text{ESS} = (\sum w_i)^2 / \sum w_i^2$). If any stabilized weight exceeds $10$, apply symmetric 1st/99th percentile trimming as pre-specified stabilization and report both untrimmed and trimmed estimates.
- **Co-Primary / Equipoise Sensitivity Weighting (Overlap Weights for ATO):**
  $$w_i^{\text{OW}} \propto \begin{cases} 1 - e(X_i) & \text{if } A_i = 1 \\ e(X_i) & \text{if } A_i = 0 \end{cases}$$
- **Balance Acceptance Criterion:** Target post-weighting $|\text{SMD}| < 0.10$ across all pre-specified covariates, displayed in a publication-quality **Love plot** (`cobalt::love.plot()`).

### 5.4 Outcome Modeling & Proportional Hazards Assessment
- Fit weighted delayed-entry Cox proportional hazards models:
  `coxph(Surv(entry_days, rwpfs_days, rwpfs_status) ~ arm, weights = w, robust = TRUE, cluster = record_id)`
  reporting the adjusted Hazard Ratio (HR) and robust sandwich 95% CI. (If any residual post-weighting $|\text{SMD}| \ge 0.10$, additionally report a doubly robust covariate-augmented weighted Cox model.)
- **Proportional Hazards (PH) Check:** Evaluate scaled Schoenfeld residuals (`survival::cox.zph()`). If global or treatment-arm PH violation is detected ($p < 0.05$ or clear visual crossing of weighted KM curves), report **Restricted Mean Survival Time (RMST) differences** at $\tau = 12$ and $\tau = 24$ months alongside the Cox HR (and report RMST at 12 and 24 months as a supportive absolute-scale summary regardless).

### 5.5 Pre-Specified Sensitivity Analyses
1. **Unmeasured confounding quantification:** Compute the VanderWeele & Ding **E-value** (`{EValue}`) for both the point estimate and the 95% CI limit closest to the null ($\text{HR} = 1.0$), bench-marked against plausible confounding strengths of unmeasured ECOG performance status or surgical/bleeding contraindications.
2. **Estimator sensitivity:** Stabilized IPTW (ATE) vs. Overlap Weighting (ATO) vs. Complete-Case analysis.
3. **Left-truncation / entry sensitivity:**
   - Pre-$T_0$ NGS report subcohort (`dob_cpt_report_days <= T_0`, no delayed entry).
   - Pre-$T_0$ biopsy specimen subcohort (`dx_path_proc_cpt_days <= dx_reg_start_int`).
4. **Time-zero & regimen misclassification sensitivity:**
   - 28-day landmark analysis consolidating Cycle-2 bevacizumab additions within $[0, 28]$ days of $T_0$.
   - Strict Day-0 simultaneous drug start (`dx_drug_start_int_bev == dx_reg_start_int`) and strict `dx_reg_start_int >= 0`.
   - Doublet-only backbone restriction (excluding triplet `FOLFOXIRI`, and separate subgroup check in oxaliplatin doublets vs. irinotecan doublets).
5. **Endpoint & censoring sensitivity:**
   - ITT-analog uncensored-at-regimen-switch rwPFS (constructed from `prissmm_imaging`, `prissmm_md`, and `hybrid_death_int`, censored only at `dob_lastalive_int`).
   - Imaging-only rwPFS (`tt_pfs_i_g_days`, `pfs_i_g_status`).
   - Secondary endpoints: `rwOS` (`tt_os_g_days`, `os_g_status`) and `rwTTNT` (`ttnt_ca_seq_days`, `ttnt_ca_seq_status`).
6. **Structural & temporal heterogeneity sensitivity:**
   - Institution-stratified baseline hazard Cox model (`strata(institution)`) and leave-one-institution-out checks (`MSK`, `DFCI`, `VICC`).
   - Exclusion of earliest calendar years of 1L initiation (`year_t0 < 2015`, retaining `>= 2015` contemporaneous with active GENIE sequencing window).

*Any analysis added after committing this protocol will be explicitly labeled **Post Hoc**.*

---

## 6. Pipeline Validation Controls (Phase 4)

To verify that multi-table joins, delayed-entry survival time construction, and genomic/clinical coding recover established oncology biology before trusting the primary comparative estimate, the pipeline will execute and transparently report:

1. **Positive Control 1 — Stage at Diagnosis vs. Overall Survival (Full Index CRC Cohort):**
   - Compare `stage_dx == "Stage IV"` vs. `"Stage I"`, `"Stage II"`, `"Stage III"` on overall survival from diagnosis (`tt_os_dx_days`, `os_dx_status`) with delayed entry at `dx_cpt_rep_days` (adjusted for `age_dx`, `naaccr_sex_code`, `institution`).
   - *Expected direction:* Substantially higher mortality hazard in Stage IV ($\text{HR} \gg 2.0$).
2. **Positive Control 2 — *BRAF* V600E Mutation vs. rwOS and rwPFS (First-Line Metastatic CRC Cohort):**
   - Compare somatic `BRAF p.V600E` mutated vs. `BRAF` wild-type patients (restricted to panels covering `BRAF`) on 1L `rwOS` (`tt_os_g_days`, `os_g_status`) and `rwPFS` (`tt_pfs_i_or_m_g_days`, `pfs_i_or_m_g_status`) with delayed entry, adjusted for `age_t0`, `naaccr_sex_code`, `crc_type`, and `institution`.
   - *Expected direction:* Worse survival / higher hazard ($\text{HR} > 1.3$) for *BRAF* V600E, consistent with established mCRC clinical literature.
3. **Negative Control Exposure — Birth Month / Odd vs. Even Patient Record ID Parity (or Synonymous Passenger Mutation Status):**
   - Test an exposure known to have zero biological effect on 1L mCRC progression/survival: presence of **silent (`Variant_Classification == "Silent"`) somatic passenger variants** on panels of comparable size (adjusted for `cpt_seq_assay_id` and `institution`) against 1L `rwPFS`.
   - *Expected direction:* Null association ($\text{HR} \approx 1.0$, 95% CI spanning $1.0$). All control results will be reported transparently regardless of outcome.
