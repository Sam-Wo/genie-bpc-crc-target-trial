# Target Trial Emulation on Real-World Metastatic Colorectal Cancer Data (AACR GENIE BPC)

A reproducible, end-to-end **real-world evidence (RWE) & clinical data science portfolio project** implementing **target trial emulation** on multi-table EHR-curated and next-generation sequencing (NGS) oncology data from the **AACR Project GENIE Biopharma Collaborative (BPC) Colorectal Cancer (`CRC v2.0-public`, `syn39433168`)** release ($N = 1,485$ patients across MSK, DFCI, and VICC).

> **Status:** **Complete (All 5 Phases Executed & Verified).** Pre-specified protocol committed prior to data download (`3b2ae4f`); reproducible one-command cohort, propensity-score survival/RMST pipeline, positive/negative validation controls, [Executive One-Pager](report/executive_one_pager.md), and self-contained Quarto report rendered (`report/target_trial_crc_report.html`).

---

## 1. Research Question

Among adults with metastatic colorectal adenocarcinoma (de novo Stage IV or distant recurrence after Stage I–III diagnosis) initiating first-line systemic fluoropyrimidine + oxaliplatin and/or irinotecan chemotherapy, is adding **bevacizumab** associated with different **real-world progression-free survival (`rwPFS`)** compared with backbone chemotherapy alone?

*(All estimates are interpreted strictly as adjusted observational associations under stated identifiability assumptions, never as definitive causal claims.)*

---

## 2. Headline Findings: Why Target Trial Emulation Matters

In real-world oncology records ($N = 382$ eligible risk-set patients; $n = 123$ `Chemo + Bevacizumab`, $n = 259$ `Chemo Alone`; $202$ `rwPFS` events), a naive unadjusted comparison makes bevacizumab appear **significantly harmful** because clinicians selectively prescribed bevacizumab to patients with heavier multi-organ metastatic burden ($\max |\text{SMD}| = 0.388$), prior adjuvant oxaliplatin failure requiring irinotecan switching ($\max |\text{SMD}| = 0.820$), and differing institutional pathways ($\max |\text{SMD}| = 0.587$).

Applying our pre-specified target trial protocol reverses this confounding artifact and recovers point estimates closely aligned with the pivotal Phase III **NO16966** FOLFOX/CAPOX $\pm$ bevacizumab randomized trial ($\text{HR} = 0.83$; median PFS $9.4$ vs. $8.0$ months), with appropriately wide confidence intervals reflecting sample size:

| Estimator (`rwPFS-I-or-M`, Delayed Entry) | Max Covariate `\|SMD\|` | Weighted Median `rwPFS` (Bev vs. Chemo) | Hazard Ratio (95% Robust CI) | 12-Month RMST Diff (95% CI) |
|---|---:|---:|---:|---:|
| **Unadjusted Delayed-Entry Benchmark** | `0.820` | `7.9` vs. `8.8` mo | **1.46** (1.11–1.93), $p = 0.007$ | `-0.45` mo (-1.83 to +0.93) |
| **Primary: MI ($m=20$) + Stabilized IPTW (ATE)** | `0.130` | **`9.6` vs. `7.2` mo** | **0.82** (0.47–1.43), $p = 0.48$ | **`+1.61` mo** (-0.41 to +3.65) |
| **Doubly Robust (sIPTW + Covariate-Adjusted Cox)** | `0.130` | — | **0.72** (0.50–1.03), $p = 0.070$ | — |
| **Co-Primary: MI ($m=20$) + Overlap Weights (ATO)** | **`0.000`** | `8.5` vs. `6.2` mo | **0.96** (0.69–1.34), $p = 0.83$ | **`+1.49` mo** (-0.39 to +3.02) |

### Key Methodological Highlights
- **Pre-Registration Audit Trail:** [docs/protocol.md](docs/protocol.md) and [docs/data_map.md](docs/data_map.md) were committed (`3b2ae4f`) **before** downloading patient-level data, and [scripts/01_build_data_map.R](scripts/01_build_data_map.R) programmatically stripped all 90 outcome/follow-up columns during schema verification (`878ad9b`).
- **Left Truncation / Immortal Time Prevention:** Only $19.1\%$ of 1L patients had their NGS *report* returned $\le T_0$ (though $94.8\%$ had their sequenced *biopsy* collected $\le T_0$). Risk-set delayed entry at $L_i = \max(0, T_{\text{NGS},i} - T_{0,i})$ prevented pre-sequencing immortal time (which otherwise inflated Stage IV median OS by $+12.4$ months!) without discarding $>80\%$ of the cohort.
- **Non-Proportional Hazards & RMST:** Schoenfeld residuals detected non-proportional hazards ($p = 0.0026$) due to strong on-treatment separation during months 0–14 followed by tail convergence around months 15–18 ([outputs/figures/km_weighted_rwpfs.png](outputs/figures/km_weighted_rwpfs.png)), motivating left-truncated weighted RMST differences at 12 and 24 months.
- **Pipeline Validation Controls & Root-Cause Diagnostic:**
  - *Positive Control 1 (Stage vs. OS, $N = 1,388$):* Stage IV vs. Stage I–III **HR = 2.91** (95% CI 2.45–3.46, $p = 1.4 \times 10^{-33}$), monotonic across Stages I–IV.
  - *Positive Control 2 (BRAF V600E):* Confirmed adverse mortality direction on OS (**HR = 1.39–1.53**), while diagnosing why `rwPFS` attenuated ($\text{HR} = 0.73\text{–}0.88$): **49.4% (38/77) of *BRAF* V600E mCRC patients progressed *before* their institutional NGS report returned**, empirically illustrating left-truncation survivor depletion of fulminant disease in genomic registries.
  - *Negative Controls:* Biologically inert exposures centered cleanly near the null (silent somatic variant carrier `rwPFS` **HR = 0.81**, $p = 0.67$; odd vs. even patient Record ID parity **HR = 1.07**, 95% CI 0.81–1.42, $p = 0.63$).
- **Limitations Stated Up Front:** Modest public sample size ($N = 382$), 2014–2018 historical treatment era, PRISSMM routine-care `rwPFS` vs. RECIST trial imaging, tertiary academic genomic selection, and residual unmeasured confounding (notably absent **ECOG performance status** and surgical/vascular contraindications; primary point E-value $= 1.57$).

---

## 3. Repository Structure

```text
├── docs/
│   ├── data_map.md                  # Verified 12-file relational schema, keys, row counts & panel coverage
│   └── protocol.md                  # Pre-specified target trial protocol & SAP (committed prior to data access)
├── scripts/
│   ├── _dependencies.R              # Package manifest pinned by renv
│   ├── 00_download_data.R           # Authenticated Synapse downloader (CRC v2.0-public, syn39433168)
│   ├── 01_build_data_map.R          # Programmatically outcome-blinded schema & feasibility verifier
│   ├── 02_build_cohort.R            # Multi-table cohort builder, CONSORT diagram & Table 1 (with SMDs)
│   ├── 03_run_analysis.R            # MI (m=20), sIPTW/OW weighting, left-truncated KM/Cox/RMST & 22 sensitivities
│   ├── 04_pipeline_controls.R       # Positive & negative validation controls + root-cause diagnostics
│   └── run_all.R                    # One-command end-to-end reproduction runner
├── report/
│   ├── target_trial_crc_report.qmd  # Quarto report source
│   └── target_trial_crc_report.html # Rendered self-contained HTML report
├── outputs/
│   ├── figures/                     # Publication-grade PNG plots (CONSORT, Love plot, PS overlap, KM, Forest, Controls)
│   └── tables/                      # Aggregate CSV & Markdown summary tables (zero patient-level data)
└── renv.lock                        # Pinned R 4.4.x package lockfile
```

---

## 4. How to Reproduce End-to-End (One Command)

### Step 1: Obtain Controlled-Access Synapse Credentials
**No patient-level data are redistributed in this repository.** The underlying dataset (`syn39433168`, AACR Project GENIE BPC `CRC v2.0-public`) is governed by the [AACR Project GENIE BPC Terms of Use](https://www.aacr.org/professionals/research/aacr-project-genie/bpc/crc-public-release/).

1. Create a [Synapse](https://www.synapse.org/) account and enable Two-Factor Authentication (2FA).
2. Request access on [`syn39433168`](https://www.synapse.org/#!Synapse:syn39433168) and complete the required AACR Project GENIE / Sage Bionetworks ACT access terms.
3. Generate a Synapse **Personal Access Token (PAT)** with `View` and `Download` permissions, and save it in a local `.Renviron` file in the repository root (excluded via `.gitignore`):
   ```text
   SYNAPSE_PAT=your_personal_access_token_here
   ```

### Step 2: Restore Pinned R Environment & Run Pipeline
Ensure **R ($\ge 4.4$)** and **Quarto** are installed, then run from the repository root:

```bash
Rscript -e "renv::restore(prompt = FALSE)"
Rscript scripts/run_all.R
```

`scripts/run_all.R` downloads `CRC v2.0-public` into gitignored `data/raw/`, rebuilds all derived cohorts, regenerates every table and figure under `outputs/`, and renders `report/target_trial_crc_report.html`.

---

## 5. License & Data Use Terms

All original code in this repository is licensed under the [MIT License](LICENSE). Access to and use of AACR Project GENIE BPC data remain strictly subject to the AACR Project GENIE BPC Terms of Use; only aggregate summary statistics and visualizations are committed here.
