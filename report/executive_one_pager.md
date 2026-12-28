# Executive One-Pager: Target Trial Emulation in Real-World Metastatic CRC

**Dataset:** AACR Project GENIE BPC (`CRC v2.0-public`, `syn39433168`; $N = 1,485$ across MSK, DFCI, VICC)  
**Pre-Registration:** Protocol & data map committed (`3b2ae4f`) **prior to data download**; 90 outcome columns programmatically blinded during schema audit (`878ad9b`).  
**Full Report:** [target_trial_crc_report.html](target_trial_crc_report.html) | **Protocol:** [../docs/protocol.md](../docs/protocol.md)

---

## 1. Bottom Line
In real-world EHR-genomic data, a **naive unadjusted comparison** makes adding first-line **bevacizumab** to metastatic colorectal cancer (mCRC) chemotherapy appear **spuriously harmful** ($\text{HR} = 1.46, p = 0.007$) because clinicians channeled patients with heavier multi-organ metastases and prior adjuvant oxaliplatin failure into bevacizumab-containing regimens. **Emulating a pre-specified target trial** (aligned time zero, delayed-entry risk sets for late NGS, multiple imputation, and propensity score weighting) **reverses this confounding artifact** ($\text{sIPTW HR} = 0.82$; doubly robust $\text{HR} = 0.72$; $+1.61$-month 12-month RMST gain), recovering point estimates closely aligned with the Phase III **NO16966** randomized trial benchmark ($\text{HR} = 0.83$), with appropriately wide confidence intervals reflecting sample size ($N = 382$).

## 2. Target Trial Design & Bias Architecture
- **Question & Arms:** Adults ($\ge 18$ y) with de novo Stage IV or recurrent metastatic CRC initiating non-trial 1L systemic `5-FU`/`capecitabine` + `oxaliplatin` and/or `irinotecan` **with bevacizumab** ($n = 123$) vs. **without bevacizumab** ($n = 259$; competing anti-EGFR/IO biologics and HAI floxuridine excluded).
- **Primary Endpoint:** PRISSMM-curated `rwPFS-I-or-M` from 1L start ($T_0$)—earliest of radiologist progression, medical oncologist progression, or all-cause death ($202$ events).
- **Immortal Time / Left Truncation:** Only $19.1\%$ had NGS *reports* returned $\le T_0$ (though $94.8\%$ had tumor *biopsies* collected $\le T_0$). Patients enter the risk set at $L_i = \max(0, T_{\text{NGS},i} - T_{0,i})$ (preventing pre-NGS immortal time, which otherwise inflated naive Stage IV median OS by $+12.4$ months).
- **Confounding Control:** $m = 20$ chained-equations imputations + logistic propensity score weighting across 16 pre-$T_0$ clinical, institutional, temporal, organ-metastasis, baseline CEA, and panel-aware genomic (*RAS*, *BRAF* V600E, MSI/MMR) covariates.

## 3. Headline Results vs. Phase III Trial Benchmark

| Analysis (`rwPFS`, $N = 382$, $202$ Events) | Max `\|SMD\|` | Median `rwPFS` (Bev vs. Chemo) | Hazard Ratio (95% CI) | 12-Mo RMST Diff (95% CI) |
|---|---:|---:|---:|---:|
| **Unadjusted Delayed-Entry Cox** *(confounded)* | `0.820` | `7.9` vs. `8.8` mo | **1.46** (1.11–1.93) | `-0.45` mo (-1.83 to +0.93) |
| **Primary: MI + Stabilized IPTW (ATE)** | `0.130` | **`9.6` vs. `7.2` mo** | **0.82** (0.47–1.43) | **`+1.61` mo** (-0.41 to +3.65) |
| **Doubly Robust (sIPTW + Covariate-Adj. Cox)** | `0.130` | — | **0.72** (0.50–1.03) | — |
| **Co-Primary: MI + Overlap Weights (ATO)** | **`0.000`** | `8.5` vs. `6.2` mo | **0.96** (0.69–1.34) | **`+1.49` mo** (-0.39 to +3.02) |
| *External RCT Reference: Phase III NO16966 ($N=1,401$)* | *Randomized* | *`9.4` vs. `8.0` mo* | ***0.83** (0.72–0.95)* | *—* |

*Note on Non-Proportional Hazards:* Weighted curves separate clearly during active 1L therapy (months 0–14) then converge around months 15–18 (Schoenfeld $p = 0.0026$), making 12-month RMST (`+1.49` to `+1.61` mo) a sharper summary of on-treatment progression delay than a single average HR.

## 4. Stress Tests & Pipeline Validation Controls
- **22 Pre-Specified Sensitivity & Secondary Checks:** Consistent direction across pre-$T_0$ biopsy specimens ($\text{HR} = 0.74$), 28-day landmark consolidating Cycle-2 bevacizumab starts ($\text{HR} = 0.86$), ITT-analog `rwPFS` uncensored at maintenance de-escalation ($\text{HR} = 0.87$, $N = 443$), imaging-only `rwPFS` ($\text{HR} = 0.85$), secondary `rwOS` ($\text{HR} = 0.90$), and `rwTTNT` ($\text{HR} = 0.85$).
- **Positive & Negative Controls:** Stage IV vs. I–III delayed-entry OS recovered **HR = 2.91** ($p = 1.4 \times 10^{-33}$); *BRAF* V600E recovered adverse OS direction (**HR = 1.39–1.53**), while our root-cause audit discovered why *BRAF* V600E `rwPFS` attenuated ($\text{HR} = 0.73\text{–}0.88$): **49.4% (38/77) of *BRAF* V600E mCRC patients progressed *before* NGS report return** (left-truncation survivor depletion). Negative controls (silent variants $\text{HR} = 0.81, p = 0.67$; Record ID parity $\text{HR} = 1.07, p = 0.63$) were cleanly null.

## 5. Limitations Stated Up Front
All results reflect **observational associations, not causal proof**: (1) **unmeasured confounders**—especially ECOG performance status, recent surgery/bleeding risk, and resection intent—are absent in `CRC v2.0-public` (point E-value $= 1.57$); (2) **modest public sample size** ($N = 382$) yields wide CIs and underpowered molecular subgroups; (3) **2014–2018 era** predates modern MSI-H immunotherapy and *BRAF*-targeted regimens; (4) **routine-care PRISSMM `rwPFS`** is noisier than fixed RECIST trial scans; and (5) **academic NGS survivor selection** depletes rapid early progressors.
