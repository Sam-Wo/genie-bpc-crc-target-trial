# Phase 3 Results Summary: Primary, Secondary & Pre-Specified Sensitivity Analyses

## 1. Primary & Co-Primary Comparative Estimates (`rwPFS-I-or-M`, $N = 382$, $202$ Events)

- **Unadjusted Delayed-Entry KM Medians:** `Chemo + Bevacizumab` **7.9 mo** (95% CI 6.8-9.6) vs. `Chemo Alone` **8.8 mo** (95% CI 7.4-10.6)
- **Stabilized IPTW Weighted KM Medians:** `Chemo + Bevacizumab` **9.6 mo** (95% CI 7.6-NA) vs. `Chemo Alone` **7.2 mo** (95% CI 4.5-9.3)
- **Unadjusted Delayed-Entry Cox:** HR = **1.46** (95% CI 1.11-1.93, $p = 0.0072$)
- **Primary Analysis (MI $m=20$ + Stabilized IPTW [ATE]):** HR = **0.82** (95% CI 0.47-1.43, $p = 0.4770$) | Schoenfeld PH test $p = 0.003$
- **Co-Primary Analysis (MI $m=20$ + Overlap Weighting [ATO]):** HR = **0.96** (95% CI 0.69-1.34, $p = 0.8309$)
- **E-values for Unmeasured Confounding:** Primary sIPTW point E-value = **1.57** (CI limit E-value = **1.00**); Overlap Weighting point E-value = **1.19** (CI limit E-value = **1.00**).

## 2. Propensity Score Positivity & Covariate Balance Diagnostics
- **Max |SMD| across all pre-specified covariates:** Unweighted = **0.820** -> Post-sIPTW = **0.130** -> Post-Overlap Weighting = **0.000**.
- **Effective Sample Size (ESS):** sIPTW ESS = **45.2** (`Chemo + Bev`) & **191.8** (`Chemo Alone`), max pooled weight = **11.16**; Overlap Weighting ESS = **100.5** & **148.1**.

## 3. Left-Truncated Weighted RMST Differences (Months)
| Estimator | 12-Month RMST Diff (Bev - Chemo) | 24-Month RMST Diff (Bev - Chemo) |
|---|---:|---:|
| Unadjusted | -0.45 mo (95% CI -1.83 to +0.93) | -2.54 mo (95% CI -4.74 to -0.25) |
| Stabilized IPTW (ATE) | +1.61 mo (95% CI -0.41 to +3.65) | +1.64 mo (95% CI -2.82 to +6.87) |
| Overlap Weighting (ATO) | +1.49 mo (95% CI -0.39 to +3.02) | +0.92 mo (95% CI -2.43 to +3.19) |
