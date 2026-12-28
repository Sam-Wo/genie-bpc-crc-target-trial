# Phase 4 Results Summary: Pre-Specified Pipeline Validation Controls

All pre-specified positive and negative controls from Section 6 of `docs/protocol.md` were executed on the exact multi-table delayed-entry pipeline built in Phases 2-3 and are reported below without selective filtering.

| Control Type | Specification | Cohort ($N$, Exposed, Events) | Adjusted HR (95% Robust CI) | $p$-value | Expected Direction |
|---|---|---|---|---:|---|
| Positive Control 1 (Stage vs. OS) | Stage IV vs. Stage I-III at Diagnosis (Delayed-Entry OS) | $N = 1388$ (exp $= 656$, ev $= 661$) | **2.91** (2.45-3.46) | <0.0001 | HR >> 2.0 (higher mortality) |
| Positive Control 1 (Stage vs. OS) | Stage II vs. Stage I at Diagnosis (Delayed-Entry OS) | $N = 1383$ (exp $= 207$, ev $= 658$) | **1.21** (0.76-1.94) | 0.4178 | HR > 1.0 (monotonic gradient) |
| Positive Control 1 (Stage vs. OS) | Stage III vs. Stage I at Diagnosis (Delayed-Entry OS) | $N = 1383$ (exp $= 433$, ev $= 658$) | **1.88** (1.23-2.86) | 0.0034 | HR > Stage II (monotonic gradient) |
| Positive Control 1 (Stage vs. OS) | Stage IV vs. Stage I at Diagnosis (Delayed-Entry OS) | $N = 1383$ (exp $= 656$, ev $= 658$) | **4.58** (3.04-6.89) | <0.0001 | HR >> 2.0 (highest mortality) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> 1L rwOS (Primary Cohort) | $N = 382$ (exp $= 21$, ev $= 169$) | **1.27** (0.56-2.87) | 0.5669 | HR > 1.3 (worse survival) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> 1L rwOS (Full 1L Risk Set) | $N = 443$ (exp $= 26$, ev $= 198$) | **1.53** (0.77-3.07) | 0.2281 | HR > 1.3 (worse survival) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> 1L Regimen rwPFS (Primary Cohort) | $N = 382$ (exp $= 21$, ev $= 202$) | **0.73** (0.32-1.68) | 0.4649 | HR > 1.3 (faster progression/death) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> 1L ITT-Analog rwPFS (Full 1L Risk Set) | $N = 443$ (exp $= 26$, ev $= 360$) | **0.88** (0.50-1.56) | 0.6582 | HR > 1.3 (faster progression/death) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> OS from Metastatic Dx [Post Hoc Full mCRC Check] | $N = 1204$ (exp $= 77$, ev $= 656$) | **1.39** (0.95-2.03) | 0.0911 | HR > 1.3 (worse survival) |
| Positive Control 2 (BRAF V600E) | BRAF V600E vs. Non-V600E/WT -> rwPFS from Metastatic Dx [Post Hoc Full mCRC Check] | $N = 474$ (exp $= 39$, ev $= 365$) | **0.83** (0.54-1.29) | 0.4172 | HR > 1.3 (faster progression/death) |
| Negative Control | Silent Somatic Variant Carrier -> 1L rwPFS (Pre-Specified, Panel + Center Adj.) | $N = 382$ (exp $= 8$, ev $= 202$) | **0.81** (0.31-2.13) | 0.6727 | HR ~ 1.0 (null expected) |
| Negative Control | Silent Somatic Variant Carrier -> 1L rwPFS (+ MSI/Age/Sex Adj., Post Hoc) | $N = 382$ (exp $= 8$, ev $= 202$) | **0.86** (0.32-2.28) | 0.7577 | HR ~ 1.0 (null expected) |
| Negative Control | Silent Somatic Variant Carrier -> 1L rwOS (Pre-Specified, Panel + Center Adj.) | $N = 382$ (exp $= 8$, ev $= 169$) | **2.17** (0.81-5.80) | 0.1209 | HR ~ 1.0 (null expected) |
| Negative Control | Odd vs. Even Patient Record ID Parity -> 1L rwPFS [Post Hoc High-Power Null Check] | $N = 382$ (exp $= 193$, ev $= 202$) | **1.07** (0.81-1.42) | 0.6272 | HR ~ 1.0 (null expected) |
