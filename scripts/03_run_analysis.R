#!/usr/bin/env Rscript
# Phase 3: Pre-Specified Primary, Secondary & Sensitivity Survival Analyses
#
# Implements Section 5 of `docs/protocol.md` (committed in Phase 1 prior to
# outcome inspection). Any exploratory diagnostic added beyond the protocol is
# explicitly labeled "Post Hoc".
#
# Outputs (all aggregate / non-patient-level, safe for git):
#   - outputs/tables/missingness_summary.csv
#   - outputs/tables/ps_weight_diagnostics.csv
#   - outputs/tables/covariate_balance_smd.csv
#   - outputs/tables/primary_and_rmst_results.csv
#   - outputs/tables/sensitivity_analyses.csv
#   - outputs/tables/subgroup_molecular_results.csv
#   - outputs/tables/phase3_results_summary.md
#   - outputs/figures/km_unadjusted_rwpfs.png
#   - outputs/figures/ps_overlap_and_weights.png
#   - outputs/figures/love_plot_balance.png
#   - outputs/figures/km_weighted_rwpfs.png
#   - outputs/figures/sensitivity_forest_plot.png

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(survival)
  library(WeightIt)
  library(cobalt)
  library(mice)
  library(EValue)
  library(ggplot2)
  library(cowplot)
  library(splines)
})

set.seed(20260328)
DAYS_PER_MONTH <- 30.4375

coh_path  <- file.path("data", "derived", "analytic_cohort_primary.rds")
itt_path  <- file.path("data", "derived", "analytic_cohort_itt_riskset.rds")
lm28_path <- file.path("data", "derived", "analytic_cohort_landmark28.rds")

if (!all(file.exists(c(coh_path, itt_path, lm28_path)))) {
  stop("Derived cohort files missing. Run scripts/02_build_cohort.R first.", call. = FALSE)
}

dir.create(file.path("outputs", "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path("outputs", "figures"), recursive = TRUE, showWarnings = FALSE)

df_prim <- readRDS(coh_path)
df_itt  <- readRDS(itt_path)
df_lm28 <- readRDS(lm28_path)

prepare_analysis_vars <- function(df, entry_col = "entry_days", time_col = "tt_pfs_i_or_m_g_days", status_col = "pfs_i_or_m_g_status") {
  out <- df |>
    mutate(
      t_entry_days = .data[[entry_col]],
      t_exit_days  = .data[[time_col]],
      ev_status    = as.integer(.data[[status_col]]),
      t_entry_mos  = t_entry_days / DAYS_PER_MONTH,
      t_exit_mos   = t_exit_days / DAYS_PER_MONTH,
      arm_f        = factor(arm, levels = c("Chemo Alone", "Chemo + Bevacizumab")),
      sex_f        = factor(sex, levels = c("Female", "Male")),
      race_eth_f   = factor(race_eth_cat, levels = c("Non-Hispanic White", "Non-Hispanic Black", "Hispanic/Latinx", "AAAPI / Other")),
      inst_f       = factor(institution, levels = c("MSK", "DFCI", "VICC")),
      year_era_f   = factor(year_t0_era, levels = c("<=2014", "2015", "2016", ">=2017")),
      sidedness_f  = factor(tumor_sidedness, levels = c("Left colon", "Right colon", "Rectal")),
      met_pres_f   = factor(
        met_presentation,
        levels = c(
          "De novo Stage IV",
          "Recurrent (Stage I-III), no prior systemic therapy",
          "Recurrent (Stage I-III), prior adjuvant/neoadjuvant therapy"
        )
      ),
      backbone_f   = factor(
        backbone_class,
        levels = c(
          "Oxaliplatin doublet (FOLFOX/CAPOX)",
          "Irinotecan doublet (FOLFIRI/CAPIRI)",
          "Triplet (FOLFOXIRI)"
        )
      ),
      multi_organ_mets = as.integer(n_base_met_sites >= 2L),
      liver_mets_i     = as.integer(base_mets_liver),
      thorax_mets_i    = as.integer(base_mets_thorax),
      abdomen_mets_i   = as.integer(base_mets_abdomen),
      ras_f            = factor(ras_status, levels = c("RAS Wild-type", "RAS Mutated")),
      braf_f           = factor(braf_status, levels = c("BRAF Non-V600E / Wild-type", "BRAF V600E")),
      msi_f            = factor(msi_mmr_status, levels = c("MSS / pMMR", "MSI-H / dMMR", "Not tested / Indeterminate"))
    ) |>
    filter(!is.na(t_exit_days), !is.na(t_entry_days), t_exit_days > t_entry_days)

  # Compute left-truncated Nelson-Aalen cumulative hazard H0(T_i) for MI per White & Royston (2009)
  sf0 <- survival::survfit(Surv(t_entry_days, t_exit_days, ev_status) ~ 1, data = out)
  na_times <- c(0, sf0$time)
  na_cumhaz <- c(0, sf0$cumhaz)
  idx <- findInterval(out$t_exit_days, na_times)
  out$na_cumhaz <- na_cumhaz[pmax(1L, idx)]
  out
}

dat <- prepare_analysis_vars(df_prim)
message("Primary analytic cohort loaded: N = ", nrow(dat),
        " (Chemo + Bev: ", sum(dat$arm_num == 1L),
        ", Chemo Alone: ", sum(dat$arm_num == 0L),
        ", Total rwPFS events: ", sum(dat$ev_status == 1L), ")")

# ------------------------------------------------------------------------------
# 1. Missing Data Audit (Protocol Section 5.2)
# ------------------------------------------------------------------------------
message("=== 1. Auditing Covariate Missingness ===")
ps_vars_audit <- c(
  "age_t0", "sex_f", "race_eth_f", "inst_f", "year_era_f",
  "sidedness_f", "met_pres_f", "backbone_f",
  "liver_mets_i", "thorax_mets_i", "abdomen_mets_i", "multi_organ_mets",
  "ras_f", "braf_f", "msi_f", "log10_cea"
)

miss_tbl <- map_dfr(ps_vars_audit, function(v) {
  x <- dat[[v]]
  x_bev <- dat[[v]][dat$arm_num == 1L]
  x_chm <- dat[[v]][dat$arm_num == 0L]
  tibble(
    variable = v,
    n_missing_overall = sum(is.na(x)),
    pct_missing_overall = round(100 * mean(is.na(x)), 2),
    n_missing_bev = sum(is.na(x_bev)),
    pct_missing_bev = round(100 * mean(is.na(x_bev)), 2),
    n_missing_chemo = sum(is.na(x_chm)),
    pct_missing_chemo = round(100 * mean(is.na(x_chm)), 2)
  )
})
readr::write_csv(miss_tbl, file.path("outputs", "tables", "missingness_summary.csv"))
print(filter(miss_tbl, n_missing_overall > 0))

# ------------------------------------------------------------------------------
# 2. Unadjusted Left-Truncated Kaplan-Meier & Cox Model (Protocol Section 5.1)
# ------------------------------------------------------------------------------
message("=== 2. Fitting Unadjusted Left-Truncated Kaplan-Meier & Cox Models ===")

extract_km_median <- function(sf_obj) {
  tb <- summary(sf_obj)$table
  if (is.null(dim(tb))) tb <- matrix(tb, nrow = 1, dimnames = list("Overall", names(tb)))
  as_tibble(tb, rownames = "stratum") |>
    transmute(
      stratum = str_replace(stratum, "^.*=", ""),
      records = records,
      events  = events,
      median_mos = median,
      ci_low_mos = `0.95LCL`,
      ci_high_mos = `0.95UCL`
    )
}

plot_lt_km <- function(df_plot, weights_vec = NULL, title_txt, subtitle_txt, out_file, max_mos = 30) {
  if (is.null(weights_vec)) {
    sf <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ arm_f, data = df_plot)
  } else {
    df_tmp <- df_plot |> mutate(.w = weights_vec)
    sf <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ arm_f, data = df_tmp, weights = .w)
  }

  med_df <- extract_km_median(sf)

  # Step curve extraction
  strata_names <- names(sf$strata)
  strata_lens  <- sf$strata
  strata_vec   <- rep(str_replace(strata_names, "^arm_f=", ""), times = strata_lens)

  curve_df <- tibble(
    arm   = strata_vec,
    time  = sf$time,
    surv  = sf$surv,
    lower = coalesce(sf$lower, sf$surv),
    upper = coalesce(sf$upper, sf$surv)
  )
  # Prepend (0, 1) for each stratum
  init_df <- tibble(
    arm = unique(strata_vec),
    time = 0, surv = 1, lower = 1, upper = 1
  )
  curve_df <- bind_rows(init_df, curve_df) |>
    arrange(arm, time) |>
    filter(time <= max_mos) |>
    mutate(arm = factor(arm, levels = c("Chemo Alone", "Chemo + Bevacizumab")))

  # Numbers at risk at grid times (left-truncated risk sets naturally rise then fall)
  grid_t <- seq(0, max_mos, by = 3)
  sum_grid <- summary(sf, times = grid_t, extend = TRUE)
  risk_df <- tibble(
    arm = factor(str_replace(as.character(sum_grid$strata), "^arm_f=", ""),
                 levels = c("Chemo + Bevacizumab", "Chemo Alone")),
    time = sum_grid$time,
    n_risk = round(sum_grid$n.risk)
  )

  med_annot <- med_df |>
    mutate(
      lbl = sprintf("%s: median %.1f mo (95%% CI %.1f-%.1f)",
                    stratum, median_mos, ci_low_mos, ci_high_mos)
    ) |>
    pull(lbl) |>
    paste(collapse = "\n")

  pal <- c("Chemo Alone" = "#4A5568", "Chemo + Bevacizumab" = "#1F5AA6")

  p_top <- ggplot(curve_df, aes(x = time, y = surv, color = arm, fill = arm)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.14, color = NA, stat = "identity") +
    geom_step(linewidth = 0.95) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "#A0AEC0", linewidth = 0.4) +
    annotate("text", x = max_mos * 0.98, y = 0.95, label = med_annot,
             hjust = 1, vjust = 1, size = 3.25, color = "#1A202C", fontface = "bold", lineheight = 1.15) +
    scale_color_manual(values = pal, name = "First-Line Strategy") +
    scale_fill_manual(values = pal, guide = "none") +
    scale_x_continuous(breaks = grid_t, limits = c(0, max_mos)) +
    scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0, 1.02)) +
    labs(
      title = title_txt,
      subtitle = subtitle_txt,
      x = "Months Since First-Line Metastatic Therapy Initiation (T0)",
      y = "Real-World Progression-Free Survival"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid.minor = element_blank(),
      legend.position = "top",
      legend.title = element_text(face = "bold"),
      plot.title = element_text(face = "bold", size = 12.5),
      plot.subtitle = element_text(size = 9.5, color = "#4A5568")
    )

  risk_lbl_y <- if (is.null(weights_vec)) "Patients in Risk Set\n(Delayed Entry)" else "Weighted Risk Set\n(Delayed Entry)"

  p_bot <- ggplot(risk_df, aes(x = time, y = arm, label = n_risk, color = arm)) +
    geom_text(size = 3.3, fontface = "bold") +
    scale_color_manual(values = pal, guide = "none") +
    scale_x_continuous(breaks = grid_t, limits = c(0, max_mos)) +
    labs(x = NULL, y = risk_lbl_y) +
    theme_minimal(base_size = 10) +
    theme(
      plot.background = element_rect(fill = "white", color = NA),
      panel.grid = element_blank(),
      axis.text.x = element_blank(),
      axis.text.y = element_text(face = "bold", color = "#1A202C"),
      axis.title.y = element_text(size = 8.5, color = "#4A5568", face = "bold")
    )

  combined <- cowplot::plot_grid(p_top, p_bot, ncol = 1, align = "v", axis = "lr", rel_heights = c(4.2, 1.0))
  ggsave(out_file, combined, width = 9.5, height = 6.8, dpi = 300)
  med_df
}

med_unadj <- plot_lt_km(
  dat,
  weights_vec = NULL,
  title_txt = "Unadjusted Real-World Progression-Free Survival (Left-Truncated Kaplan-Meier)",
  subtitle_txt = "Primary risk-set cohort (N = 382); delayed entry at L_i = max(0, T_NGS - T_0) accounts for rising early risk sets",
  out_file = file.path("outputs", "figures", "km_unadjusted_rwpfs.png")
)
print(med_unadj)

cox_unadj <- survival::coxph(
  Surv(t_entry_days, t_exit_days, ev_status) ~ arm_num,
  data = dat, robust = TRUE, cluster = record_id
)

# ------------------------------------------------------------------------------
# 3. Multiple Imputation (m = 20) & Propensity Score Weighting (Protocol 5.2-5.4)
# ------------------------------------------------------------------------------
message("=== 3. Running Multiple Imputation (m = 20) + Propensity Score Weighting ===")

PS_FORMULA <- arm_num ~ splines::ns(age_t0, df = 2) + sex_f + race_eth_f + inst_f +
  year_era_f + sidedness_f + met_pres_f + backbone_f +
  liver_mets_i + thorax_mets_i + abdomen_mets_i + multi_organ_mets +
  ras_f + braf_f + msi_f + log10_cea

run_mi_ps_pipeline <- function(df_in, m_imp = 20L, ps_form = PS_FORMULA,
                               estimand_type = "ATE", trim_at = NULL,
                               extra_cox_rhs = "", doubly_robust = FALSE) {
  imp_vars <- c(
    "arm_num", "age_t0", "sex_f", "race_eth_f", "inst_f",
    "year_era_f", "sidedness_f", "met_pres_f", "backbone_f",
    "liver_mets_i", "thorax_mets_i", "abdomen_mets_i", "multi_organ_mets",
    "ras_f", "braf_f", "msi_f", "log10_cea",
    "ev_status", "na_cumhaz"
  )
  # Only keep variables that vary (>=2 distinct non-NA values) in subcohorts
  rhs_vars <- all.vars(ps_form)[-1]
  valid_rhs <- keep(rhs_vars, function(v) {
    vals <- na.omit(df_in[[v]])
    length(unique(vals)) >= 2
  })
  # Reconstruct clean formula for subcohorts (e.g., single-backbone or year >=2015 subsets)
  rhs_terms <- map_chr(valid_rhs, function(v) {
    if (v == "age_t0" && nrow(df_in) >= 120) "splines::ns(age_t0, df = 2)" else v
  })
  active_ps_form <- as.formula(paste("arm_num ~", paste(rhs_terms, collapse = " + ")))

  imp_sub <- df_in[, intersect(imp_vars, names(df_in)), drop = FALSE]
  has_any_na <- any(is.na(imp_sub[, valid_rhs, drop = FALSE]))

  if (has_any_na) {
    ini <- mice::mice(imp_sub, maxit = 0, printFlag = FALSE)
    meth <- ini$method
    # Prevent mice from touching complete variables
    for (nm in names(meth)) {
      if (!any(is.na(imp_sub[[nm]]))) meth[nm] <- ""
    }
    mids_obj <- mice::mice(imp_sub, m = m_imp, maxit = 10, method = meth, printFlag = FALSE, seed = 20260328)
    imp_list <- map(seq_len(m_imp), ~ {
      comp_j <- mice::complete(mids_obj, action = .x)
      out_j  <- df_in
      for (col_nm in names(comp_j)) out_j[[col_nm]] <- comp_j[[col_nm]]
      out_j
    })
  } else {
    imp_list <- list(df_in)
  }

  n_sets <- length(imp_list)
  betas <- numeric(n_sets)
  vars  <- numeric(n_sets)
  ps_mat <- matrix(NA_real_, nrow = nrow(df_in), ncol = n_sets)
  w_mat  <- matrix(NA_real_, nrow = nrow(df_in), ncol = n_sets)
  any_gt10 <- FALSE

  for (j in seq_len(n_sets)) {
    dj <- imp_list[[j]]
    w_obj <- WeightIt::weightit(
      active_ps_form,
      data = dj,
      method = "glm",
      estimand = estimand_type,
      stabilize = (estimand_type == "ATE")
    )
    wj <- w_obj$weights
    if (max(wj, na.rm = TRUE) > 10) any_gt10 <- TRUE
    if (!is.null(trim_at)) {
      q_bounds <- quantile(wj, probs = c(1 - trim_at, trim_at), na.rm = TRUE)
      wj <- pmin(pmax(wj, q_bounds[1]), q_bounds[2])
    }
    dj$.w <- wj
    ps_mat[, j] <- w_obj$ps
    w_mat[, j]  <- wj

    cox_rhs <- "arm_num"
    if (nzchar(extra_cox_rhs)) cox_rhs <- paste(cox_rhs, "+", extra_cox_rhs)
    if (doubly_robust) cox_rhs <- paste(cox_rhs, "+", paste(rhs_terms, collapse = " + "))
    cox_form <- as.formula(paste("Surv(t_entry_days, t_exit_days, ev_status) ~", cox_rhs))

    fit_j <- survival::coxph(cox_form, data = dj, weights = .w, robust = TRUE, cluster = record_id)
    betas[j] <- unname(coef(fit_j)["arm_num"])
    vars[j]  <- unname(vcov(fit_j)["arm_num", "arm_num"])
  }

  # Pool via Rubin's rules
  q_bar <- mean(betas)
  u_bar <- mean(vars)
  b_var <- if (n_sets > 1) var(betas) else 0
  t_var <- u_bar + (1 + 1 / n_sets) * b_var
  se_pool <- sqrt(t_var)
  z_val <- q_bar / se_pool
  p_val <- 2 * pnorm(-abs(z_val))

  avg_w  <- rowMeans(w_mat)
  avg_ps <- rowMeans(ps_mat)

  ess_bev   <- (sum(avg_w[df_in$arm_num == 1L])^2) / sum(avg_w[df_in$arm_num == 1L]^2)
  ess_chemo <- (sum(avg_w[df_in$arm_num == 0L])^2) / sum(avg_w[df_in$arm_num == 0L]^2)

  list(
    n_total   = nrow(df_in),
    n_bev     = sum(df_in$arm_num == 1L),
    n_chemo   = sum(df_in$arm_num == 0L),
    n_events  = sum(df_in$ev_status == 1L),
    log_hr    = q_bar,
    se_log_hr = se_pool,
    hr        = exp(q_bar),
    ci_low    = exp(q_bar - 1.96 * se_pool),
    ci_high   = exp(q_bar + 1.96 * se_pool),
    p_value   = p_val,
    avg_ps    = avg_ps,
    avg_w     = avg_w,
    w_mat     = w_mat,
    imp_list  = imp_list,
    active_ps_form = active_ps_form,
    any_weight_gt10 = any_gt10,
    max_avg_w = max(avg_w),
    min_avg_w = min(avg_w),
    ess_bev   = ess_bev,
    ess_chemo = ess_chemo
  )
}

res_siptw <- run_mi_ps_pipeline(dat, m_imp = 20L, estimand_type = "ATE", trim_at = NULL)
res_siptw_trim <- run_mi_ps_pipeline(dat, m_imp = 20L, estimand_type = "ATE", trim_at = 0.99)
res_ow    <- run_mi_ps_pipeline(dat, m_imp = 20L, estimand_type = "ATO", trim_at = NULL)

message(sprintf("Primary MI + sIPTW (ATE): HR = %.3f (95%% CI %.3f-%.3f, p = %.4f) | max avg weight = %.2f | any imp weight >10: %s",
                res_siptw$hr, res_siptw$ci_low, res_siptw$ci_high, res_siptw$p_value,
                res_siptw$max_avg_w, res_siptw$any_weight_gt10))
message(sprintf("Co-Primary MI + Overlap Weights (ATO): HR = %.3f (95%% CI %.3f-%.3f, p = %.4f)",
                res_ow$hr, res_ow$ci_low, res_ow$ci_high, res_ow$p_value))

# ------------------------------------------------------------------------------
# 4. Propensity Score Positivity, Weight Diagnostics & Balance Love Plot
# ------------------------------------------------------------------------------
message("=== 4. Generating Positivity, Weight Diagnostics & Covariate Balance Love Plot ===")

summarize_weights <- function(w_vec, arm_vec, label_str) {
  bind_rows(
    tibble(group = "Overall", w = w_vec),
    tibble(group = "Chemo + Bevacizumab", w = w_vec[arm_vec == 1L]),
    tibble(group = "Chemo Alone", w = w_vec[arm_vec == 0L])
  ) |>
    group_by(estimator = label_str, group) |>
    summarise(
      n = n(),
      ess = round((sum(w)^2) / sum(w^2), 1),
      mean_w = round(mean(w), 3),
      sd_w   = round(sd(w), 3),
      min_w  = round(min(w), 3),
      p25_w  = round(quantile(w, 0.25), 3),
      med_w  = round(median(w), 3),
      p75_w  = round(quantile(w, 0.75), 3),
      p99_w  = round(quantile(w, 0.99), 3),
      max_w  = round(max(w), 3),
      n_gt_10 = sum(w > 10),
      .groups = "drop"
    )
}

w_diag_tbl <- bind_rows(
  summarize_weights(res_siptw$avg_w, dat$arm_num, "Stabilized IPTW (ATE, Primary)"),
  summarize_weights(res_siptw_trim$avg_w, dat$arm_num, "Stabilized IPTW (1st/99th Trimmed)"),
  summarize_weights(res_ow$avg_w, dat$arm_num, "Overlap Weighting (ATO, Co-Primary)")
)
readr::write_csv(w_diag_tbl, file.path("outputs", "tables", "ps_weight_diagnostics.csv"))
print(w_diag_tbl, width = 140)

# Positivity & weight distribution plot
ps_plot_df <- tibble(
  arm = dat$arm_f,
  ps = res_siptw$avg_ps,
  w_siptw = res_siptw$avg_w,
  w_ow = res_ow$avg_w
)
pal_arm <- c("Chemo Alone" = "#4A5568", "Chemo + Bevacizumab" = "#1F5AA6")

p_ps <- ggplot(ps_plot_df, aes(x = ps, fill = arm, color = arm)) +
  geom_histogram(aes(y = after_stat(density)), bins = 24, alpha = 0.35, position = "identity", linewidth = 0.35) +
  geom_density(alpha = 0.12, linewidth = 0.85) +
  scale_fill_manual(values = pal_arm, name = "Observed Arm") +
  scale_color_manual(values = pal_arm, name = "Observed Arm") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
  labs(
    title = "A. Propensity Score Overlap Distribution",
    subtitle = sprintf("Predicted P(Chemo + Bevacizumab | X); range %.3f to %.3f across N = 382",
                       min(ps_plot_df$ps), max(ps_plot_df$ps)),
    x = "Estimated Propensity Score (Pooled Across 20 Imputations)",
    y = "Density"
  ) +
  theme_minimal(base_size = 10.5) +
  theme(legend.position = "top", plot.title = element_text(face = "bold"))

w_long_df <- ps_plot_df |>
  select(arm, `Stabilized IPTW (ATE)` = w_siptw, `Overlap Weights (ATO, scaled)` = w_ow) |>
  mutate(`Overlap Weights (ATO, scaled)` = `Overlap Weights (ATO, scaled)` / mean(`Overlap Weights (ATO, scaled)`)) |>
  pivot_longer(-arm, names_to = "scheme", values_to = "weight")

p_wt <- ggplot(w_long_df, aes(x = scheme, y = weight, fill = arm, color = arm)) +
  geom_boxplot(alpha = 0.35, outlier.size = 1.3, width = 0.55, position = position_dodge(width = 0.68)) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "#718096") +
  scale_fill_manual(values = pal_arm, guide = "none") +
  scale_color_manual(values = pal_arm, guide = "none") +
  labs(
    title = "B. Weight Distributions by Estimator & Arm",
    subtitle = sprintf("sIPTW ESS: Bev = %.1f, Chemo = %.1f (max = %.2f)\nOW ESS: Bev = %.1f, Chemo = %.1f",
                       res_siptw$ess_bev, res_siptw$ess_chemo, res_siptw$max_avg_w,
                       res_ow$ess_bev, res_ow$ess_chemo),
    x = NULL,
    y = "Normalized Analysis Weight"
  ) +
  theme_minimal(base_size = 10.5) +
  theme(plot.title = element_text(face = "bold"))

p_ps_comb <- cowplot::plot_grid(p_ps, p_wt, ncol = 2, rel_widths = c(1.15, 0.95)) +
  theme(plot.background = element_rect(fill = "white", color = NA))
ggsave(file.path("outputs", "figures", "ps_overlap_and_weights.png"), p_ps_comb, width = 11.5, height = 5.2, dpi = 300)

# Compute pooled covariate SMDs across all 20 imputations (Unweighted, sIPTW, Overlap Weighting)
bal_cov_names <- c(
  "age_t0", "sex_f", "race_eth_f", "inst_f", "year_era_f",
  "sidedness_f", "met_pres_f", "backbone_f",
  "liver_mets_i", "thorax_mets_i", "abdomen_mets_i", "multi_organ_mets",
  "ras_f", "braf_f", "msi_f", "log10_cea"
)

bal_across_imps <- map_dfr(seq_along(res_siptw$imp_list), function(j) {
  dj <- res_siptw$imp_list[[j]][, bal_cov_names]
  b_siptw <- cobalt::bal.tab(
    dj, treat = dat$arm_num, weights = res_siptw$w_mat[, j],
    un = TRUE, s.d.denom = "pooled", binary = "std", continuous = "std"
  )$Balance |>
    tibble::rownames_to_column("term") |>
    transmute(imp = j, term, smd_unw = Diff.Un, smd_siptw = Diff.Adj)

  b_ow <- cobalt::bal.tab(
    dj, treat = dat$arm_num, weights = res_ow$w_mat[, j],
    un = FALSE, s.d.denom = "pooled", binary = "std", continuous = "std"
  )$Balance |>
    tibble::rownames_to_column("term") |>
    transmute(imp = j, term, smd_ow = Diff.Adj)

  inner_join(b_siptw, b_ow, by = c("imp", "term"))
})

smd_summary <- bal_across_imps |>
  group_by(term) |>
  summarise(
    smd_unweighted = mean(smd_unw),
    smd_siptw      = mean(smd_siptw),
    max_abs_siptw  = max(abs(smd_siptw)),
    smd_ow         = mean(smd_ow),
    .groups = "drop"
  )

pretty_term <- function(t) {
  t |>
    str_replace("^age_t0$", "Age at 1L start (years)") |>
    str_replace("^sex_f_Male$", "Sex: Male") |>
    str_replace("^race_eth_f_", "Race/Ethnicity: ") |>
    str_replace("^inst_f_", "Institution: ") |>
    str_replace("^year_era_f_", "1L Calendar Year: ") |>
    str_replace("^sidedness_f_", "Primary Site: ") |>
    str_replace("^met_pres_f_", "Presentation: ") |>
    str_replace("^backbone_f_", "Backbone: ") |>
    str_replace("^liver_mets_i$", "Baseline Liver Metastasis") |>
    str_replace("^thorax_mets_i$", "Baseline Lung/Thorax Metastasis") |>
    str_replace("^abdomen_mets_i$", "Baseline Abdominal/Peritoneal Metastasis") |>
    str_replace("^multi_organ_mets$", "Baseline >=2 Metastatic Organ Regions") |>
    str_replace("^ras_f_RAS Mutated$", "Somatic RAS Mutated") |>
    str_replace("^braf_f_BRAF V600E$", "Somatic BRAF V600E") |>
    str_replace("^msi_f_", "MSI/MMR: ") |>
    str_replace("^log10_cea$", "Baseline log10(CEA + 1)")
}

smd_summary <- smd_summary |>
  mutate(label = pretty_term(term))
readr::write_csv(smd_summary, file.path("outputs", "tables", "covariate_balance_smd.csv"))
message(sprintf("Max |SMD| Unweighted = %.3f | Post-sIPTW = %.3f | Post-Overlap Weighting = %.3f",
                max(abs(smd_summary$smd_unweighted)),
                max(abs(smd_summary$smd_siptw)),
                max(abs(smd_summary$smd_ow))))

# If any post-sIPTW |SMD| >= 0.10 (or as pre-specified doubly robust check), run DR Cox as well
res_dr <- run_mi_ps_pipeline(dat, m_imp = 20L, estimand_type = "ATE", doubly_robust = TRUE)

# Love plot
love_df <- smd_summary |>
  mutate(order_val = abs(smd_unweighted)) |>
  arrange(order_val) |>
  mutate(label = factor(label, levels = unique(label))) |>
  select(label, `Unweighted` = smd_unweighted, `Stabilized IPTW (ATE)` = smd_siptw, `Overlap Weights (ATO)` = smd_ow) |>
  pivot_longer(-label, names_to = "Scheme", values_to = "SMD") |>
  mutate(
    abs_smd = abs(SMD),
    Scheme = factor(Scheme, levels = c("Unweighted", "Stabilized IPTW (ATE)", "Overlap Weights (ATO)"))
  )

p_love <- ggplot(love_df, aes(x = abs_smd, y = label, color = Scheme, shape = Scheme)) +
  geom_vline(xintercept = 0, color = "#2D3748", linewidth = 0.4) +
  geom_vline(xintercept = 0.10, linetype = "dashed", color = "#C53030", linewidth = 0.65) +
  geom_point(size = 2.85, alpha = 0.92) +
  scale_color_manual(values = c(
    "Unweighted" = "#C53030",
    "Stabilized IPTW (ATE)" = "#1F5AA6",
    "Overlap Weights (ATO)" = "#2F855A"
  )) +
  scale_shape_manual(values = c(16, 17, 15)) +
  scale_x_continuous(breaks = seq(0, 0.9, 0.1)) +
  labs(
    title = "Covariate Balance Before and After Propensity Score Weighting (Love Plot)",
    subtitle = sprintf("Pooled across m = 20 imputations (N = 382) | Dashed threshold: |SMD| = 0.10\nMax |SMD|: Unweighted = %.3f -> Stabilized IPTW = %.3f -> Overlap Weighting = %.3f",
                       max(abs(smd_summary$smd_unweighted)), max(abs(smd_summary$smd_siptw)), max(abs(smd_summary$smd_ow))),
    x = "Absolute Standardized Mean Difference (|SMD|)",
    y = NULL
  ) +
  theme_minimal(base_size = 10.5) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title.position = "plot",
    legend.position = "top",
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", size = 12),
    plot.subtitle = element_text(size = 9.2, color = "#4A5568"),
    axis.text.y = element_text(color = "#1A202C", size = 9.2)
  )
ggsave(file.path("outputs", "figures", "love_plot_balance.png"), p_love, width = 10.5, height = 8.2, dpi = 300)

# Weighted KM plot (Primary sIPTW)
med_siptw <- plot_lt_km(
  dat,
  weights_vec = res_siptw$avg_w,
  title_txt = "Propensity-Weighted Real-World Progression-Free Survival (Stabilized IPTW, ATE)",
  subtitle_txt = sprintf("Delayed-entry weighted Kaplan-Meier (N = 382) | Weighted Cox HR = %.2f (95%% CI %.2f-%.2f, p = %.3f)",
                         res_siptw$hr, res_siptw$ci_low, res_siptw$ci_high, res_siptw$p_value),
  out_file = file.path("outputs", "figures", "km_weighted_rwpfs.png")
)

# ------------------------------------------------------------------------------
# 5. Proportional Hazards Test & Left-Truncated Weighted RMST (12 & 24 Months)
# ------------------------------------------------------------------------------
message("=== 5. Checking Proportional Hazards & Computing Left-Truncated Weighted RMST ===")

cox_siptw_avg <- survival::coxph(
  Surv(t_entry_days, t_exit_days, ev_status) ~ arm_num,
  data = mutate(dat, .w = res_siptw$avg_w),
  weights = .w, robust = TRUE, cluster = record_id
)
zph_res <- survival::cox.zph(cox_siptw_avg)
ph_pval <- zph_res$table["arm_num", "p"]
message(sprintf("Schoenfeld residuals proportional-hazards test p-value = %.4f", ph_pval))

# Exact step-function integrator for left-truncated KM RMST at horizon tau (months)
integrate_surv_rmst <- function(time_vec, surv_vec, tau) {
  t_pts <- c(0, time_vec[time_vec < tau], tau)
  s_pts <- c(1, surv_vec[time_vec < tau])
  sum(diff(t_pts) * s_pts)
}

compute_lt_rmst_pair <- function(df_sub, w_vec = NULL, taus = c(12, 24)) {
  if (is.null(w_vec)) {
    sf0 <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ 1, data = filter(df_sub, arm_num == 0L))
    sf1 <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ 1, data = filter(df_sub, arm_num == 1L))
  } else {
    d0 <- filter(mutate(df_sub, .w = w_vec), arm_num == 0L)
    d1 <- filter(mutate(df_sub, .w = w_vec), arm_num == 1L)
    sf0 <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ 1, data = d0, weights = .w)
    sf1 <- survival::survfit(Surv(t_entry_mos, t_exit_mos, ev_status) ~ 1, data = d1, weights = .w)
  }
  map_dfr(taus, function(tau) {
    r0 <- integrate_surv_rmst(sf0$time, sf0$surv, tau)
    r1 <- integrate_surv_rmst(sf1$time, sf1$surv, tau)
    tibble(tau_mos = tau, rmst_bev = r1, rmst_chemo = r0, rmst_diff = r1 - r0)
  })
}

# Nonparametric bootstrap (B = 400) re-estimating PS weights + left-truncated KM
# on single representative completed dataset (mean/mode imputed or imp #1) for valid SEs
imp1_df <- res_siptw$imp_list[[1]]
rmst_pt_unw   <- compute_lt_rmst_pair(dat, w_vec = NULL)
rmst_pt_siptw <- compute_lt_rmst_pair(dat, w_vec = res_siptw$avg_w)
rmst_pt_ow    <- compute_lt_rmst_pair(dat, w_vec = res_ow$avg_w)

B_BOOT <- 400L
boot_rmst <- map_dfr(seq_len(B_BOOT), function(b) {
  idx_b <- sample.int(nrow(imp1_df), replace = TRUE)
  db <- imp1_df[idx_b, , drop = FALSE]
  wb_ate <- tryCatch(
    WeightIt::weightit(PS_FORMULA, data = db, method = "glm", estimand = "ATE", stabilize = TRUE)$weights,
    error = function(e) NULL
  )
  wb_ato <- tryCatch(
    WeightIt::weightit(PS_FORMULA, data = db, method = "glm", estimand = "ATO")$weights,
    error = function(e) NULL
  )
  if (is.null(wb_ate) || is.null(wb_ato)) return(NULL)
  bind_rows(
    compute_lt_rmst_pair(db, NULL) |> mutate(scheme = "Unadjusted", rep = b),
    compute_lt_rmst_pair(db, wb_ate) |> mutate(scheme = "Stabilized IPTW (ATE)", rep = b),
    compute_lt_rmst_pair(db, wb_ato) |> mutate(scheme = "Overlap Weighting (ATO)", rep = b)
  )
})

rmst_ci <- boot_rmst |>
  group_by(scheme, tau_mos) |>
  summarise(
    se_diff = sd(rmst_diff, na.rm = TRUE),
    ci_low_diff  = quantile(rmst_diff, 0.025, na.rm = TRUE),
    ci_high_diff = quantile(rmst_diff, 0.975, na.rm = TRUE),
    .groups = "drop"
  )

rmst_final <- bind_rows(
  mutate(rmst_pt_unw, scheme = "Unadjusted"),
  mutate(rmst_pt_siptw, scheme = "Stabilized IPTW (ATE)"),
  mutate(rmst_pt_ow, scheme = "Overlap Weighting (ATO)")
) |>
  left_join(rmst_ci, by = c("scheme", "tau_mos")) |>
  select(scheme, tau_mos, rmst_bev, rmst_chemo, rmst_diff, ci_low_diff, ci_high_diff, se_diff)
print(rmst_final)

# E-value computation for primary sIPTW & co-primary Overlap Weighting (Protocol Section 5.5 #1)
calc_evalue_hr <- function(hr, lo, hi) {
  ev_mat <- as.matrix(EValue::evalues.HR(est = hr, lo = lo, hi = hi, rare = FALSE))
  tibble(
    evalue_point = unname(ev_mat["E-values", "point"]),
    evalue_ci    = coalesce(unname(ev_mat["E-values", "lower"]), unname(ev_mat["E-values", "upper"]), 1.0)
  )
}
ev_siptw <- calc_evalue_hr(res_siptw$hr, res_siptw$ci_low, res_siptw$ci_high)
ev_ow    <- calc_evalue_hr(res_ow$hr, res_ow$ci_low, res_ow$ci_high)

primary_summary_tbl <- bind_rows(
  tibble(
    model = "Unadjusted Delayed-Entry Cox",
    n_total = nrow(dat), n_bev = sum(dat$arm_num == 1L), n_chemo = sum(dat$arm_num == 0L),
    n_events = sum(dat$ev_status == 1L),
    hr = exp(unname(coef(cox_unadj)[1])),
    ci_low = exp(unname(coef(cox_unadj)[1]) - 1.96 * sqrt(unname(vcov(cox_unadj)[1, 1]))),
    ci_high = exp(unname(coef(cox_unadj)[1]) + 1.96 * sqrt(unname(vcov(cox_unadj)[1, 1]))),
    p_value = summary(cox_unadj)$coefficients[1, "Pr(>|z|)"],
    ph_p_value = survival::cox.zph(cox_unadj)$table["arm_num", "p"],
    evalue_point = NA_real_, evalue_ci = NA_real_
  ),
  tibble(
    model = "Primary: MI (m=20) + Stabilized IPTW (ATE) Cox",
    n_total = res_siptw$n_total, n_bev = res_siptw$n_bev, n_chemo = res_siptw$n_chemo,
    n_events = res_siptw$n_events,
    hr = res_siptw$hr, ci_low = res_siptw$ci_low, ci_high = res_siptw$ci_high,
    p_value = res_siptw$p_value, ph_p_value = ph_pval,
    evalue_point = ev_siptw$evalue_point, evalue_ci = ev_siptw$evalue_ci
  ),
  tibble(
    model = "Co-Primary: MI (m=20) + Overlap Weighting (ATO) Cox",
    n_total = res_ow$n_total, n_bev = res_ow$n_bev, n_chemo = res_ow$n_chemo,
    n_events = res_ow$n_events,
    hr = res_ow$hr, ci_low = res_ow$ci_low, ci_high = res_ow$ci_high,
    p_value = res_ow$p_value, ph_p_value = NA_real_,
    evalue_point = ev_ow$evalue_point, evalue_ci = ev_ow$evalue_ci
  )
) |>
  left_join(
    rmst_final |>
      mutate(
        model = case_when(
          scheme == "Unadjusted" ~ "Unadjusted Delayed-Entry Cox",
          scheme == "Stabilized IPTW (ATE)" ~ "Primary: MI (m=20) + Stabilized IPTW (ATE) Cox",
          scheme == "Overlap Weighting (ATO)" ~ "Co-Primary: MI (m=20) + Overlap Weighting (ATO) Cox"
        )
      ) |>
      pivot_wider(
        id_cols = model,
        names_from = tau_mos,
        values_from = c(rmst_bev, rmst_chemo, rmst_diff, ci_low_diff, ci_high_diff),
        names_glue = "{.value}_{tau_mos}m"
      ),
    by = "model"
  )
readr::write_csv(primary_summary_tbl, file.path("outputs", "tables", "primary_and_rmst_results.csv"))

# ------------------------------------------------------------------------------
# 6. Pre-Specified Sensitivity Analyses & Secondary Endpoints (Protocol 5.5)
# ------------------------------------------------------------------------------
message("=== 6. Running All Pre-Specified Sensitivity & Secondary Endpoint Analyses ===")

pack_res <- function(category_str, label_str, res_obj) {
  tibble(
    category = category_str,
    analysis = label_str,
    n_total  = res_obj$n_total,
    n_bev    = res_obj$n_bev,
    n_chemo  = res_obj$n_chemo,
    n_events = res_obj$n_events,
    hr       = res_obj$hr,
    ci_low   = res_obj$ci_low,
    ci_high  = res_obj$ci_high,
    p_value  = res_obj$p_value
  )
}

# Complete-case subset
dat_cc <- dat |> filter(!is.na(race_eth_f), !is.na(sidedness_f), !is.na(log10_cea))

# Pre-T0 biopsy subset (N = 362)
dat_pre_bx <- dat |> filter(pre_t0_biopsy)

# Pre-T0 NGS report subset (N = 73; parsimonious core confounders to prevent small-sample overfitting + OW)
PS_PARSIMONIOUS <- arm_num ~ age_t0 + inst_f + sidedness_f + backbone_f + multi_organ_mets + ras_f
dat_pre_ngs <- dat |> filter(pre_t0_ngs)

# 28-day landmark cohort (N = 432)
dat_lm28 <- prepare_analysis_vars(
  df_lm28,
  entry_col = "entry_days_from_lm28",
  time_col = "tt_rwpfs_itt_lm28",
  status_col = "rwpfs_itt_status"
)

# Strict Day-0 drug start & strict post-metastasis reg start >= 0
dat_strict_d0 <- dat |>
  filter(bev_delay_days == 0, dx_reg_start_int >= met_anchor_dx_days)

# Doublet-only & backbone-specific cohorts
dat_doublet <- dat |> filter(backbone_class != "Triplet (FOLFOXIRI)")
dat_oxal    <- dat |> filter(backbone_class == "Oxaliplatin doublet (FOLFOX/CAPOX)")
dat_iri     <- dat |> filter(backbone_class == "Irinotecan doublet (FOLFIRI/CAPIRI)")

# Endpoint sensitivities:
# (a) ITT-analog uncensored-at-switch rwPFS on primary cohort (N = 382) AND full ITT risk set (N = 443)
dat_itt_prim <- prepare_analysis_vars(df_prim, "entry_days", "tt_rwpfs_itt_days", "rwpfs_itt_status")
dat_itt_full <- prepare_analysis_vars(df_itt,  "entry_days", "tt_rwpfs_itt_days", "rwpfs_itt_status")

# (b) Imaging-only rwPFS (tt_pfs_i_g_days)
dat_pfs_img  <- prepare_analysis_vars(df_prim, "entry_days", "tt_pfs_i_g_days", "pfs_i_g_status")

# (c) Secondary clinical endpoints: rwOS & rwTTNT (evaluated on primary cohort & full risk set)
dat_os_prim   <- prepare_analysis_vars(df_prim, "entry_days", "tt_os_g_days", "os_g_status")
dat_os_full   <- prepare_analysis_vars(df_itt,  "entry_days", "tt_os_g_days", "os_g_status")
dat_ttnt_prim <- prepare_analysis_vars(df_prim, "entry_days", "ttnt_ca_seq_days", "ttnt_ca_seq_status")

# Structural & temporal sensitivities
dat_yr2015  <- dat |> filter(year_t0 >= 2015L)
dat_no_msk  <- dat |> filter(institution != "MSK")
dat_no_dfci <- dat |> filter(institution != "DFCI")
dat_no_vicc <- dat |> filter(institution != "VICC")

sens_tbl <- bind_rows(
  tibble(
    category = "1. Primary & Benchmark",
    analysis = "Unadjusted Delayed-Entry Cox",
    n_total = nrow(dat), n_bev = sum(dat$arm_num == 1L), n_chemo = sum(dat$arm_num == 0L),
    n_events = sum(dat$ev_status == 1L),
    hr = primary_summary_tbl$hr[1], ci_low = primary_summary_tbl$ci_low[1],
    ci_high = primary_summary_tbl$ci_high[1], p_value = primary_summary_tbl$p_value[1]
  ),
  pack_res("1. Primary & Benchmark", "Primary: MI + Stabilized IPTW (ATE)", res_siptw),
  pack_res("1. Primary & Benchmark", "Co-Primary: MI + Overlap Weighting (ATO)", res_ow),

  pack_res("2. Weighting & Missing Data", "sIPTW Trimmed (1st/99th Percentile)", res_siptw_trim),
  pack_res("2. Weighting & Missing Data", "Doubly Robust (sIPTW + Covariate-Adjusted Cox)", res_dr),
  pack_res("2. Weighting & Missing Data", "Complete-Case + sIPTW (ATE)",
           run_mi_ps_pipeline(dat_cc, m_imp = 1L, estimand_type = "ATE")),
  pack_res("2. Weighting & Missing Data", "Complete-Case + Overlap Weighting (ATO)",
           run_mi_ps_pipeline(dat_cc, m_imp = 1L, estimand_type = "ATO")),

  pack_res("3. Left Truncation & Sequencing Timing", "Pre-T0 Biopsy Specimen Subcohort (sIPTW)",
           run_mi_ps_pipeline(dat_pre_bx, m_imp = 20L, estimand_type = "ATE")),
  pack_res("3. Left Truncation & Sequencing Timing", "Pre-T0 NGS Report Subcohort (L_i = 0, OW)",
           run_mi_ps_pipeline(dat_pre_ngs, m_imp = 20L, ps_form = PS_PARSIMONIOUS, estimand_type = "ATO")),

  pack_res("4. Time Zero & Regimen Rules", "28-Day Landmark Consolidating Cycle-2 Bev (sIPTW)",
           run_mi_ps_pipeline(dat_lm28, m_imp = 20L, estimand_type = "ATE")),
  pack_res("4. Time Zero & Regimen Rules", "Strict Day-0 Drug Start & dx_reg_start >= 0",
           run_mi_ps_pipeline(dat_strict_d0, m_imp = 20L, estimand_type = "ATE")),
  pack_res("4. Time Zero & Regimen Rules", "Doublet Backbones Only (Excl. Triplet FOLFOXIRI)",
           run_mi_ps_pipeline(dat_doublet, m_imp = 20L, estimand_type = "ATE")),
  pack_res("4. Time Zero & Regimen Rules", "Oxaliplatin Doublets Only (FOLFOX / CAPOX)",
           run_mi_ps_pipeline(dat_oxal, m_imp = 20L, estimand_type = "ATE")),
  pack_res("4. Time Zero & Regimen Rules", "Irinotecan Doublets Only (FOLFIRI / CAPIRI)",
           run_mi_ps_pipeline(dat_iri, m_imp = 20L, ps_form = PS_PARSIMONIOUS, estimand_type = "ATO")),

  pack_res("5. Endpoint & Censoring Definitions", "ITT-Analog Uncensored-at-Switch rwPFS (Primary N=382)",
           run_mi_ps_pipeline(dat_itt_prim, m_imp = 20L, estimand_type = "ATE")),
  pack_res("5. Endpoint & Censoring Definitions", "ITT-Analog Uncensored-at-Switch rwPFS (Full Risk Set N=443)",
           run_mi_ps_pipeline(dat_itt_full, m_imp = 20L, estimand_type = "ATE")),
  pack_res("5. Endpoint & Censoring Definitions", "Imaging-Only rwPFS (tt_pfs_i_g_days)",
           run_mi_ps_pipeline(dat_pfs_img, m_imp = 20L, estimand_type = "ATE")),

  pack_res("6. Structural & Era Heterogeneity", "Institution-Stratified Baseline Hazard Cox",
           run_mi_ps_pipeline(dat, m_imp = 20L, estimand_type = "ATE", extra_cox_rhs = "strata(inst_f)")),
  pack_res("6. Structural & Era Heterogeneity", "Exclude Earliest Calendar Years (1L Year >= 2015)",
           run_mi_ps_pipeline(dat_yr2015, m_imp = 20L, estimand_type = "ATE")),
  pack_res("6. Structural & Era Heterogeneity", "Leave-One-Center-Out: Exclude MSK (DFCI + VICC)",
           run_mi_ps_pipeline(dat_no_msk, m_imp = 20L, estimand_type = "ATE")),
  pack_res("6. Structural & Era Heterogeneity", "Leave-One-Center-Out: Exclude DFCI (MSK + VICC)",
           run_mi_ps_pipeline(dat_no_dfci, m_imp = 20L, estimand_type = "ATE")),
  pack_res("6. Structural & Era Heterogeneity", "Leave-One-Center-Out: Exclude VICC (MSK + DFCI)",
           run_mi_ps_pipeline(dat_no_vicc, m_imp = 20L, estimand_type = "ATE")),

  pack_res("7. Secondary Clinical Endpoints", "Secondary: Real-World Overall Survival (Primary N=382)",
           run_mi_ps_pipeline(dat_os_prim, m_imp = 20L, estimand_type = "ATE")),
  pack_res("7. Secondary Clinical Endpoints", "Secondary: Real-World Overall Survival (Full Risk Set N=443)",
           run_mi_ps_pipeline(dat_os_full, m_imp = 20L, estimand_type = "ATE")),
  pack_res("7. Secondary Clinical Endpoints", "Secondary: Real-World Time to Next Treatment (rwTTNT)",
           run_mi_ps_pipeline(dat_ttnt_prim, m_imp = 20L, estimand_type = "ATE"))
)

readr::write_csv(sens_tbl, file.path("outputs", "tables", "sensitivity_analyses.csv"))
print(select(sens_tbl, category, analysis, n_total, n_events, hr, ci_low, ci_high, p_value), n = 35, width = 140)

# ------------------------------------------------------------------------------
# 7. Secondary Exploratory Molecular Subgroups (Protocol Section 1)
# ------------------------------------------------------------------------------
message("=== 7. Running Exploratory Molecular Subgroup Analyses (RAS, BRAF, MSI/MMR) ===")

fit_weighted_subgroup <- function(df_base, w_vec, sub_var, sub_level, biomarker_name) {
  d_sub <- df_base |> mutate(.w = w_vec) |> filter(.data[[sub_var]] == sub_level)
  n_b <- sum(d_sub$arm_num == 1L)
  n_c <- sum(d_sub$arm_num == 0L)
  n_e <- sum(d_sub$ev_status == 1L)
  if (n_b < 5 || n_c < 5 || n_e < 10) {
    return(tibble(
      biomarker = biomarker_name, subgroup = sub_level,
      n_total = nrow(d_sub), n_bev = n_b, n_chemo = n_c, n_events = n_e,
      hr = NA_real_, ci_low = NA_real_, ci_high = NA_real_, p_value = NA_real_,
      p_interaction = NA_real_, note = "Underpowered (<5 per arm or <10 events)"
    ))
  }
  fit_s <- survival::coxph(
    Surv(t_entry_days, t_exit_days, ev_status) ~ arm_num,
    data = d_sub, weights = .w, robust = TRUE, cluster = record_id
  )
  b <- unname(coef(fit_s)[1])
  se <- sqrt(unname(vcov(fit_s)[1, 1]))

  # Interaction p-value from full weighted cohort
  d_int <- df_base |> mutate(.w = w_vec, .g = factor(.data[[sub_var]]))
  fit_int <- survival::coxph(
    Surv(t_entry_days, t_exit_days, ev_status) ~ arm_num * .g,
    data = d_int, weights = .w, robust = TRUE, cluster = record_id
  )
  fit_main <- survival::coxph(
    Surv(t_entry_days, t_exit_days, ev_status) ~ arm_num + .g,
    data = d_int, weights = .w, robust = TRUE, cluster = record_id
  )
  # Robust Wald test on interaction coefficients
  int_idx <- grep("^arm_num:", names(coef(fit_int)))
  b_int <- coef(fit_int)[int_idx]
  v_int <- vcov(fit_int)[int_idx, int_idx, drop = FALSE]
  wald_stat <- as.numeric(t(b_int) %*% solve(v_int) %*% b_int)
  p_int <- pchisq(wald_stat, df = length(int_idx), lower.tail = FALSE)

  tibble(
    biomarker = biomarker_name, subgroup = sub_level,
    n_total = nrow(d_sub), n_bev = n_b, n_chemo = n_c, n_events = n_e,
    hr = exp(b), ci_low = exp(b - 1.96 * se), ci_high = exp(b + 1.96 * se),
    p_value = 2 * pnorm(-abs(b / se)),
    p_interaction = p_int,
    note = if (nrow(d_sub) < 40) "Small subgroup; exploratory only" else "Exploratory subgroup"
  )
}

sub_tbl <- bind_rows(
  fit_weighted_subgroup(dat, res_siptw$avg_w, "ras_status", "RAS Wild-type", "Somatic RAS"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "ras_status", "RAS Mutated",   "Somatic RAS"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "braf_status", "BRAF Non-V600E / Wild-type", "Somatic BRAF V600E"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "braf_status", "BRAF V600E",                 "Somatic BRAF V600E"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "msi_mmr_status", "MSS / pMMR",                 "Pathology MSI/MMR"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "msi_mmr_status", "MSI-H / dMMR",               "Pathology MSI/MMR"),
  fit_weighted_subgroup(dat, res_siptw$avg_w, "msi_mmr_status", "Not tested / Indeterminate", "Pathology MSI/MMR")
)
readr::write_csv(sub_tbl, file.path("outputs", "tables", "subgroup_molecular_results.csv"))
print(sub_tbl, width = 140)

# ------------------------------------------------------------------------------
# 8. Comprehensive Sensitivity & Secondary Endpoint Forest Plot
# ------------------------------------------------------------------------------
message("=== 8. Plotting Comprehensive Sensitivity Forest Plot ===")

forest_df <- sens_tbl |>
  mutate(
    row_id = rev(row_number()),
    hr_lbl = sprintf("%.2f (%.2f-%.2f)", hr, ci_low, ci_high),
    n_lbl  = sprintf("N=%d (%d ev)", n_total, n_events),
    display_lbl = sprintf("%s  [%s]", analysis, n_lbl),
    is_primary = analysis %in% c("Primary: MI + Stabilized IPTW (ATE)", "Co-Primary: MI + Overlap Weighting (ATO)"),
    ci_low_plot  = pmax(ci_low, 0.25),
    ci_high_plot = pmin(ci_high, 2.80)
  ) |>
  mutate(display_lbl = factor(display_lbl, levels = rev(display_lbl)))

p_forest <- ggplot(forest_df, aes(x = hr, y = display_lbl, color = category)) +
  geom_vline(xintercept = 1.0, linetype = "dashed", color = "#1A202C", linewidth = 0.6) +
  geom_vline(xintercept = res_siptw$hr, linetype = "dotted", color = "#1F5AA6", linewidth = 0.55) +
  geom_errorbar(aes(xmin = ci_low_plot, xmax = ci_high_plot), orientation = "y", width = 0.24, linewidth = 0.65) +
  geom_point(aes(size = is_primary, shape = is_primary)) +
  geom_text(aes(x = 2.95, label = hr_lbl), hjust = 0, size = 3.0, color = "#1A202C", fontface = if_else(forest_df$is_primary, "bold", "plain")) +
  scale_x_log10(
    breaks = c(0.35, 0.5, 0.7, 1.0, 1.4, 2.0, 2.7),
    limits = c(0.25, 4.1)
  ) +
  scale_size_manual(values = c(`FALSE` = 2.3, `TRUE` = 3.4), guide = "none") +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 18), guide = "none") +
  scale_color_brewer(palette = "Dark2", name = "Analysis Group") +
  labs(
    title = "Primary, Secondary & Pre-Specified Sensitivity Analyses (Chemo + Bevacizumab vs. Chemo Alone)",
    subtitle = "Hazard Ratio < 1.0 favors Chemo + Bevacizumab; dotted blue vertical line marks primary MI + sIPTW estimate (HR = 0.82)",
    x = "Hazard Ratio (log scale, 95% robust CI)",
    y = NULL
  ) +
  theme_minimal(base_size = 10) +
  theme(
    plot.background = element_rect(fill = "white", color = NA),
    plot.title.position = "plot",
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 9),
    legend.text = element_text(size = 8.5),
    plot.title = element_text(face = "bold", size = 11.5),
    plot.subtitle = element_text(size = 9.2, color = "#4A5568"),
    axis.text.y = element_text(color = "#1A202C", size = 8.8)
  ) +
  guides(color = guide_legend(nrow = 3))

ggsave(file.path("outputs", "figures", "sensitivity_forest_plot.png"), p_forest, width = 12.8, height = 9.6, dpi = 300)

# ------------------------------------------------------------------------------
# 9. Write Concise Markdown Summary of Phase 3 Results
# ------------------------------------------------------------------------------
md_summary <- c(
  "# Phase 3 Results Summary: Primary, Secondary & Pre-Specified Sensitivity Analyses",
  "",
  "## 1. Primary & Co-Primary Comparative Estimates (`rwPFS-I-or-M`, $N = 382$, $202$ Events)",
  "",
  sprintf("- **Unadjusted Delayed-Entry KM Medians:** `Chemo + Bevacizumab` **%.1f mo** (95%% CI %.1f-%.1f) vs. `Chemo Alone` **%.1f mo** (95%% CI %.1f-%.1f)",
          med_unadj$median_mos[med_unadj$stratum == "Chemo + Bevacizumab"],
          med_unadj$ci_low_mos[med_unadj$stratum == "Chemo + Bevacizumab"],
          med_unadj$ci_high_mos[med_unadj$stratum == "Chemo + Bevacizumab"],
          med_unadj$median_mos[med_unadj$stratum == "Chemo Alone"],
          med_unadj$ci_low_mos[med_unadj$stratum == "Chemo Alone"],
          med_unadj$ci_high_mos[med_unadj$stratum == "Chemo Alone"]),
  sprintf("- **Stabilized IPTW Weighted KM Medians:** `Chemo + Bevacizumab` **%.1f mo** (95%% CI %.1f-%.1f) vs. `Chemo Alone` **%.1f mo** (95%% CI %.1f-%.1f)",
          med_siptw$median_mos[med_siptw$stratum == "Chemo + Bevacizumab"],
          med_siptw$ci_low_mos[med_siptw$stratum == "Chemo + Bevacizumab"],
          med_siptw$ci_high_mos[med_siptw$stratum == "Chemo + Bevacizumab"],
          med_siptw$median_mos[med_siptw$stratum == "Chemo Alone"],
          med_siptw$ci_low_mos[med_siptw$stratum == "Chemo Alone"],
          med_siptw$ci_high_mos[med_siptw$stratum == "Chemo Alone"]),
  sprintf("- **Unadjusted Delayed-Entry Cox:** HR = **%.2f** (95%% CI %.2f-%.2f, $p = %.4f$)",
          primary_summary_tbl$hr[1], primary_summary_tbl$ci_low[1], primary_summary_tbl$ci_high[1], primary_summary_tbl$p_value[1]),
  sprintf("- **Primary Analysis (MI $m=20$ + Stabilized IPTW [ATE]):** HR = **%.2f** (95%% CI %.2f-%.2f, $p = %.4f$) | Schoenfeld PH test $p = %.3f$",
          res_siptw$hr, res_siptw$ci_low, res_siptw$ci_high, res_siptw$p_value, ph_pval),
  sprintf("- **Co-Primary Analysis (MI $m=20$ + Overlap Weighting [ATO]):** HR = **%.2f** (95%% CI %.2f-%.2f, $p = %.4f$)",
          res_ow$hr, res_ow$ci_low, res_ow$ci_high, res_ow$p_value),
  sprintf("- **E-values for Unmeasured Confounding:** Primary sIPTW point E-value = **%.2f** (CI limit E-value = **%.2f**); Overlap Weighting point E-value = **%.2f** (CI limit E-value = **%.2f**).",
          ev_siptw$evalue_point, ev_siptw$evalue_ci, ev_ow$evalue_point, ev_ow$evalue_ci),
  "",
  "## 2. Propensity Score Positivity & Covariate Balance Diagnostics",
  sprintf("- **Max |SMD| across all pre-specified covariates:** Unweighted = **%.3f** -> Post-sIPTW = **%.3f** -> Post-Overlap Weighting = **%.3f**.",
          max(abs(smd_summary$smd_unweighted)), max(abs(smd_summary$smd_siptw)), max(abs(smd_summary$smd_ow))),
  sprintf("- **Effective Sample Size (ESS):** sIPTW ESS = **%.1f** (`Chemo + Bev`) & **%.1f** (`Chemo Alone`), max pooled weight = **%.2f**; Overlap Weighting ESS = **%.1f** & **%.1f**.",
          res_siptw$ess_bev, res_siptw$ess_chemo, res_siptw$max_avg_w, res_ow$ess_bev, res_ow$ess_chemo),
  "",
  "## 3. Left-Truncated Weighted RMST Differences (Months)",
  "| Estimator | 12-Month RMST Diff (Bev - Chemo) | 24-Month RMST Diff (Bev - Chemo) |",
  "|---|---:|---:|"
)

for (sch in c("Unadjusted", "Stabilized IPTW (ATE)", "Overlap Weighting (ATO)")) {
  r12 <- filter(rmst_final, scheme == sch, tau_mos == 12)
  r24 <- filter(rmst_final, scheme == sch, tau_mos == 24)
  md_summary <- c(
    md_summary,
    sprintf("| %s | %+.2f mo (95%% CI %+.2f to %+.2f) | %+.2f mo (95%% CI %+.2f to %+.2f) |",
            sch, r12$rmst_diff, r12$ci_low_diff, r12$ci_high_diff,
            r24$rmst_diff, r24$ci_low_diff, r24$ci_high_diff)
  )
}

writeLines(md_summary, file.path("outputs", "tables", "phase3_results_summary.md"))
message("\nPhase 3 complete. All pre-specified models, diagnostics, tables, and figures saved.")
