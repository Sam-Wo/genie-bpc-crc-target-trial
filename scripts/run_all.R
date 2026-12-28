#!/usr/bin/env Rscript
# Master One-Command Reproduction Pipeline
# Target Trial Emulation on AACR Project GENIE BPC Colorectal Cancer (CRC v2.0-public)
#
# Usage (from repository root, after setting SYNAPSE_PAT in .Renviron):
#   Rscript scripts/run_all.R
#
# Optional flags:
#   Rscript scripts/run_all.R --skip-download   # Skip Synapse pull if data/raw/CRC_v2.0 already exists

args <- commandArgs(trailingOnly = TRUE)
skip_download <- "--skip-download" %in% args

t_start <- Sys.time()
message("======================================================================")
message(" AACR GENIE BPC CRC v2.0-public Target Trial Emulation Pipeline")
message(" Started: ", format(t_start, "%Y-%m-%d %H:%M:%S %Z"))
message("======================================================================")

run_step <- function(step_title, script_path) {
  message("\n----------------------------------------------------------------------")
  message(">>> ", step_title, " (", script_path, ")")
  message("----------------------------------------------------------------------")
  t0 <- Sys.time()
  status <- system2(
    command = file.path(R.home("bin"), "Rscript"),
    args = script_path
  )
  if (status != 0L) {
    stop("Pipeline halted: ", script_path, " exited with status ", status, call. = FALSE)
  }
  elapsed <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)
  message("<<< Completed ", script_path, " in ", elapsed, "s")
}

raw_check_file <- file.path("data", "raw", "CRC_v2.0", "patient_level_dataset.csv")
if (!skip_download && !file.exists(raw_check_file)) {
  run_step("Step 0: Download CRC v2.0-public Release from Synapse", "scripts/00_download_data.R")
} else {
  message("\n>>> Raw Synapse files detected at data/raw/CRC_v2.0/ (skipping download; delete folder to force re-pull).")
}

run_step("Step 1: Outcome-Blinded Schema & Feasibility Audit", "scripts/01_build_data_map.R")
run_step("Step 2: Target Trial Cohort Construction, CONSORT & Table 1", "scripts/02_build_cohort.R")
run_step("Step 3: Primary PS-Weighted Survival, RMST & Sensitivity Analyses", "scripts/03_run_analysis.R")
run_step("Step 4: Positive & Negative Pipeline Validation Controls", "scripts/04_pipeline_controls.R")

# Step 5: Render Quarto Report
message("\n----------------------------------------------------------------------")
message(">>> Step 5: Rendering Quarto Report (report/target_trial_crc_report.qmd)")
message("----------------------------------------------------------------------")

find_quarto <- function() {
  q_path <- Sys.which("quarto")
  if (nzchar(q_path)) return(unname(q_path))
  candidates <- c(
    "C:/Program Files/Quarto/bin/quarto.exe",
    file.path(Sys.getenv("LOCALAPPDATA"), "Programs/Quarto/bin/quarto.exe"),
    "C:/Program Files/RStudio/resources/app/bin/quarto/bin/quarto.exe",
    "/usr/local/bin/quarto",
    "/opt/quarto/bin/quarto"
  )
  hit <- candidates[file.exists(candidates)]
  if (length(hit) > 0) return(hit[1])
  stop(
    "Quarto CLI not found on PATH or standard install locations. Install Quarto from https://quarto.org/ to render the report.",
    call. = FALSE
  )
}

quarto_bin <- find_quarto()
message("Using Quarto binary: ", quarto_bin)
Sys.setenv(QUARTO_R = R.home("bin"))

q_status <- system2(
  command = quarto_bin,
  args = c("render", "report/target_trial_crc_report.qmd")
)
if (q_status != 0L) {
  stop("Quarto rendering failed with exit status ", q_status, call. = FALSE)
}

q_status_1p <- system2(
  command = quarto_bin,
  args = c("render", "report/executive_one_pager.qmd")
)
if (q_status_1p != 0L) {
  stop("One-pager Quarto rendering failed with exit status ", q_status_1p, call. = FALSE)
}

total_mins <- round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 2)
message("\n======================================================================")
message(" Pipeline Complete in ", total_mins, " minutes!")
message(" Rendered Report: report/target_trial_crc_report.html")
message("======================================================================")
