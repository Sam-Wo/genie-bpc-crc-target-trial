# Project package manifest for renv dependency discovery across all phases.
# Keeping explicit library() calls here ensures renv::snapshot() pins the full
# analysis toolchain starting in Phase 1.

library(genieBPC)
library(tidyverse)
library(survival)
library(survminer)
library(WeightIt)
library(cobalt)
library(mice)
library(EValue)
library(survRM2)
library(knitr)
library(rmarkdown)
