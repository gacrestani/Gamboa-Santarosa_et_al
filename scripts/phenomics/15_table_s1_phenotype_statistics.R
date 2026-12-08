# 15_table_s1_phenotype_statistics.R
# Purpose: Supplementary Table S1: for every term of every phenotype model, its
#          degrees of freedom, effect size and p-value. Each phenotype script is
#          sourced and its fitted model read, so the table matches the analyses.
# Inputs:  the nine phenotype workbooks, through scripts 01 to 11
# Outputs: results/supplementary_tables/S1_phenotype_statistics.csv
# Run:     Rscript scripts/phenomics/15_table_s1_phenotype_statistics.R
#
# `estimate` is the coefficient on the model's own scale (response units for
# linear models, the link scale for the GLM and Cox models); `ratio` is its
# exponentiated form: a hazard ratio (Cox) or odds ratio (binomial GLM).
# p-values are the Wald tests from summary(); every predictor is a two-level
# factor, so each term is a 1-df test. p-values below double-precision epsilon
# are floored to it and should be read as "< 2.2e-16".
#
# The mortality-rate rows come from a Cox model with standard errors clustered
# by population. Proportional hazards is violated, so each hazard ratio is an
# average over the whole lifespan.

suppressWarnings(suppressMessages({
  library(readxl)
  library(tidyverse)
  library(survival)
  library(broom)
  library(readr)
  library(ggpubr)
}))

options(scipen = 999)

# Predictor variables (used to strip factor-level suffixes off coefficient
# names) and the canonical term order for the output table.
CANON_VARS  <- c("Regime", "Ancestry", "Sex", "Infection")
TERM_LEVELS <- c("Regime", "Ancestry", "Sex",
                 "Regime:Ancestry", "Infection", "Regime:Infection")

# Map a raw coefficient name to its canonical term: strip each factor-level
# suffix (e.g. "RegimeO-type" -> "Regime") and re-order interaction parts into
# canonical order.
CanonicalTerm <- function(coef_name) {
  parts <- strsplit(coef_name, ":", fixed = TRUE)[[1]]
  mapped <- vapply(parts, function(p) {
    hit <- CANON_VARS[startsWith(p, CANON_VARS)]
    if (length(hit) != 1L) {
      stop("CanonicalTerm: cannot map coefficient part '", p,
           "' to exactly one predictor.")
    }
    hit
  }, character(1))
  mapped <- mapped[order(match(mapped, CANON_VARS))]
  paste(mapped, collapse = ":")
}

# Test label and effect-size (ratio) type for a fitted model.
ModelMeta <- function(model) {
  if (inherits(model, "coxph")) {
    return(list(test = "Cox Proportional-Hazards", ratio_type = "hazard ratio"))
  }
  if (inherits(model, "glm")) {
    fam <- model$family$family
    label <- switch(fam,
                    binomial = "GLM (binomial)",
                    poisson  = "GLM (poisson)",
                    paste0("GLM (", fam, ")"))
    ratio <- switch(fam,
                    binomial = "odds ratio",
                    poisson  = "rate ratio",
                    "rate ratio")
    return(list(test = label, ratio_type = ratio))
  }
  if (inherits(model, "lm")) {
    return(list(test = "Linear Model", ratio_type = NA_character_))
  }
  stop("ModelMeta: unsupported model class: ",
       paste(class(model), collapse = ", "))
}

# One tidy row per non-intercept term of `model`, tagged with `phenotype`.
TidyModelTerms <- function(model, phenotype) {
  meta <- ModelMeta(model)
  td   <- broom::tidy(model)
  td   <- td[td$term != "(Intercept)", , drop = FALSE]

  terms <- vapply(td$term, CanonicalTerm, character(1), USE.NAMES = FALSE)
  ratio <- if (is.na(meta$ratio_type)) NA_real_ else exp(td$estimate)

  tibble::tibble(
    phenotype  = phenotype,
    test       = meta$test,
    term       = terms,
    estimate   = td$estimate,
    ratio      = ratio,
    ratio_type = meta$ratio_type,
    df         = 1L,   # each term is a single-coefficient (two-level factor) Wald test
    p_value    = td$p.value
  )
}

# Source a phenotype script for its side effects (the fitted models it leaves in
# the global environment) while discarding its console output and swallowing its
# on-screen plots into a throwaway device.
SourceQuiet <- function(path) {
  dev_file <- tempfile(fileext = ".pdf")
  grDevices::pdf(dev_file)
  on.exit({ grDevices::dev.off(); unlink(dev_file) }, add = TRUE)
  invisible(utils::capture.output(
    suppressWarnings(suppressMessages(
      source(path, echo = FALSE, local = FALSE)
    ))
  ))
}

# --- Collect the fitted models ----------------------------------------------
# Snapshot each model immediately after its script is sourced: cox_model,
# lm_fit_longevity, and lm_fit_devtime are reused by the generation-12/14
# scripts, so sourcing everything first would overwrite the earlier fits.

SourceQuiet("scripts/phenomics/01_mortality_gen20.R")
m_mort <- cox_model

SourceQuiet("scripts/phenomics/02_longevity_gen20.R")
m_long <- lm_fit_longevity

SourceQuiet("scripts/phenomics/03_development_time_gen20.R")
m_dev <- lm_fit_devtime

SourceQuiet("scripts/phenomics/04_fecundity_gen20.R")
m_fec_daily <- lm_fit_fecundity
m_fec_early <- lm_fit_fecundity_early
m_fec_late  <- lm_fit_fecundity_late
m_fec_total <- lm_fit_fecundity_total

SourceQuiet("scripts/phenomics/05_immune_defense_gen22.R")
m_imm <- lm_fit_immune_defense

SourceQuiet("scripts/phenomics/06_body_weight_gen22.R")
m_wt <- lm_fit_weight

SourceQuiet("scripts/phenomics/07_starvation_resistance_gen22.R")
m_starv <- lm_fit_starvation

SourceQuiet("scripts/phenomics/08_desiccation_resistance_gen22.R")
m_des <- lm_fit_desiccation

SourceQuiet("scripts/phenomics/09_mortality_gen12.R")
m_mort12 <- cox_model

SourceQuiet("scripts/phenomics/10_longevity_gen12.R")
m_long12 <- lm_fit_longevity

SourceQuiet("scripts/phenomics/11_development_time_gen14.R")
m_dev14 <- lm_fit_devtime

# --- Assemble the table -----------------------------------------------------
models <- list(
  "Mortality rate"                   = m_mort,
  "Longevity"                        = m_long,
  "Development time"                 = m_dev,
  "Fecundity (daily average)"        = m_fec_daily,
  "Fecundity (early, days 1-21)"     = m_fec_early,
  "Fecundity (late, days 22+)"       = m_fec_late,
  "Fecundity (lifetime total)"       = m_fec_total,
  "Immune defense"                   = m_imm,
  "Weight"                           = m_wt,
  "Starvation resistance"            = m_starv,
  "Desiccation resistance"           = m_des,
  "Mortality rate (generation 12)"   = m_mort12,
  "Longevity (generation 12)"        = m_long12,
  "Development time (generation 14)" = m_dev14
)

pheno_levels <- names(models)

stat_table <- purrr::imap(models, ~ TidyModelTerms(.x, .y)) %>%
  bind_rows() %>%
  mutate(
    # Several Wald tests underflow below double-precision epsilon; floor them so
    # no cell reads as a literal 0 (report as "<2.2e-16", as R itself prints).
    p_value   = pmax(p_value, .Machine$double.eps),
    phenotype = factor(phenotype, levels = pheno_levels),
    term      = factor(term, levels = TERM_LEVELS)
  ) %>%
  arrange(phenotype, term) %>%
  mutate(across(c(phenotype, term), as.character))

# --- Sanity checks ----------------------------------------------------------
stopifnot(
  all(stat_table$term %in% TERM_LEVELS),
  all(stat_table$df == 1L),
  all(is.finite(stat_table$estimate)),
  all(stat_table$p_value >= .Machine$double.eps & stat_table$p_value <= 1),
  # immune defense is the only model carrying all six terms
  sum(stat_table$phenotype == "Immune defense") == 6L,
  # linear models have no ratio; Cox/GLM rows do
  all(is.na(stat_table$ratio[stat_table$test == "Linear Model"])),
  all(!is.na(stat_table$ratio[stat_table$test != "Linear Model"]))
)

# --- Round for output -------------------------------------------------------
# estimate and ratio to 4 decimal places; p-values to 4 significant figures so
# the many sub-1e-4 Wald tests keep their magnitude (e.g. 2.22e-16) instead of
# collapsing to 0.0000. Applied after the sanity checks so those still see the
# full-precision, unrounded values.
stat_table <- stat_table %>%
  mutate(
    estimate = round(estimate, 4),
    ratio    = round(ratio, 4),
    p_value  = signif(p_value, 4)
  )

# --- Write ------------------------------------------------------------------
dir.create("results/supplementary_tables", showWarnings = FALSE, recursive = TRUE)
write_csv(stat_table, "results/supplementary_tables/S1_phenotype_statistics.csv")

message("[13] Wrote results/supplementary_tables/S1_phenotype_statistics.csv (",
        nrow(stat_table), " term rows across ", length(models), " analyses)")
