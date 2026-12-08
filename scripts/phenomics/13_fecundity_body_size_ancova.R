# 13_fecundity_body_size_ancova.R
# Purpose: Does body size explain the regime difference in fecundity?
# Inputs:  fecundity_size_df from 04_fecundity_gen20.R
# Outputs: console only
# Run:     Rscript scripts/phenomics/13_fecundity_body_size_ancova.R
#
# Analysis of covariance on the population-level data assembled in
# 04_fecundity_gen20.R (fecundity_size_df): the female_weight term is the
# regime-adjusted (within-regime) effect of body size, and the Regime term is
# the regime difference after controlling for size. Comparing the Regime
# estimate with and without the covariate shows how much of the regime
# difference body size can absorb.
# Weight (Gen 22) and fecundity (Gen 20) come from different generations,
# so this is a population-level correlational analysis.

library(dplyr)

source("scripts/phenomics/04_fecundity_gen20.R")

metric_cols <- c(total = "total", rate = "rate", early = "rate_early",
                 late = "rate_late")

covariate_summary <- purrr::map_dfr(names(metric_cols), function(nm) {
  y <- fecundity_size_df[[metric_cols[nm]]]
  m_raw <- lm(y ~ Regime + Ancestry, data = fecundity_size_df)
  m_cov <- lm(y ~ female_weight + Regime + Ancestry, data = fecundity_size_df)
  b_raw <- coef(summary(m_raw))["RegimeO-type", ]
  b_cov <- coef(summary(m_cov))["RegimeO-type", ]
  w_cov <- coef(summary(m_cov))["female_weight", ]
  tibble(
    metric = nm,
    regime_raw = b_raw["Estimate"], p_regime_raw = b_raw["Pr(>|t|)"],
    regime_adj = b_cov["Estimate"], p_regime_adj = b_cov["Pr(>|t|)"],
    weight_slope = w_cov["Estimate"], p_weight = w_cov["Pr(>|t|)"],
    attenuation_pct = 100 * (1 - b_cov["Estimate"] / b_raw["Estimate"])
  )
})

print(covariate_summary)
