# 05_fit_models.R -- the four-step model-development workflow (Plan 2014)
#   (i)   fit a Poisson model
#   (ii)  test other densities
#   (iii) develop the structural model on lambda
#   (iv)  refine the interindividual variability (IIV) model
# glmmTMB estimates by maximum likelihood with the Laplace approximation,
# one of the methods recommended for count data. Results go to models/.
source("R/00_setup.R")
library(glmmTMB)

trial  <- read.csv("data/voc_dose_ranging_sim.csv")
run_in <- filter(trial, period == 0)
dir.create("models", showWarnings = FALSE)

ofv    <- function(fit) -2 * as.numeric(logLik(fit))      # objective function value
n_par  <- function(fit) attr(logLik(fit), "df")

# ---------------------------------------------------------------------------
# Steps (i) and (ii): untreated data only (the run-in), as Plan suggests
# ---------------------------------------------------------------------------
m1_pois <- glmmTMB(count ~ 1 + (1 | id), family = poisson,  data = run_in)
m2_nb   <- glmmTMB(count ~ 1 + (1 | id), family = nbinom2,  data = run_in)
m2_gp   <- glmmTMB(count ~ 1 + (1 | id), family = genpois,  data = run_in)
m2_zip  <- glmmTMB(count ~ 1 + (1 | id), family = poisson,  ziformula = ~ 1, data = run_in)

# ---------------------------------------------------------------------------
# Step (iii): structural model on lambda, all data, negative binomial
# ---------------------------------------------------------------------------
trial <- trial |> mutate(conc_lin = period * cavg / 1000)  # linear exposure term, per mg/L

m3 <- glmmTMB(count ~ period + (1 | id),            family = nbinom2, data = trial)
m4 <- glmmTMB(count ~ period + conc_lin + (1 | id), family = nbinom2, data = trial)

# Emax-type drug effect: log(lambda) contains -I_max * C / (IC50 + C).
# For a fixed IC50 this term is linear, so we fit over IC50 and keep the best value
# (profile likelihood). IC50 then counts as one extra estimated parameter.
fit_at_ic50 <- function(ic50, re = "(1 | id)", family = nbinom2) {
  d <- mutate(trial, drug_x = period * cavg / (ic50 + cavg))
  glmmTMB(as.formula(paste("count ~ period + drug_x +", re)), family = family, data = d)
}
best_ic50 <- function(re = "(1 | id)", family = nbinom2) {
  exp(optimize(function(l) ofv(fit_at_ic50(exp(l), re, family)),
               interval = log(c(5, 20000)), tol = 0.01)$minimum)
}

ic50_m5 <- best_ic50()
m5      <- fit_at_ic50(ic50_m5)

# ---------------------------------------------------------------------------
# Step (iv): IIV on the drug effect, first without, then with a correlation
# ---------------------------------------------------------------------------
ic50_m6 <- best_ic50("diag(1 + drug_x | id)")
m6      <- fit_at_ic50(ic50_m6, "diag(1 + drug_x | id)")
ic50_m7 <- best_ic50("(1 + drug_x | id)")
m7      <- fit_at_ic50(ic50_m7, "(1 + drug_x | id)")

# Step (iv) did not improve the fit enough (see the table), so M5 is the final model.
# The same final structure with a Poisson distribution, kept for the diagnostics
ic50_m5p <- best_ic50(family = poisson)
m5_pois  <- fit_at_ic50(ic50_m5p, family = poisson)

# ---------------------------------------------------------------------------
# The model table
# ---------------------------------------------------------------------------
lrt <- function(fit, ref, extra = 0, ref_extra = 0, boundary = FALSE) {
  d_ofv <- ofv(ref) - ofv(fit)
  df    <- (n_par(fit) + extra) - (n_par(ref) + ref_extra)
  p     <- pchisq(d_ofv, df, lower.tail = FALSE)
  if (boundary) p <- p / 2                       # variance or dispersion tested at zero
  c(d_ofv = d_ofv, df = df, p = p)
}
table_rows <- list(
  c(step = "(i)",   model = "M1", description = "Poisson, IIV on baseline (run-in data)",
    n_par = n_par(m1_pois),   ofv = ofv(m1_pois), vs = "",   d_ofv = NA, df = NA, p = NA),
  c(step = "(ii)",  model = "M2a", description = "Negative binomial",
    n_par = n_par(m2_nb), ofv = ofv(m2_nb), vs = "M1", lrt(m2_nb, m1_pois, boundary = TRUE)),
  c(step = "(ii)",  model = "M2b", description = "Generalized Poisson",
    n_par = n_par(m2_gp), ofv = ofv(m2_gp), vs = "M1", lrt(m2_gp, m1_pois, boundary = TRUE)),
  c(step = "(ii)",  model = "M2c", description = "Zero-inflated Poisson",
    n_par = n_par(m2_zip), ofv = ofv(m2_zip), vs = "M1", lrt(m2_zip, m1_pois, boundary = TRUE)),
  c(step = "(iii)", model = "M3", description = "NB + treatment-period (placebo) effect (all data)",
    n_par = n_par(m3), ofv = ofv(m3), vs = "",   d_ofv = NA, df = NA, p = NA),
  c(step = "(iii)", model = "M4", description = "M3 + drug effect, linear in concentration",
    n_par = n_par(m4), ofv = ofv(m4), vs = "M3", lrt(m4, m3)),
  c(step = "(iii)", model = "M5", description = "M3 + drug effect, Emax-type (IC50 estimated)",
    n_par = n_par(m5) + 1, ofv = ofv(m5), vs = "M3", lrt(m5, m3, extra = 1)),
  c(step = "(iv)",  model = "M6", description = "M5 + IIV on the drug effect",
    n_par = n_par(m6) + 1, ofv = ofv(m6), vs = "M5", lrt(m6, m5, 1, 1, boundary = TRUE)),
  c(step = "(iv)",  model = "M7", description = "M6 + correlation between the two random effects",
    n_par = n_par(m7) + 1, ofv = ofv(m7), vs = "M6", lrt(m7, m6, 1, 1))
)
model_table <- as.data.frame(do.call(rbind, table_rows)) |>
  mutate(across(c(n_par, ofv, d_ofv, df, p), as.numeric))
write.csv(model_table, "models/model_table.csv", row.names = FALSE)

# ---------------------------------------------------------------------------
# Things the figure scripts need: estimates, predictions, residuals, profile
# ---------------------------------------------------------------------------
estimates <- function(fit, ic50) {
  vc <- VarCorr(fit)$cond$id
  list(beta = fixef(fit)$cond, vcov = vcov(fit)$cond, omega = vc,
       theta = if (family(fit)$family == "nbinom2") sigma(fit) else Inf,
       ic50 = ic50, ranef = ranef(fit)$cond$id)
}
# AIC across the densities of step (ii), for reference
aic_densities <- sapply(list(Poisson = m1_pois, NB = m2_nb, GP = m2_gp, ZIP = m2_zip), AIC)

# Profile of the objective function over IC50 for the final model (M5).
# At each IC50 we also keep the other estimates and their covariance, which the
# dose-selection figure uses to propagate parameter uncertainty.
ic50_grid <- exp(seq(log(10), log(10000), length.out = 40))
profile_fits <- lapply(ic50_grid, fit_at_ic50)
profile <- tibble(ic50 = ic50_grid, ofv = sapply(profile_fits, ofv))
profile_estimates <- lapply(profile_fits, function(f) list(beta = fixef(f)$cond, vcov = vcov(f)$cond))

# Predictions (conditional on each patient's random effects) for the diagnostics
m0_all <- glmmTMB(count ~ 1 + (1 | id), family = nbinom2, data = trial)  # no time or drug effect
diag_data <- trial |>
  mutate(pred_m0  = fitted(m0_all),
         pred_nb  = fitted(m5),
         pred_poi = fitted(m5_pois))

saveRDS(list(model_table = model_table, aic_densities = aic_densities,
             run_in = run_in, m1 = estimates(m1_pois, NA), m2 = estimates(m2_nb, NA),
             final_nb = estimates(m5, ic50_m5), final_pois = estimates(m5_pois, ic50_m5p),
             theta_m0 = sigma(m0_all),
             ic50 = c(m5 = ic50_m5, m6 = ic50_m6, m7 = ic50_m7, m5_pois = ic50_m5p),
             profile = profile, profile_estimates = profile_estimates, diag_data = diag_data),
        "models/results.rds")

print(model_table, digits = 4)
print(round(aic_densities, 1))
cat("IC50 estimates (M5, M6, M7, M5 Poisson):", round(c(ic50_m5, ic50_m6, ic50_m7, ic50_m5p)), "\n")
print(summary(m5))
print(VarCorr(m7))
