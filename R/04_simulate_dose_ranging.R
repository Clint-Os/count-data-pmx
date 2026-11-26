# 04_simulate_dose_ranging.R -- a hypothetical Phase 2 dose-ranging trial
# "Drug X" is an invented once-daily oral drug for sickle cell anemia.
# 200 patients: placebo, 10, 50 or 250 mg (50 per arm).
# 3-month untreated run-in (months -2, -1, 0), then 12 months of treatment.
# Outcome: number of vaso-occlusive crises (VOCs) per patient per month.
source("R/00_setup.R")
set.seed(2028)

n_per_arm <- 50
doses     <- c(0, 10, 50, 250)                # mg once daily
months    <- -2:12                            # run-in: -2 to 0; treatment: 1 to 12

# ---- pharmacokinetics: average steady-state concentration ----
cl_typ   <- 5                                 # clearance, L/h
omega_cl <- 0.3                               # between-patient SD of log(CL)

# ---- count model (log scale) ----
lambda0  <- 4.5 / 12                          # typical VOCs per month, untreated
omega    <- 0.6                               # between-patient SD of baseline (log scale)
placebo  <- log(0.85)                         # treatment-period (placebo) effect: -15%
i_max    <- 0.9                               # maximal drug effect on the log scale
ic50     <- 300                               # concentration for half of i_max, ng/mL
omega_i  <- 0.4                               # between-patient SD of the drug effect
omicron  <- 0.8                               # negative binomial overdispersion

patients <- tibble(
  id    = seq_len(4 * n_per_arm),
  dose  = rep(doses, each = n_per_arm),
  cl    = cl_typ * exp(rnorm(4 * n_per_arm, 0, omega_cl)),
  cavg  = dose * 1000 / (cl * 24),            # ng/mL
  eta   = rnorm(4 * n_per_arm, 0, omega),     # baseline random effect
  eta_i = rnorm(4 * n_per_arm, 0, omega_i)    # drug-effect random effect
)

trial <- patients |>
  crossing(month = months) |>
  mutate(
    period    = as.integer(month >= 1),                      # 1 = treatment period
    drug_x    = period * cavg / (ic50 + cavg),               # Emax-type exposure term
    log_lambda = log(lambda0) + eta + placebo * period - (i_max + eta_i) * drug_x,
    lambda    = exp(log_lambda),
    count     = rnbinom(n(), mu = lambda, size = 1 / omicron),
    arm       = factor(ifelse(dose == 0, "Placebo", paste(dose, "mg")),
                       levels = c("Placebo", "10 mg", "50 mg", "250 mg"))
  ) |>
  select(id, arm, dose, cavg, month, period, count) |>
  arrange(id, month)

write.csv(trial, "data/voc_dose_ranging_sim.csv", row.names = FALSE)

# Quick look: VOCs per patient-year in the run-in and in the treatment period
trial |>
  group_by(arm, period = ifelse(period == 1, "Treatment", "Run-in")) |>
  summarise(rate_per_year = 12 * mean(count), .groups = "drop") |>
  pivot_wider(names_from = period, values_from = rate_per_year)
