# Modeling Count Data in Pharmacometrics, Part 3: Building, Checking and Using a Count Model

*Part 3 of a three-part series based on Elodie Plan's tutorial "Modeling and Simulation of Count Data" (CPT: Pharmacometrics & Systems Pharmacology, 2014). Every figure is produced by R code you can run yourself: <https://github.com/Clint-Os/count-data-pmx>.*

**Series plan**

1. **Part 1:** data types, the hazard, the probability mass function, the Poisson model and its mean count function.
2. **Part 2:** what to do when the Poisson assumptions fail.
3. **Part 3 (this post):** the model-development workflow, diagnostics, simulation, and count models in drug development.

**After this post you should be able to**

- explain how a count model is estimated, and why the Laplace approximation is used rather than FOCE;
- follow the four-step workflow from a Poisson model to a final model, testing each step with the likelihood ratio test;
- compute and read Pearson and Anscombe residuals, and know the limits of each at low counts;
- build a visual predictive check for counts, and choose the statistic that targets the assumption you are checking;
- simulate counts with the two algorithms in the tutorial;
- use a count model to choose a dose and to size a trial.

---

## 1. From a model to a decision

Parts 1 and 2 built the pieces: a probability mass function (pmf) for the counts, a mean count λ that carries the pharmacology, random effects for differences between patients, and extensions for when the Poisson assumptions fail. This part puts them together the way an analyst does on a real dataset. We estimate the parameters, build the model step by step, check it, and then use it to answer two questions a drug developer asks: which dose, and how big a trial?

### The teaching dataset

We simulate a Phase 2 dose-ranging trial of **Drug X**, an invented once-daily oral drug for sickle cell anemia. It is not a real compound, and the trial is a teaching device.

- 200 patients, randomized to placebo, 10, 50 or 250 mg (50 per arm).
- A 3-month untreated run-in (months −2 to 0), then 12 months of treatment.
- Vaso-occlusive crises (VOCs) counted every month.

Each patient's average steady-state concentration follows from the dose and their clearance, CL, which varies between patients:

$$
C_i = \frac{\text{Dose}}{CL_i \times 24\ \text{h}}, \qquad CL_i = 5\ \text{L/h} \cdot e^{\eta_{CL,i}},\quad \eta_{CL,i} \sim N(0, 0.3^2) \qquad (1)
$$

The counts follow a negative binomial distribution (Part 2) with a mean count written on the log scale:

$$
\log \lambda_{ij} = \log\theta_0 + \eta_i + \theta_P\, T_j - \bigl(I_{\max} + \eta_{I,i}\bigr)\,\frac{C_i}{IC_{50} + C_i}\,T_j \qquad (2)
$$

- θ₀ is the typical untreated rate (0.375 crises per month, as throughout the series), and ηᵢ the patient's random effect (ω = 0.6).
- *T*ⱼ is 0 in the run-in and 1 during treatment, so θ_P is the placebo effect: a 15% reduction in every arm, from regression to the mean and trial participation.
- The drug term is an Emax-type function on the log scale. *I*max = 0.9 gives a maximal reduction of 1 − e^(−0.9) = 59%, and *IC*₅₀ = 300 ng/mL is the concentration giving half of that log-scale effect.
- η_I,i (SD 0.4) lets the drug effect differ between patients.
- The negative binomial overdispersion is *O* = 0.8.

We know every true value because we chose them. That lets us see what the workflow recovers and what it misses, which a real dataset never shows.

```r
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
```

---

## 2. How a count model is estimated

### The likelihood

A count model is a set of probabilities, so the observed data have a likelihood directly: the pmf evaluated at each observed count. For patient *i*, the counts are independent given that patient's random effects, and the random effects are unknown, so we average over them (Part 1, section 6):

$$
L_i(\boldsymbol\theta) = \int \prod_{j} P\bigl(Y_{ij} = y_{ij} \mid \boldsymbol\eta\bigr)\; \phi(\boldsymbol\eta;\, \mathbf 0, \boldsymbol\Omega)\; d\boldsymbol\eta,
\qquad \text{OFV} = -2 \sum_i \log L_i \qquad (3)
$$

Estimation minimizes the **objective function value (OFV)**, minus twice the log-likelihood. Minimizing −2 log L rather than maximizing L is numerically better behaved, and differences in OFV between nested models have a known distribution, which we use for testing.

### Approximating the integral

The integral in equation 3 has no closed form, and the estimation method is the choice of how to approximate it. The **Laplace approximation** replaces the integrand, on the log scale, by a quadratic around its peak η̂ᵢ. For one random effect, with *g*(η) the log of the integrand:

$$
\int e^{g(\eta)}\, d\eta \;\approx\; e^{g(\hat\eta)} \sqrt{\frac{2\pi}{-g''(\hat\eta)}} \qquad (4)
$$

It uses the height of the peak and its curvature, so it adapts to the shape of the count likelihood.

Plan is explicit about the alternatives. **FOCE**, the workhorse method in NONMEM for continuous data, linearizes the model around a normal residual error; count models have no such residual, and FOCE should not be used for them. Laplace in NONMEM, the stochastic approximation expectation-maximization algorithm (SAEM) in Monolix, and Gaussian quadrature in SAS were all evaluated and found appropriate (Plan et al., 2009; Savic and Lavielle, 2009). Bayesian estimation also works.

In R we use **glmmTMB**, which estimates by maximum likelihood with the Laplace approximation. It handles the Poisson, negative binomial, generalized Poisson and zero-inflated models from Part 2 within one function.

One limitation shapes the code below. glmmTMB fits models whose log mean is *linear* in the parameters, and the Emax term in equation 2 is not, because *IC*₅₀ sits in the denominator. For a fixed *IC*₅₀, though, the term *C*/(*IC*₅₀ + *C*) is just a known covariate. So we fit the model at many values of *IC*₅₀ and keep the one with the lowest OFV. This is a **profile likelihood**, and section 3 shows what it reveals. Dedicated pharmacometric software (NONMEM, Monolix, nlmixr2) estimates such parameters directly.

---

## 3. The model-development workflow

Exploring the data first (time courses, frequency histograms, mean–variance and lag plots, as in Parts 1 and 2) tells you what the model will need. After that, Plan describes a consistent sequence of four steps.

![Figure 16: the model-development workflow for count data](../figures/fig16_workflow.png)

*Figure 16. The four steps, each evaluated before moving on, and what the finished model is for.*

The whole sequence is one script:

```r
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
```

The result is a table of nested models. Read it from top to bottom; each row is tested against the row named in "vs".

| Step | Model | Description | Parameters | OFV | ΔOFV | p |
|---|---|---|---|---|---|---|
| (i) | M1 | Poisson, IIV on baseline (run-in data) | 2 | 1099.8 | | |
| (ii) | M2a | Negative binomial | 3 | 1089.5 | 10.3 vs M1 | < 0.001 |
| (ii) | M2b | Generalized Poisson | 3 | 1087.4 | 12.4 vs M1 | < 0.001 |
| (ii) | M2c | Zero-inflated Poisson | 3 | 1089.3 | 10.5 vs M1 | < 0.001 |
| (iii) | M3 | NB + placebo effect (all data) | 4 | 4150.7 | | |
| (iii) | M4 | M3 + drug effect, linear in concentration | 5 | 4136.8 | 13.9 vs M3 | < 0.001 |
| (iii) | M5 | M3 + drug effect, Emax-type | 6 | 4131.2 | 19.5 vs M3 | < 0.001 |
| (iv) | M6 | M5 + IIV on the drug effect | 7 | 4129.3 | 2.0 vs M5 | 0.08 |
| (iv) | M7 | M6 + correlation between random effects | 8 | 4128.6 | 0.7 vs M6 | 0.41 |

### The likelihood ratio test

Because each richer model contains the simpler one, twice the difference in log-likelihood follows a chi-square distribution:

$$
\Delta\text{OFV} = \text{OFV}_{\text{simple}} - \text{OFV}_{\text{rich}} \;\sim\; \chi^2_{\,df} \qquad (5)
$$

where *df* is the number of extra parameters. A drop of 3.84 corresponds to p = 0.05 for one parameter. Count models suit this test well because, as Part 2 showed, nearly every model in the family nests the Poisson.

One technical point applies to M2a, M2c and M6. Each tests a parameter whose "no effect" value lies on the edge of its allowed range: a variance or a dispersion cannot be negative. The test statistic then follows a 50:50 mixture of χ²₀ and χ²₁, and the correct p-value is half the usual one. The table uses the halved values.

### Steps (i) and (ii): the distribution, on untreated data

Plan recommends doing the first two steps on untreated patients only, where no drug effect can be mistaken for something else. Our run-in gives 600 untreated patient-months.

All three alternatives beat the Poisson model by 10 to 12 OFV points, so the data are overdispersed. Figure 17a shows where: the Poisson model predicts too few crisis-free months and too many months with exactly one crisis.

Which alternative? The generalized Poisson has the lowest OFV, 2 points below the negative binomial, with the same number of parameters. The data were simulated from a negative binomial, so the "wrong" distribution fits best. Three months per patient cannot tell the overdispersion mechanisms apart. We carry the negative binomial forward because its extra parameter has a clinical reading (month-to-month fluctuation within a patient, Part 2) and it is the conventional choice for crisis rates. The generalized Poisson would be an equally defensible choice, and a sensitivity analysis with it would be good practice.

![Figure 17: observed and predicted run-in count frequencies, and the profile likelihood for IC50](../figures/fig17_densities_and_profile.png)

*Figure 17. (a) Observed frequencies (bars) against the 95% prediction interval from each model. (b) How much the OFV rises as IC50 moves away from its best value; the shaded range is the 95% confidence interval.*

```r
# Figure 17 -- step (ii): which density? and step (iii): estimating IC50 by profiling
source("R/00_setup.R")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res    <- readRDS("models/results.rds")
run_in <- res$run_in
set.seed(17)

# (a) observed vs predicted frequencies of run-in monthly counts
categories <- function(y) factor(pmin(y, 3), levels = 0:3, labels = c("0", "1", "2", "3+"))
simulate_run_in <- function(est, n_rep = 1000) {
  ids <- unique(run_in$id); row <- match(run_in$id, ids)
  sapply(seq_len(n_rep), function(r) {
    mu <- exp(est$beta["(Intercept)"] + rnorm(length(ids), 0, sqrt(est$omega[1, 1]))[row])
    y  <- if (is.finite(est$theta)) rnbinom(length(mu), mu = mu, size = est$theta) else rpois(length(mu), mu)
    prop.table(table(categories(y)))
  })
}
pred <- bind_rows(
  lapply(list(Poisson = res$m1, `Negative binomial` = res$m2), function(est) {
    s <- simulate_run_in(est)
    tibble(n = levels(categories(0)), median = apply(s, 1, median),
           lo = apply(s, 1, quantile, 0.025), hi = apply(s, 1, quantile, 0.975))
  }), .id = "model")
observed <- tibble(n = levels(categories(0)), obs = as.numeric(prop.table(table(categories(run_in$count)))))

p_dens <- ggplot(pred, aes(n, median, colour = model)) +
  geom_col(data = observed, aes(n, obs), inherit.aes = FALSE, fill = "#d9d8d3", width = 0.7) +
  geom_pointrange(aes(ymin = lo, ymax = hi), position = position_dodge(width = 0.5), size = 0.3) +
  scale_colour_manual(values = c(Poisson = col_placebo, `Negative binomial` = col_hu),
                      breaks = c("Poisson", "Negative binomial")) +
  scale_y_sqrt(breaks = c(0.01, 0.05, 0.1, 0.25, 0.5, 0.75)) +
  labs(title = "(a) Step (ii): run-in counts",
       subtitle = "Grey bars: observed. Points and lines: model median and 95% PI",
       x = "VOCs in a month", y = "Proportion (square-root scale)") +
  theme(legend.direction = "vertical")

# (b) profile likelihood for IC50 in the final model
prof <- res$profile |> mutate(d_ofv = ofv - min(ofv))
fine <- tibble(ic50 = exp(seq(log(min(prof$ic50)), log(max(prof$ic50)), length.out = 2000))) |>
  mutate(d_ofv = approx(log(prof$ic50), prof$d_ofv, log(ic50))$y)
inside <- fine$ic50[fine$d_ofv <= qchisq(0.95, 1)]
ci <- range(inside)

p_prof <- ggplot(prof, aes(ic50, d_ofv)) +
  annotate("rect", xmin = ci[1], xmax = ci[2], ymin = -Inf, ymax = Inf, fill = col_hu, alpha = 0.10) +
  geom_hline(yintercept = qchisq(0.95, 1), linetype = "dashed", colour = col_muted) +
  geom_vline(xintercept = 300, linetype = "dotted", colour = col_ink) +
  geom_line(colour = col_hu, linewidth = 0.8) +
  geom_point(colour = col_hu, size = 1.2) +
  annotate("text", x = 300, y = 9.2, label = "value used in\nthe simulation", hjust = -0.08,
           size = 3, colour = col_ink, lineheight = 0.9) +
  annotate("text", x = 40, y = qchisq(0.95, 1) + 0.45, label = "3.84", size = 3, colour = col_muted, hjust = 0) +
  scale_x_log10(breaks = c(30, 100, 300, 1000, 3000)) +
  coord_cartesian(ylim = c(0, 10)) +
  labs(title = "(b) Step (iii): profile likelihood for IC50",
       subtitle = sprintf("Estimate %.0f ng/mL, 95%% CI %.0f to %.0f (shaded)",
                          res$ic50["m5"], ci[1], ci[2]),
       x = "IC50 (ng/mL, log scale)", y = "Increase in OFV from the minimum")

save_fig(p_dens + p_prof, "fig17_densities_and_profile.png", width = 10.5, height = 4.6)
print(left_join(observed, pred, by = "n"), n = 20)
cat("IC50 95% CI:", round(ci), "\n")
```

### Step (iii): the structural model on λ

Now all 3,000 observations. M3 adds the placebo effect, the change between run-in and treatment that applies to every arm. M4 adds a drug effect that is linear in concentration on the log scale (ΔOFV 13.9). M5 replaces it with the Emax-type function of equation 2. M5 has one more parameter than M4, *IC*₅₀, and lowers the OFV by a further 5.6, so the data support a curve that flattens at high concentrations.

The profile in Figure 17b shows how the OFV changes as *IC*₅₀ moves. The minimum is at 220 ng/mL, close to the 300 used in the simulation. The 95% confidence interval is the range where the OFV stays within 3.84 of its minimum: 16 to 4,186 ng/mL. The data locate *IC*₅₀ only roughly, within a range of over two hundredfold.

The dose range matters a great deal here. When we first simulated this trial with doses of 25, 50 and 100 mg, the profile stayed below 3.84 everywhere from 30 to 5,000 ng/mL: the curvature of the exposure–response could not be estimated at all. Spreading the doses 25-fold (10 to 250 mg) is what made the curve partly estimable. You can reproduce this by changing the `doses` line in `04_simulate_dose_ranging.R`.

Step (iii) is also where a time effect, a previous-count (Markov) effect, or covariates would be tested. We tested the placebo effect; section 5 shows how a Markov element is tested.

### Step (iv): the variability model

By step (iv), several parameters may combine a fixed and a random effect, so Plan suggests testing more random effects, their correlations, and semiparametric distributions such as the Box–Cox transformation.

We tested a random effect on the drug effect (M6). The OFV falls by 2.0, p = 0.08, short of the 0.05 threshold. Adding a correlation (M7) gains nothing more. By the usual rules, **M5 is the final model**.

Yet the data were simulated *with* between-patient variability in the drug effect (SD 0.4). The test missed it. With rare events and 12 months of treatment, each patient contributes few crises, too little information to separate "this patient responds less" from chance. Failing to detect a variance component is not evidence that it is absent. Section 7 returns to how simulation can tell you, in advance, whether a design can detect what you care about.

### The final model against the truth

| Parameter | Value used in the simulation | Estimate (M5) |
|---|---|---|
| Typical untreated rate, θ₀ | 0.375 per month | 0.394 per month |
| Between-patient SD, ω | 0.60 | 0.60 |
| Overdispersion, *O* | 0.80 | 0.76 |
| Placebo effect | −15% | −22% (log-scale SE 0.11) |
| *I*max (log scale) | 0.90 (maximal reduction 59%) | 0.77, SE 0.17 (54%) |
| *IC*₅₀ | 300 ng/mL | 220 ng/mL (95% CI 16 to 4,186) |
| SD of the drug effect between patients | 0.40 | not supported by the data |

The parameters describing the untreated disease are recovered well. The drug-effect parameters are estimated with real uncertainty, which section 7 carries into the dose decision.

---

## 4. Residuals for count data

Plan notes that count models do not get the same battery of goodness-of-fit plots as continuous models, but residuals adapted to counts still work. Two are standard (Pierce and Schafer, 1986).

The **Pearson residual** compares the observation with the predicted mean, scaled by the predicted standard deviation. It needs both the mean and the variance:

$$
r_P = \frac{y - \hat\lambda}{\sqrt{\widehat{\operatorname{Var}}(Y)}}, \qquad
\widehat{\operatorname{Var}}(Y) = \hat\lambda \;\text{(Poisson)}, \quad \hat\lambda\,(1 + \hat O\,\hat\lambda) \;\text{(negative binomial)} \qquad (6)
$$

The **Anscombe residual** transforms observation and mean so that the result is closer to normally distributed. Its Poisson form needs only the mean:

$$
r_A = \frac{3}{2}\;\frac{y^{2/3} - \hat\lambda^{2/3}}{\hat\lambda^{1/6}} \qquad (7)
$$

Both can be plotted against λ or against time to detect misspecification. One property matters at low counts. For a correct Poisson model, the expected Anscombe residual is −0.30 at λ = 0.3, −0.24 at λ = 1, and −0.08 at λ = 5. It is centered on zero only when counts are reasonably large. Our monthly crisis rates are 0.1 to 0.6, so Figure 18 uses Pearson residuals, whose mean is zero whenever the predicted mean is right.

![Figure 18: Pearson residuals against time and against predicted lambda](../figures/fig18_residuals.png)

*Figure 18. Residuals computed from each patient's individual predictions. (a) Mean residual per month before and after adding the placebo and drug effects. (b) The spread of residuals across the range of predicted λ, for the final structure fitted with a Poisson and with a negative binomial distribution.*

```r
# Figure 18 -- residuals for count data, from the individual predictions
# (a) vs time, to check the structural model; (b) vs lambda, to check the distribution
source("R/00_setup.R")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res <- readRDS("models/results.rds")
d   <- res$diag_data

anscombe <- function(y, mu) 1.5 * (y^(2/3) - mu^(2/3)) / mu^(1/6)       # needs only the mean
pearson  <- function(y, mu, theta = Inf) (y - mu) / sqrt(mu * (1 + mu / theta))  # mean and variance

# (a) structural check: mean Pearson residual by month, before and after adding
#     the placebo and drug effects (both models negative binomial)
theta <- res$final_nb$theta
a <- d |>
  filter(arm %in% c("Placebo", "250 mg")) |>
  mutate(`Without time or drug effect` = pearson(count, pred_m0, res$theta_m0),
         `Final model (M5)`            = pearson(count, pred_nb, theta)) |>
  pivot_longer(c(`Without time or drug effect`, `Final model (M5)`),
               names_to = "model", values_to = "res") |>
  mutate(model = factor(model, levels = c("Without time or drug effect", "Final model (M5)"))) |>
  group_by(model, arm, month) |>
  summarise(mean = mean(res), se = sd(res) / sqrt(n()), .groups = "drop")

p_a <- ggplot(a, aes(month, mean, colour = arm)) +
  geom_hline(yintercept = 0, colour = col_muted) +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = col_muted) +
  geom_pointrange(aes(ymin = mean - 2 * se, ymax = mean + 2 * se), size = 0.25,
                  position = position_dodge(width = 0.4)) +
  facet_wrap(~ model) +
  scale_colour_manual(values = c(Placebo = col_placebo, `250 mg` = col_hu), breaks = c("Placebo", "250 mg")) +
  scale_x_continuous(breaks = c(-2, 0, 3, 6, 9, 12)) +
  labs(title = "(a) Pearson residuals vs time",
       subtitle = "Mean +/- 2 SE per month. Dotted line: start of treatment",
       x = "Month", y = "Mean Pearson residual")

# (b) distribution check: spread of Pearson residuals across the range of lambda
b <- d |>
  mutate(Poisson = pearson(count, pred_poi),
         `Negative binomial` = pearson(count, pred_nb, res$final_nb$theta),
         bin = cut(pred_nb, quantile(pred_nb, seq(0, 1, 0.1)), include.lowest = TRUE)) |>
  pivot_longer(c(Poisson, `Negative binomial`), names_to = "model", values_to = "res") |>
  group_by(model, bin) |>
  summarise(lambda = median(pred_nb), sd = sd(res), .groups = "drop")

p_b <- ggplot(b, aes(lambda, sd, colour = model)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = col_muted) +
  geom_line(linewidth = 0.7) + geom_point(size = 2) +
  scale_colour_manual(values = c(Poisson = col_placebo, `Negative binomial` = col_hu),
                      breaks = c("Poisson", "Negative binomial")) +
  scale_y_continuous(limits = c(0.3, NA)) +
  labs(title = "(b) Pearson residuals vs lambda",
       subtitle = "SD per tenth of predicted lambda\n(about 1 if the variance is right)",
       x = "Predicted lambda (VOCs per month)", y = "SD of Pearson residuals") +
  theme(legend.direction = "vertical")

save_fig(p_a + p_b + plot_layout(widths = c(1.8, 1)), "fig18_residuals.png", width = 12, height = 4.8)
print(a |> group_by(model, arm, period = month >= 1) |> summarise(mean = mean(mean), .groups = "drop"))
print(b, n = 30)
# Anscombe residuals are not centered on zero when counts are low: their expected
# value under a correct Poisson model, at three values of lambda
sapply(c(0.3, 1, 5), function(mu) { y <- 0:100; sum(anscombe(y, mu) * dpois(y, mu)) })
```

**Panel (a): a structural check.** Without time or drug effects, residuals in the 250 mg arm are positive during the run-in (mean 0.25) and negative during treatment (−0.16): the model averages the two periods and misses the drop. In the final model the pattern is gone, with mean residuals between −0.06 and 0 in both periods and both arms.

**Panel (b): a distributional check.** If the variance is right, the Pearson residuals have a standard deviation near 1. Under the Poisson model their spread grows with λ, reaching about 1.3 at the highest predicted rates: the variance is understated where counts are highest, the signature of overdispersion (Part 2, equation 4). The negative binomial model stays closer to 1.

The separation is modest, and both curves dip below 1 at the lowest λ. Those are patients with almost no crises, whose individual predictions have been pulled toward their zero counts. Residuals from individual predictions inherit this shrinkage, which is one reason Plan calls simulation-based evaluation the gold standard.

---

## 5. Visual predictive checks for counts

A **visual predictive check (VPC)** simulates many replicate trials from the final model, with the original design, and asks whether the observed data look like a typical replicate. For continuous data the plot shows percentiles of the dependent variable over time. For counts, Plan notes that the integer values make that plot awkward, and favors plotting the **proportions of counts within ranges** over time.

The simulation helper below is used for all the VPCs and for section 7.

```r
# 06_simulate_from_model.R -- simulate replicate trials from a fitted model
# Used by the visual predictive checks and the dose-selection and design figures.
# New random effects are drawn for every replicate (an unconditional simulation).

simulate_trial <- function(est, design, n_rep = 500, seed = 1) {
  set.seed(seed)
  ids   <- sort(unique(design$id))
  b     <- est$beta
  sd_b0 <- sqrt(est$omega[1, 1])
  x     <- design$period * design$cavg / (est$ic50 + design$cavg)
  lp    <- b["(Intercept)"] + b["period"] * design$period + b["drug_x"] * x
  row   <- match(design$id, ids)
  bind_rows(lapply(seq_len(n_rep), function(r) {
    eta <- rnorm(length(ids), 0, sd_b0)
    mu  <- exp(lp + eta[row])
    y   <- if (is.finite(est$theta)) rnbinom(length(mu), mu = mu, size = est$theta) else rpois(length(mu), mu)
    tibble(rep = r, id = design$id, arm = design$arm, month = design$month, count = y)
  }))
}

# Statistics shown in the visual predictive checks, per month and stratum
vpc_stats <- function(d) {
  d |>
    arrange(id, month) |>
    group_by(id) |>
    mutate(prev = lag(count)) |>
    ungroup() |>
    mutate(stratum = ifelse(arm == "Placebo", "Placebo", "Drug X, all doses")) |>
    group_by(across(any_of("rep")), stratum, month) |>
    summarise(`P(Y = 0)`  = mean(count == 0),
              `P(Y >= 2)` = mean(count >= 2),
              `P(Y > 0 | previous month > 0)` = mean(count[!is.na(prev) & prev > 0] > 0),
              .groups = "drop")
}
```

![Figure 19: visual predictive check of count proportions over time, stratified by treatment](../figures/fig19_vpc.png)

*Figure 19. The proportion of patients with no crisis (left) and with two or more (right) each month, observed against 500 trials simulated from the final model. Stratified by treatment, as Plan recommends.*

```r
# Figure 19 -- visual predictive check: proportions of count ranges over time
source("R/00_setup.R")
source("R/06_simulate_from_model.R")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res   <- readRDS("models/results.rds")
trial <- read.csv("data/voc_dose_ranging_sim.csv")

sim <- vpc_stats(simulate_trial(res$final_nb, trial, n_rep = 500, seed = 19)) |>
  pivot_longer(-c(rep, stratum, month)) |>
  group_by(stratum, month, name) |>
  summarise(lo = quantile(value, 0.025, na.rm = TRUE), med = median(value, na.rm = TRUE),
            hi = quantile(value, 0.975, na.rm = TRUE), .groups = "drop")
obs <- vpc_stats(trial) |> pivot_longer(-c(stratum, month), values_to = "obs")

vpc <- left_join(sim, obs, by = c("stratum", "month", "name")) |>
  filter(name != "P(Y > 0 | previous month > 0)") |>
  mutate(name = factor(name, levels = c("P(Y = 0)", "P(Y >= 2)")),
         stratum = factor(stratum, levels = c("Placebo", "Drug X, all doses")))

p <- ggplot(vpc, aes(month, colour = stratum, fill = stratum)) +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = col_muted) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) +
  geom_line(aes(y = med), linetype = "dashed", linewidth = 0.5) +
  geom_line(aes(y = obs), linewidth = 0.7) + geom_point(aes(y = obs), size = 1.6) +
  facet_wrap(~ name, scales = "free_y") +
  scale_colour_manual(values = c(Placebo = col_placebo, `Drug X, all doses` = col_hu)) +
  scale_fill_manual(values = c(Placebo = col_placebo, `Drug X, all doses` = col_hu)) +
  scale_x_continuous(breaks = c(-2, 0, 3, 6, 9, 12)) +
  labs(x = "Month", y = "Proportion of patients",
       subtitle = "Final negative binomial model. Solid: observed. Dashed: simulated median. Bands: 95% PI of 500 simulated trials")

save_fig(p, "fig19_vpc.png", width = 10, height = 4.4)
vpc |> group_by(name, stratum) |>
  summarise(months_outside = sum(obs < lo | obs > hi), n_months = n(), .groups = "drop")
```

Read Figure 19 as follows. The bands are the range a correct model would produce, from trial to trial, in a study of this size. The observed lines stay inside them in all 15 months, in both strata. The jump at month 1, more crisis-free months on Drug X, is reproduced, so the structural model passes.

But the Poisson model passes this check too: refitted with a Poisson distribution, only 2 of 60 observed values fall outside the bands, no more than chance. Its larger between-patient variance (ω = 0.65 against 0.60) absorbs enough of the overdispersion to reproduce monthly proportions. A VPC only tests what its statistic measures.

Plan lists other statistics for the VPC: stratification by treatment and other covariates, dose on the x-axis, the proportions of **transitions** between consecutive counts, and the **variance-to-mean ratio**. The last one targets the dispersion assumption directly. Figure 20 computes each patient's variance-to-mean ratio over the 12 treatment months and compares the observed average with simulations from both models.

![Figure 20: within-patient variance-to-mean ratio, observed against Poisson and negative binomial simulations](../figures/fig20_dispersion_vpc.png)

*Figure 20. The same idea as Figure 19, with a statistic chosen to target overdispersion.*

```r
# Figure 20 -- a VPC that targets the dispersion assumption:
# each patient's variance-to-mean ratio over the 12 treatment months
source("R/00_setup.R")
source("R/06_simulate_from_model.R")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res   <- readRDS("models/results.rds")
trial <- read.csv("data/voc_dose_ranging_sim.csv")

within_vmr <- function(d) {
  d |>
    filter(month >= 1) |>
    group_by(across(any_of("rep")), arm, id) |>
    summarise(m = mean(count), v = var(count), .groups = "drop") |>
    filter(m > 0) |>
    group_by(across(any_of("rep")), arm) |>
    summarise(vmr = mean(v / m), .groups = "drop")
}
obs <- within_vmr(trial)
sims <- bind_rows(
  `Poisson model`           = within_vmr(simulate_trial(res$final_pois, trial, 500, seed = 20)),
  `Negative binomial model` = within_vmr(simulate_trial(res$final_nb,   trial, 500, seed = 20)),
  .id = "model") |>
  group_by(model, arm) |>
  summarise(lo = quantile(vmr, 0.025), med = median(vmr), hi = quantile(vmr, 0.975), .groups = "drop") |>
  mutate(model = factor(model, levels = c("Poisson model", "Negative binomial model")),
         arm = factor(arm, levels = c("Placebo", "10 mg", "50 mg", "250 mg")))
obs <- mutate(obs, arm = factor(arm, levels = levels(sims$arm)))

p <- ggplot(sims, aes(arm)) +
  geom_hline(yintercept = 1, linetype = "dashed", colour = col_muted) +
  geom_linerange(aes(ymin = lo, ymax = hi, colour = model), linewidth = 5, alpha = 0.35,
                 position = position_dodge(width = 0.6)) +
  geom_point(aes(y = med, colour = model), shape = 95, size = 8, position = position_dodge(width = 0.6)) +
  geom_point(data = obs, aes(arm, vmr, shape = "Observed"), size = 3, colour = col_ink) +
  scale_colour_manual(values = c(`Poisson model` = col_placebo, `Negative binomial model` = col_hu)) +
  scale_shape_manual(values = c(Observed = 18)) +
  labs(x = NULL, y = "Mean within-patient variance / mean",
       subtitle = "Bars: 95% PI from 500 simulated trials (tick: median). Diamonds: observed")

save_fig(p, "fig20_dispersion_vpc.png", width = 7.5, height = 4.4)
print(sims); print(obs)
```

Here the models separate. Data simulated from the Poisson model give a ratio near 1.0 in every arm, with a 95% range up to about 1.10. The observed ratios are 1.09 to 1.22, outside the Poisson range in three of the four arms and inside the negative binomial range in all four.

The general lesson: a VPC is a test, and you choose what it tests. Check the structure with proportions over time, the distribution with dispersion statistics, and dependence with transition statistics.

### The simulated reference promised in Part 2

Part 2 ended its section on dependence with a problem. The within-patient rate ratio, comparing months after a crisis month with months after a crisis-free month, is biased downward in short series, so it cannot be read against 1. The answer is to read it against simulations from a fitted model, exactly as in a VPC.

We take the two Part 2 cohorts (100 patients, 24 months), fit a Poisson model with a random effect and no dependence to each, simulate 500 cohorts from each fit, and compute the same statistic in every simulated cohort. For the Markov cohort we also fit a model with the Markov element of Part 2 (equation 17), in which λ is multiplied by (1 + γ) after a crisis month.

![Figure 21: the dependence diagnostic against simulations from fitted models](../figures/fig21_dependence_reference.png)

*Figure 21. Histograms: the within-patient rate ratio in 500 simulated cohorts. Vertical line: the observed value.*

```r
# Figure 21 -- reading the Part 2 dependence diagnostic against a simulated reference
# Data: the Part 2 cohorts (data/voc_violations_sim.csv), 100 patients x 24 months.
source("R/00_setup.R")
library(glmmTMB)
cohort <- read.csv("data/voc_violations_sim.csv")
set.seed(21)

# The diagnostic from Part 2: within-patient (Mantel-Haenszel) rate ratio,
# months after a crisis month vs months after a crisis-free month
mh_ratio <- function(id, month, count) {
  d <- tibble(id, month, count) |> arrange(id, month) |>
    group_by(id) |> mutate(after = lag(count) > 0) |> ungroup() |> filter(!is.na(after)) |>
    group_by(id) |>
    summarise(a = sum(count[after]), n1 = sum(after), b = sum(count[!after]), n0 = sum(!after))
  sum(d$a * d$n0 / (d$n1 + d$n0)) / sum(d$b * d$n1 / (d$n1 + d$n0))
}

# Fit a model without dependence, and (for the Markov cohort) one with it
long <- function(y) cohort |> transmute(id, month, count = .data[[y]]) |>
  arrange(id, month) |> group_by(id) |> mutate(prev_pos = as.integer(lag(count) > 0)) |> ungroup()
pois_data   <- long("poisson")
markov_data <- long("markov")

fit_indep <- function(d) glmmTMB(count ~ 1 + (1 | id), family = poisson, data = d)
fit_pois_indep   <- fit_indep(pois_data)
fit_markov_indep <- fit_indep(markov_data)
# Markov element (Part 2, eq. 17): log(lambda) gains log(1 + gamma) after a crisis month.
# The first month has no predecessor, so it is dropped (we condition on it).
fit_markov <- glmmTMB(count ~ prev_pos + (1 | id), family = poisson,
                      data = filter(markov_data, !is.na(prev_pos)))
gamma_hat <- exp(fixef(fit_markov)$cond["prev_pos"]) - 1
lrt_markov <- -2 * (as.numeric(logLik(glmmTMB(count ~ 1 + (1 | id), family = poisson,
                                              data = filter(markov_data, !is.na(prev_pos))))) -
                    as.numeric(logLik(fit_markov)))

# Simulate the statistic under a fitted model (new random effects each replicate)
ids <- sort(unique(cohort$id)); months <- sort(unique(cohort$month))
sim_indep <- function(fit) {
  b0 <- fixef(fit)$cond[1]; sd <- sqrt(VarCorr(fit)$cond$id[1, 1])
  lam <- exp(b0 + rnorm(length(ids), 0, sd))
  y <- matrix(rpois(length(ids) * length(months), rep(lam, each = length(months))),
              ncol = length(ids))
  mh_ratio(rep(ids, each = length(months)), rep(months, length(ids)), as.vector(y))
}
sim_markov <- function(fit) {
  b <- fixef(fit)$cond; sd <- sqrt(VarCorr(fit)$cond$id[1, 1])
  lam <- exp(b[1] + rnorm(length(ids), 0, sd))
  y <- sapply(lam, function(l) {
    out <- integer(length(months)); prev <- rpois(1, l)
    for (j in seq_along(months)) { out[j] <- rpois(1, l * exp(b[2] * (prev > 0))); prev <- out[j] }
    out
  })
  mh_ratio(rep(ids, each = length(months)), rep(months, length(ids)), as.vector(y))
}

n_rep <- 500
ref <- bind_rows(
  tibble(panel = "Poisson cohort\nreference: model without dependence",
         value = replicate(n_rep, sim_indep(fit_pois_indep)),
         observed = mh_ratio(pois_data$id, pois_data$month, pois_data$count)),
  tibble(panel = "Markov cohort\nreference: model without dependence",
         value = replicate(n_rep, sim_indep(fit_markov_indep)),
         observed = mh_ratio(markov_data$id, markov_data$month, markov_data$count)),
  tibble(panel = "Markov cohort\nreference: fitted Markov model",
         value = replicate(n_rep, sim_markov(fit_markov)),
         observed = mh_ratio(markov_data$id, markov_data$month, markov_data$count))
) |> mutate(panel = factor(panel, levels = unique(panel)))

summ <- ref |> group_by(panel) |>
  summarise(observed = first(observed), lo = quantile(value, 0.025), med = median(value),
            hi = quantile(value, 0.975), p_upper = mean(value >= first(observed)), .groups = "drop")

p <- ggplot(ref, aes(value)) +
  geom_histogram(binwidth = 0.05, fill = col_placebo, alpha = 0.55, colour = "white") +
  geom_vline(data = summ, aes(xintercept = observed), colour = col_hu, linewidth = 1) +
  geom_vline(xintercept = 1, linetype = "dashed", colour = col_muted) +
  geom_text(data = summ, aes(x = observed, y = Inf, label = sprintf("observed %.2f", observed)),
            vjust = 1.5, hjust = -0.08, size = 3.2, colour = col_ink) +
  facet_wrap(~ panel) +
  labs(x = "Within-patient rate ratio after a crisis month", y = "Simulated trials",
       subtitle = "Blue: the statistic in 500 trials simulated from the fitted model. Orange: the observed value")

save_fig(p, "fig21_dependence_reference.png", width = 10.5, height = 4.2)
print(summ)
cat("Markov model: gamma =", round(gamma_hat, 2), " LRT drop in OFV =", round(lrt_markov, 1), "\n")
```

- **Poisson cohort, independent model (left).** The observed 0.91 sits in the middle of the reference (median 0.89, 95% range 0.78 to 1.01). The value below 1 is the bias Part 2 described, and the reference shows it is exactly what independence produces.
- **Markov cohort, independent model (center).** The observed 1.53 lies far beyond every simulated value (95% range 0.82 to 1.02). The independent model cannot produce it.
- **Markov cohort, Markov model (right).** Adding the Markov element lowers the OFV by 73.7 for one parameter. The estimate, γ = 0.74, is below the true value of 1 used in the simulation, but the fitted model reproduces the observed statistic (median 1.55).

This is the full logic of model checking in one figure: a statistic that targets an assumption, a reference distribution from the fitted model, and a revised model when the observation falls outside it.

---

## 6. Simulating counts

Every check in sections 5 and 7 depends on simulating counts. In R the functions exist (`rpois`, `rnbinom`), and the same distribution code serves for estimation and simulation. In software where the pmf is user-defined, such as NONMEM, the simulation code has to be written separately. Plan gives two algorithms.

### Algorithm 1: Poisson counts from waiting times

The algorithm borrows again from the link between the Poisson model and the constant hazard (Part 1, section 8). The probability of no event in an interval is e^(−λ), so a uniform random number *r* maps to a waiting time:

$$
P(Y_{ij} = 0) = e^{-\lambda_i} \;\Leftrightarrow\; \log(r) = -\lambda_i \;\Leftrightarrow\; \frac{\log(r)}{-\lambda_i} = 1 \qquad (8)
$$

Each −log(*r*)/λ is an exponential waiting time with rate λ. Adding them up until the total passes 1 (one interval), the number of waiting times that fit inside the interval is a Poisson count:

```
t = 0; n = 0
while t < 1:
    r ~ Uniform(0, 1)
    t = t + log(r) / (-lambda)
    if t < 1: n = n + 1
return n
```

### Algorithm 2: any count distribution, from its pmf

For other pmfs, a general method adds up the probabilities P(*Y* = 0), P(*Y* = 1), … until the running total reaches a uniform random number *r*. The count at which it does is the simulated value. This is the inverse of the cumulative distribution function, and it works for every model in this series:

```
p = 0; n = 0
r ~ Uniform(0, 1)
while p < r:
    p = p + P(Y = n)
    if p < r: n = n + 1
return n
```

![Figure 22: the two simulation algorithms illustrated](../figures/fig22_simulation_algorithms.png)

*Figure 22. (a) Algorithm 1: six simulated years with λ = 4.5. Orange events fall inside the year and are counted. (b) Algorithm 2: three uniform draws mapped through the cumulative distribution of a negative binomial to counts of 1, 4 and 11.*

```r
# Figure 22 -- the two simulation algorithms of Plan (2014), written out in R
source("R/00_setup.R")
source("R/02_count_distributions.R")
set.seed(22)

# Algorithm 1 (Poisson only): add exponential waiting times, -log(r) / lambda,
# until the unit interval is used up; the number of events that fit is the count.
algorithm_1 <- function(lambda) {
  t <- 0; n <- 0
  while (t < 1) {
    r <- runif(1)
    t <- t - log(r) / lambda
    if (t < 1) n <- n + 1
  }
  n
}

# Algorithm 2 (any pmf): draw r, then add up P(Y = 0), P(Y = 1), ... until the
# running total reaches r; the count where it does is the simulated value.
algorithm_2 <- function(pmf) {
  p <- 0; n <- 0
  r <- runif(1)
  while (p < r) {
    p <- p + pmf(n)
    if (p < r) n <- n + 1
  }
  n
}

# Check both against the exact pmfs (100,000 draws each)
n_draw <- 1e5
check <- bind_rows(
  tibble(model = "Poisson, lambda = 1.125 (Algorithm 1)",
         draws = replicate(n_draw, algorithm_1(1.125)), exact = list(function(n) dpois(n, 1.125))),
  tibble(model = "Negative binomial, lambda = 4.5, O = 0.5 (Algorithm 2)",
         draws = replicate(n_draw, algorithm_2(function(n) dnb(n, 4.5, 0.5))),
         exact = list(function(n) dnb(n, 4.5, 0.5))),
  tibble(model = "Double Poisson, lambda = 4.5, upsilon = 3 (Algorithm 2)",
         draws = replicate(n_draw, algorithm_2(function(n) ddp(n, 4.5, 3))),
         exact = list(function(n) ddp(n, 4.5, 3)))
)
check_table <- check |> group_by(model) |>
  summarise(sim_mean = mean(draws), sim_var = var(draws),
            exact_mean = sum((0:200) * first(exact)(0:200)),
            exact_var = sum((0:200)^2 * first(exact)(0:200)) - sum((0:200) * first(exact)(0:200))^2,
            sim_p0 = mean(draws == 0), exact_p0 = first(exact)(0))
print(check_table, width = 120)

# (a) Algorithm 1: waiting times accumulating across one year, lambda = 4.5 per year
a <- bind_rows(lapply(1:6, function(k) {
  t <- cumsum(-log(runif(30)) / 4.5)
  tibble(run = k, time = t[t < 1.6], inside = t[t < 1.6] < 1)
}))
counts_a <- a |> group_by(run) |> summarise(n = sum(inside))
p_a <- ggplot(a, aes(time, factor(run))) +
  annotate("rect", xmin = 0, xmax = 1, ymin = -Inf, ymax = Inf, fill = "#f1f0ec") +
  geom_vline(xintercept = 1, colour = col_muted) +
  geom_line(aes(group = run), colour = "#d0cfca") +
  geom_point(aes(colour = inside), size = 2.2) +
  geom_text(data = counts_a, aes(x = 1.68, y = factor(run), label = paste("n =", n)),
            hjust = 0, size = 3.3, colour = col_ink) +
  scale_colour_manual(values = c(`TRUE` = col_hu, `FALSE` = col_muted), guide = "none") +
  scale_x_continuous(breaks = c(0, 0.5, 1, 1.5), limits = c(0, 1.95)) +
  labs(title = "(a) Algorithm 1: waiting times",
       subtitle = "Six simulated years, lambda = 4.5. Events before 1 are counted",
       x = "Time (years)", y = "Simulation")

# (b) Algorithm 2: the cumulative distribution as a staircase, with three draws of r
n_b <- 0:12
cdf <- tibble(n = n_b, F = cumsum(dnb(n_b, 4.5, 0.5)))
draws <- tibble(r = c(0.15, 0.55, 0.93)) |>
  mutate(n = sapply(r, function(u) min(cdf$n[cdf$F >= u])))
p_b <- ggplot(cdf, aes(n, F)) +
  geom_step(colour = col_ink, linewidth = 0.6) +
  geom_point(colour = col_ink, size = 1.6) +
  geom_segment(data = draws, aes(x = -0.5, xend = n, y = r, yend = r), colour = col_hu,
               linetype = "dashed") +
  geom_segment(data = draws, aes(x = n, xend = n, y = r, yend = 0), colour = col_hu,
               arrow = arrow(length = unit(5, "pt"), type = "closed")) +
  geom_text(data = draws, aes(x = -0.4, y = r, label = sprintf("r = %.2f", r)),
            vjust = -0.5, hjust = 0, size = 3.1, colour = col_hu) +
  scale_x_continuous(breaks = n_b) +
  labs(title = "(b) Algorithm 2: summing the pmf",
       subtitle = "Negative binomial, lambda = 4.5, O = 0.5. Each r maps to a count",
       x = "Count n", y = "Cumulative probability P(Y <= n)")

save_fig(p_a + p_b, "fig22_simulation_algorithms.png", width = 10.5, height = 4.4)
```

The script checks both algorithms against the exact distributions with 100,000 draws each:

| Model | Algorithm | Simulated mean, variance | Exact mean, variance | Simulated P(0) | Exact P(0) |
|---|---|---|---|---|---|
| Poisson, λ = 1.125 | 1 | 1.12, 1.12 | 1.125, 1.125 | 0.325 | 0.325 |
| Negative binomial, λ = 4.5, *O* = 0.5 | 2 | 4.51, 14.7 | 4.50, 14.6 | 0.094 | 0.095 |
| Double Poisson, λ = 4.5, υ = 3 | 2 | 4.50, 1.50 | 4.50, 1.50 | 0 | < 0.00001 |

---

## 7. Count models in drug development

Plan's closing argument is that count models feed decisions at every phase of development, from animal experiments to patient trials, and that λ is where the drug effect is implemented and where a target response should be defined. We use our model for two of those decisions.

### Choosing a dose

The **dose-selection plot** shows the exposure–response relationship with its uncertainty, and where each studied dose sits on it.

The uncertainty has two parts. *IC*₅₀ comes from its profile likelihood: values are drawn in proportion to exp(−ΔOFV/2), so values the data support are drawn more often. The other parameters come from their estimated covariance at each drawn *IC*₅₀. Each draw gives one curve; 2,000 draws give the band.

The change from run-in for a typical patient at concentration *C* is

$$
\Delta\%(C) = 100\left[\exp\!\left(\theta_P - I_{\max}\frac{C}{IC_{50} + C}\right) - 1\right] \qquad (9)
$$

and the effect relative to placebo drops the θ_P term.

![Figure 23: exposure–response for the VOC rate with uncertainty and the studied dose groups](../figures/fig23_dose_selection.png)

*Figure 23. Blue: the model's change in VOC rate from run-in, with its 95% uncertainty band. Dashed: the curve used in the simulation. Points: each arm's observed change, at its median concentration, with the 5th to 95th percentile range of concentrations.*

```r
# Figure 23 -- dose selection: exposure-response for the VOC rate, with uncertainty
source("R/00_setup.R")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res   <- readRDS("models/results.rds")
trial <- read.csv("data/voc_dose_ranging_sim.csv")
set.seed(23)

# Parameter uncertainty: IC50 from its profile likelihood (weights exp(-dOFV/2)),
# the other parameters from their estimated covariance at that IC50.
prof <- res$profile |> mutate(w = exp(-(ofv - min(ofv)) / 2))
n_draw <- 2000
pick   <- sample(seq_len(nrow(prof)), n_draw, replace = TRUE, prob = prof$w)
draws  <- bind_rows(lapply(seq_len(n_draw), function(k) {
  e <- res$profile_estimates[[pick[k]]]
  b <- MASS::mvrnorm(1, e$beta, e$vcov)
  tibble(draw = k, ic50 = prof$ic50[pick[k]], placebo = b["period"], drug = b["drug_x"])
}))

conc <- c(0, exp(seq(log(5), log(5000), length.out = 120)))
curve <- draws |>
  crossing(conc = conc) |>
  mutate(change = 100 * (exp(placebo + drug * conc / (ic50 + conc)) - 1)) |>
  group_by(conc) |>
  summarise(med = median(change), lo = quantile(change, 0.025), hi = quantile(change, 0.975))

truth <- tibble(conc = conc) |>                         # the curve used in the simulation
  mutate(change = 100 * (exp(log(0.85) - 0.9 * conc / (300 + conc)) - 1))

# Observed change from run-in, by arm, placed at each arm's exposure range
arms <- trial |>
  group_by(arm, id) |>
  summarise(cavg = first(cavg), base = mean(count[period == 0]), trt = mean(count[period == 1]),
            .groups = "drop") |>
  group_by(arm) |>
  summarise(c_med = median(cavg), c_lo = quantile(cavg, 0.05), c_hi = quantile(cavg, 0.95),
            change = 100 * (mean(trt) / mean(base) - 1)) |>
  mutate(arm = factor(arm, levels = c("Placebo", "10 mg", "50 mg", "250 mg")))

arm_colours <- c(Placebo = col_muted, `10 mg` = col_third, `50 mg` = col_placebo, `250 mg` = col_hu)
p <- ggplot(curve, aes(conc)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), fill = col_placebo, alpha = 0.15) +
  geom_line(aes(y = med, linetype = "Model (median, 95% interval)"), colour = col_placebo, linewidth = 0.9) +
  geom_line(data = truth, aes(y = change, linetype = "Curve used in the simulation"),
            colour = col_ink, linewidth = 0.5) +
  geom_segment(data = arms, aes(y = change, yend = change, x = c_lo, xend = c_hi, colour = arm),
               linewidth = 0.7, inherit.aes = FALSE) +
  geom_point(data = arms, aes(x = c_med, y = change, colour = arm), size = 3, inherit.aes = FALSE) +
  scale_colour_manual(values = arm_colours, name = "Observed, by arm") +
  scale_linetype_manual(values = c("Model (median, 95% interval)" = "solid",
                                   "Curve used in the simulation" = "dashed"), name = NULL) +
  scale_x_continuous(trans = scales::pseudo_log_trans(sigma = 10, base = 10),
                     breaks = c(0, 10, 30, 100, 300, 1000, 3000)) +
  labs(x = "Average steady-state concentration (ng/mL, log scale)",
       y = "Change in VOC rate from run-in (%)",
       subtitle = "Observed points: arm mean change, plotted at the median concentration with its 5th-95th percentile range") +
  guides(colour = guide_legend(order = 1, nrow = 1), linetype = guide_legend(order = 2, nrow = 1)) +
  theme(legend.box = "vertical", legend.margin = margin(0, 0, 0, 0))

save_fig(p, "fig23_dose_selection.png", width = 9, height = 5.4)

# Decision table: drug effect relative to placebo at the typical concentration of each dose
dose_table <- tibble(dose = c(10, 25, 50, 100, 250, 500)) |>
  mutate(conc = dose * 1000 / (5 * 24)) |>
  crossing(draws) |>
  mutate(reduction = 100 * (1 - exp(drug * conc / (ic50 + conc)))) |>
  group_by(dose, conc) |>
  summarise(median = median(reduction), lo = quantile(reduction, 0.025), hi = quantile(reduction, 0.975),
            p_at_least_30 = mean(reduction >= 30), .groups = "drop") |>
  mutate(truth = 100 * (1 - exp(-0.9 * conc / (300 + conc))))
print(arms)
print(dose_table, width = 120)
```

How to read Figure 23:

- **The horizontal bars** show why exposure, not dose, is on the x-axis. Clearance differences give each dose a range of concentrations, and the ranges of neighboring doses come close to touching.
- **The raw arm results mislead.** The 10 mg arm shows a 51% fall from run-in, nearly as much as 250 mg (56%). The 10 mg arm happened to start with a high run-in rate (7.5 crises a year against about 5 in the other arms), so part of its fall is regression to the mean (Part 2, section 4). The model uses every patient's run-in as their own baseline and pools all arms through one curve, so it is not misled by one arm's chance imbalance.
- **The band is narrowest where the data are.** Between about 300 and 2,000 ng/mL the model curve and the true curve almost coincide. At low concentrations they diverge; the model's placebo effect (−22%) is larger than the true one (−15%), and the curve's shape there is poorly determined, as the wide *IC*₅₀ interval warned.

A decision needs a target. Suppose the program requires at least a 30% reduction in VOC rate relative to placebo, with at least 80% probability. At the typical concentration of each dose:

| Dose | Typical concentration (ng/mL) | Reduction vs placebo, median (95% interval) | P(reduction ≥ 30%) | Value used in the simulation |
|---|---|---|---|---|
| 10 mg | 83 | 17% (3% to 42%) | 0.18 | 18% |
| 25 mg | 208 | 29% (7% to 49%) | 0.46 | 31% |
| 50 mg | 417 | 36% (13% to 54%) | 0.69 | 41% |
| **100 mg** | **833** | **42% (21% to 57%)** | **0.88** | **48%** |
| 250 mg | 2,083 | 48% (31% to 63%) | 0.98 | 55% |
| 500 mg | 4,167 | 51% (33% to 68%) | 0.99 | 57% |

The lowest dose meeting the criterion is **100 mg**, a dose that was never studied. The model interpolates between 50 and 250 mg using the curve fitted to all arms, which is one of its main advantages over comparing arms. The 500 mg row is an extrapolation beyond the highest exposure studied and should not be trusted. The model also slightly underestimates the true effect (42% against 48% at 100 mg), within its stated uncertainty.

### The therapeutic index

Real dose decisions weigh benefit against harm, and the two are often different kinds of data. Plan cites the analysis of oxybutynin by Gupta and colleagues (1999), which shows how count models fit into this. Weekly urge incontinence episodes, the efficacy endpoint, were modeled as Poisson counts, and dry mouth, the main side effect, with a categorical model. Putting the dose–efficacy and dose–side-effect curves together predicted a wider therapeutic index for the extended-release formulation than for immediate-release oxybutynin.

The same structure applies to a sickle cell drug: a count model for crises on one side, a model for the dose-limiting toxicity on the other, and the dose chosen where the gap between the two curves is widest. Plan also notes that when two aspects concern the same events, such as the frequency and the severity of crises, the models can be combined at a deeper level; at the time of the tutorial this had not yet been done for count models.

### Sizing the next trial

Underpowered trials are expensive and inconclusive. **Stochastic simulation and estimation (SSE)** uses the model to design the next study: simulate the planned trial many times, analyze each replicate exactly as the real trial would be analyzed, and count how often the result is significant. Plan lists sample size, study duration, and, for count studies, the length of the counting interval as design choices that can be explored this way.

We simulate a confirmatory trial of placebo against 100 mg, analyzing each patient's total crises with a rate offset for follow-up time. Each scenario is repeated 500 times.

![Figure 24: false-positive rate and power from simulated trials](../figures/fig24_trial_design.png)

*Figure 24. (a) Trials declaring an effect when the drug does nothing, by analysis method. (b) Power at 100 mg with the negative binomial analysis, for 6 and 12 months of treatment.*

```r
# Figure 24 -- trial design by stochastic simulation and estimation (SSE)
# Simulate a confirmatory trial from the final model many times, analyze each
# replicate, and count how often the drug effect is declared significant.
source("R/00_setup.R")
library(MASS, include.only = "glm.nb")
if (!file.exists("models/results.rds")) source("R/05_fit_models.R")
res <- readRDS("models/results.rds")
set.seed(24)

est   <- res$final_nb
b     <- est$beta
sd_b0 <- sqrt(est$omega[1, 1])
dose  <- 100                                  # the dose taken forward, mg (see Figure 23)

simulate_totals <- function(n_per_arm, months, effect = TRUE) {
  arm  <- rep(c(0, 1), each = n_per_arm)
  cl   <- 5 * exp(rnorm(2 * n_per_arm, 0, 0.3))           # clearance, from the PK model
  conc <- arm * dose * 1000 / (cl * 24)
  lp   <- b["(Intercept)"] + b["period"] + rnorm(2 * n_per_arm, 0, sd_b0) +
          if (effect) b["drug_x"] * conc / (est$ic50 + conc) else 0
  mu   <- rep(exp(lp), each = months)
  y    <- matrix(rnbinom(length(mu), mu = mu, size = est$theta), nrow = months)
  tibble(arm = arm, total = colSums(y), months = months)
}

analyze <- function(d) {
  p_pois <- summary(glm(total ~ arm + offset(log(months)), family = poisson, data = d))$coefficients["arm", 4]
  p_nb   <- tryCatch(suppressWarnings(
                       summary(glm.nb(total ~ arm + offset(log(months)), data = d))$coefficients["arm", 4]),
                     error = function(e) NA)
  c(poisson = p_pois, negbin = p_nb)
}

n_rep  <- 500
design <- crossing(n_per_arm = c(25, 50, 75, 100, 150), months = c(6, 12), effect = c(FALSE, TRUE))
results <- design |>
  rowwise() |>
  mutate(p = list(replicate(n_rep, analyze(simulate_totals(n_per_arm, months, effect))))) |>
  mutate(reject_poisson = mean(p["poisson", ] < 0.05),
         reject_negbin  = mean(p["negbin", ]  < 0.05, na.rm = TRUE)) |>
  ungroup() |>
  select(-p)

# (a) type I error: no drug effect, 12 months
type1 <- results |> filter(!effect, months == 12) |>
  pivot_longer(c(reject_poisson, reject_negbin), names_to = "analysis", values_to = "rate") |>
  mutate(analysis = ifelse(analysis == "reject_poisson", "Poisson regression", "Negative binomial regression"))
p_a <- ggplot(type1, aes(n_per_arm, 100 * rate, colour = analysis)) +
  geom_hline(yintercept = 5, linetype = "dashed", colour = col_muted) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  scale_colour_manual(values = c(`Poisson regression` = col_placebo,
                                 `Negative binomial regression` = col_hu),
                      breaks = c("Poisson regression", "Negative binomial regression")) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(title = "(a) False positives when the drug does nothing",
       subtitle = "12-month trial. Dashed line: the intended 5%",
       x = "Patients per arm", y = "Trials declaring an effect (%)") +
  theme(legend.direction = "vertical")

# (b) power: drug effect at the chosen dose, negative binomial analysis, 6 vs 12 months
power <- results |> filter(effect) |>
  mutate(duration = factor(paste(months, "months"), levels = c("6 months", "12 months")))
p_b <- ggplot(power, aes(n_per_arm, 100 * reject_negbin, colour = duration)) +
  geom_hline(yintercept = 80, linetype = "dashed", colour = col_muted) +
  geom_line(linewidth = 0.8) + geom_point(size = 2.2) +
  scale_colour_manual(values = c(`6 months` = col_third, `12 months` = col_hu)) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(title = sprintf("(b) Power at %d mg", dose),
       subtitle = "Negative binomial analysis. Dashed line: 80%",
       x = "Patients per arm", y = "Trials declaring an effect (%)") +
  theme(legend.direction = "vertical")

save_fig(p_a + p_b, "fig24_trial_design.png", width = 10.5, height = 4.6)
print(results, n = 40)
x50 <- (dose * 1000 / 120) / (est$ic50 + dose * 1000 / 120)
cat("Typical rate ratio at", dose, "mg:", round(exp(b["drug_x"] * x50), 3), "\n")
```

**Panel (a)** carries the most important warning in this series. When the drug does nothing, a Poisson regression declares a significant effect in 22% to 31% of trials, against the intended 5%. The counts vary more than the Poisson model allows (overdispersion within patients and differences between them), so its standard errors are too small and its p-values too low. The negative binomial analysis declares an effect in 6% to 9% of trials. That is close to 5% but slightly above it, because the totals here are not exactly negative binomial and the Wald test is approximate. An SSE reveals this before the trial, and a design team might respond with a more robust analysis or a stricter threshold.

**Panel (b)** gives the design answer. With 12 months of treatment, 50 patients per arm give 93% power; with 6 months, about 75 per arm are needed for 90%. Longer follow-up buys power because each patient contributes more crises. Since the false-positive rate is slightly inflated, these power values are slightly optimistic.

Methods of **optimal design**, which choose sampling and design variables to maximize the precision of parameter estimates, also handle count data and are available in R (for example, the PopED package).

### Platform models, and why this matters for sickle cell disease

Plan noted that mixed-effects count models had been applied mainly in epilepsy and oncology, and that it is desirable to build **platform models** for specific diseases as data and knowledge accumulate. A platform model describes the natural history, placebo response and between-patient variability of a disease once, so that each new drug program starts from it instead of from nothing.

Sickle cell disease is a strong candidate. Its burden falls most heavily on sub-Saharan Africa, its main clinical endpoint is a count, and trials such as REACH (Part 1) have generated longitudinal crisis data in African children. A crisis-count platform model built on data from the populations who carry the burden would make every later trial in those populations smaller, faster and better designed. That requires pharmacometric capacity close to the data, which is part of the case for building it in African institutions.

---

## 8. The series in one table

| Question | Where | Tool |
|---|---|---|
| Is this outcome a count? | Part 1, section 2 | No upper limit, non-negative integers |
| What drives the counts? | Part 1, sections 3 and 8 | The hazard; λ = h · Δt |
| What is the reference model? | Part 1, sections 5 to 9 | Poisson pmf, λ as a mixed effect and a function of time and drug |
| Is the variance equal to the mean? | Part 2, sections 2 and 3 | Within-patient dispersion checks; NB, GP, double Poisson, zero-inflated |
| Are counts missing from part of the range? | Part 2, section 4 | Truncated or censored likelihood |
| Does one event change the next? | Part 2, section 5; Part 3, section 5 | Lag diagnostics against a simulated reference; Markov element |
| Does the rate change within intervals? | Part 2, section 6 | Non-homogeneous Poisson model |
| How is the model built and tested? | Part 3, sections 2 to 5 | Laplace estimation, four-step workflow, LRT, residuals, VPCs |
| How is it used? | Part 3, sections 6 and 7 | Simulation for dose selection, therapeutic index and trial design |

Three ideas run through all three parts. Choose the distribution to match how the data arise. Diagnose within patients, because pooling confuses differences between patients with what happens inside one. And check every model against simulations from itself, with statistics chosen to target the assumption in question.

---

## Check your understanding

1. Why can FOCE not be used for a count model, and what is used instead?
2. A negative binomial model lowers the OFV by 3.0 compared with the Poisson model. Is the extra parameter supported at the 5% level?
3. A colleague reports a VPC of monthly count proportions in which the Poisson model looks fine and concludes that the data are not overdispersed. What would you ask for?
4. At λ = 0.3, a model's Anscombe residuals average −0.3. Is the model biased?
5. Why can a model recommend a dose that was never studied, and when should you not trust it?

<details>
<summary>Answers</summary>

1. FOCE linearizes around a normal residual error, which count models do not have. Use the Laplace approximation, SAEM, Gaussian quadrature or Bayesian estimation.
2. Yes. The dispersion parameter is tested on its boundary, so the p-value is half that of χ²₁: P(χ²₁ > 3.0)/2 = 0.083/2 = 0.042.
3. A check that targets dispersion: within-patient variance-to-mean ratios (or Pearson residual spread) against simulations from both models. Monthly proportions can be reproduced by a Poisson model with an inflated between-patient variance.
4. Not necessarily. Even for a correct Poisson model, the expected Anscombe residual at λ = 0.3 is about −0.30. Compare with Pearson residuals or with residuals of simulated data.
5. The exposure–response curve is estimated from all arms, so doses whose exposures fall within the studied range are interpolations. Do not trust predictions for exposures beyond the studied range, or where the uncertainty band is wide.

</details>

---

## References

1. Plan EL. Modeling and simulation of count data. *CPT Pharmacometrics Syst Pharmacol.* 2014;3:e129. doi:10.1038/psp.2014.27
2. Plan EL, Maloney A, Trocóniz IF, Karlsson MO. Performance in population models for count data, part I: maximum likelihood approximations. *J Pharmacokinet Pharmacodyn.* 2009;36:353–366.
3. Savic R, Lavielle M. Performance in population models for count data, part II: a new SAEM algorithm. *J Pharmacokinet Pharmacodyn.* 2009;36:367–379.
4. Pierce DA, Schafer DW. Residuals in generalized linear models. *J Am Stat Assoc.* 1986;81:977–986.
5. Brooks ME, Kristensen K, van Benthem KJ, et al. glmmTMB balances speed and flexibility among packages for zero-inflated generalized linear mixed modeling. *R J.* 2017;9:378–400.
6. Venables WN, Ripley BD. *Modern Applied Statistics with S.* 4th ed. Springer; 2002. (MASS package, `glm.nb`)
7. Gupta SK, Sathyan G, Lindemulder EA, Ho PL, Sheiner LB, Aarons L. Quantitative characterization of therapeutic index: application of mixed-effects modeling to evaluate oxybutynin dose-efficacy and dose-side effect relationships. *Clin Pharmacol Ther.* 1999;65:672–684.
8. Lindbom L, Pihlgren P, Jonsson EN. PsN-Toolkit: a collection of computer intensive statistical methods for non-linear mixed effect modeling using NONMEM. *Comput Methods Programs Biomed.* 2005;79:241–257.
9. Nyberg J, Ueckert S, Strömberg EA, Hennig S, Karlsson MO, Hooker AC. PopED: an extended, parallelized, nonlinear mixed effects models optimal design tool. *Comput Methods Programs Biomed.* 2012;108:789–805.
10. Tshilolo L, Tomlinson G, Williams TN, et al. Hydroxyurea for children with sickle cell anemia in sub-Saharan Africa. *N Engl J Med.* 2019;380:121–131.

*The figures in this post are original and generated from simulated data. They follow the teaching sequence of Plan (2014) and do not reproduce that article's figures.*
