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
