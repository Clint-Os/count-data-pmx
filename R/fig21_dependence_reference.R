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
