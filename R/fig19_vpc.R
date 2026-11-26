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
