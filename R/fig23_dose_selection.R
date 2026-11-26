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
