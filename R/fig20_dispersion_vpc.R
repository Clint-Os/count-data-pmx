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
