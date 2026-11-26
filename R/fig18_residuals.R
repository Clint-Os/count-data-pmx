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
