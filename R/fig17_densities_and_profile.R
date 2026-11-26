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
