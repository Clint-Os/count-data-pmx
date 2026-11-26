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
