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
