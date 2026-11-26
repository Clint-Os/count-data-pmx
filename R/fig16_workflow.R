# Figure 16 -- the model-development workflow for count data (after Plan 2014)
source("R/00_setup.R")

steps <- tibble(
  y     = c(6, 5, 4, 3, 2, 1),
  title = c("Explore the data",
            "(i) Fit a Poisson model",
            "(ii) Test other densities",
            "(iii) Build the structural model on lambda",
            "(iv) Refine the variability model",
            "Use the model"),
  body  = c("Time course, frequency histogram, mean-variance plot, lag plot",
            "Untreated data only: run-in or placebo arm",
            "Negative binomial, generalized Poisson, double Poisson, zero-inflated",
            "Time and placebo effect, previous count (Markov), covariates, drug effect",
            "Random effects on more parameters, correlations, Box-Cox",
            "Simulate: dose selection, therapeutic index, trial design"),
  fill  = c("#f4f3ef", "#e3edf9", "#e3edf9", "#e3edf9", "#e3edf9", "#fbe6dc")
)
eval_box <- tibble(
  y    = c(4.55, 3.5, 2.45),
  text = c("Likelihood ratio test\nchange in -2 log-likelihood (OFV)",
           "Residuals vs lambda and time\nPearson and Anscombe",
           "Visual predictive check\ncount proportions, stratified;\ntransitions; variance-to-mean")
)

p <- ggplot() +
  # main flow
  geom_rect(data = steps, aes(xmin = 0, xmax = 5.6, ymin = y - 0.38, ymax = y + 0.38, fill = fill),
            colour = "#b9b8b2", linewidth = 0.3) +
  geom_text(data = steps, aes(x = 0.18, y = y + 0.13, label = title),
            hjust = 0, fontface = "bold", size = 3.9, colour = col_ink) +
  geom_text(data = steps, aes(x = 0.18, y = y - 0.15, label = body),
            hjust = 0, size = 3.1, colour = "#52514e") +
  geom_segment(data = tibble(y = 6:2), aes(x = 2.8, xend = 2.8, y = y - 0.38, yend = y - 0.62),
               arrow = arrow(length = unit(5, "pt"), type = "closed"), colour = col_muted) +
  # evaluation column
  annotate("rect", xmin = 6.3, xmax = 9.6, ymin = 1.7, ymax = 5.35, fill = "white",
           colour = col_hu, linewidth = 0.5) +
  annotate("text", x = 7.95, y = 5.12, label = "Evaluate at every step",
           fontface = "bold", size = 3.9, colour = col_ink) +
  geom_text(data = eval_box, aes(x = 7.95, y = y, label = text),
            size = 3.1, colour = "#52514e", lineheight = 0.95) +
  geom_segment(data = tibble(y = c(5, 4, 3, 2)),
               aes(x = 5.65, xend = 6.25, y = y, yend = y),
               arrow = arrow(length = unit(5, "pt"), type = "closed", ends = "both"),
               colour = col_hu, linewidth = 0.4) +
  annotate("text", x = 5.95, y = 5.55, label = "revise", size = 3, colour = col_hu, fontface = "italic") +
  scale_fill_identity() +
  coord_cartesian(xlim = c(0, 9.6), ylim = c(0.55, 6.45), expand = FALSE) +
  theme_void()

save_fig(p, "fig16_workflow.png", width = 10, height = 5.6)
