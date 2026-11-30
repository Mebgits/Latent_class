# Shared helpers for trajectory plotting, prediction grids, and lcmm diagnostics

plot_sample_trajectories <- function(data, outcome, n_cells = 10, seed = 123) {
  set.seed(seed)
  samp_ids <- sample(unique(data$cellId), n_cells)
  samp <- data[data$cellId %in% samp_ids, ]
  
  ggplot(
    samp,
    aes(
      x = as.factor(Cycle),
      y = .data[[outcome]],
      colour = as.factor(cellId),
      group = as.factor(cellId)
    )
  ) +
    geom_line() +
    labs(x = "Cycle", y = outcome, title = paste("Sample trajectories:", outcome)) +
    theme_minimal() +
    theme(legend.position = "none")
}

make_pred_grid <- function(data, cdstatus_level = "cd4+") {
  data.frame(
    Cycle_fac = factor(c("0", "1", "2"), levels = levels(data$Cycle_fac)),
    Cycle     = c(0, 1, 2),
    cdstatus  = factor(cdstatus_level, levels = levels(data$cdstatus))
  )
}

plot_marginal_pred <- function(model, data, draws = FALSE, cdstatus_level = "cd4+",
                               shades = draws) {
  datnew <- make_pred_grid(data, cdstatus_level = cdstatus_level)
  prd <- predictY(model, newdata = datnew, var.time = "Cycle", draws = draws)
  plot(prd, shades = shades, lty = 1, lwd = 2)
  invisible(prd)
}

plot_residual_hists <- function(model, title_prefix = "") {
  par(mfrow = c(1, 2))
  hist(model$pred$resid_m,  main = paste(title_prefix, "Marginal residuals"),         xlab = "resid_m")
  hist(model$pred$resid_ss, main = paste(title_prefix, "Subject-specific residuals"), xlab = "resid_ss")
  par(mfrow = c(1, 1))
}

check_duplicate_preds <- function(model, digits = 3) {
  model$pred %>%
    mutate(rounded = round(pred_ss, digits)) %>%
    count(rounded, sort = TRUE) %>%
    filter(n > 1) %>%
    as_tibble()
}