## Plotting helpers only: they consume summary tables and do not run simulations.

plot_error <- function(data, x_variable, x_label, title,
                       uncertainty = "mcse_error") {
  p <- ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data[[x_variable]], y = mean_error)
  ) +
    ggplot2::geom_line() +
    ggplot2::geom_point(size = 3) +
    ggplot2::labs(
      title = title,
      x = x_label,
      y = "Mean misclassification rate"
    ) +
    ggplot2::theme_minimal()
  
  if (uncertainty %in% names(data)) {
    p <- p + ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = pmax(0, mean_error - .data[[uncertainty]]),
        ymax = pmin(1, mean_error + .data[[uncertainty]])
      ),
      width = 0.04
    )
  }
  p
}

