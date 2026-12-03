plot_lqmm_bygroup <- function(data, mod, name = NULL, plot_legend = FALSE){

  # fit_model() takes raw QMD/density, logs them, then learns scaling in its
  # recipe. Recreate only the log transform here; predict_model() reuses the
  # fitted recipe's means/SDs. These temporary columns do not modify the input.
  data <- data |>
    mutate(
      logQMD = log(if_else(is.finite(QMD) & QMD > 0, QMD, NA_real_)),
      logDensity = log(if_else(is.finite(density) & density > 0, density, NA_real_))
    ) |>
    filter(is.finite(logQMD), is.finite(logDensity))

  if (nrow(data) == 0L) {
    stop("No positive, finite QMD/density observations are available to plot.")
  }

  # get three round decades that are centered around the available years in the dataset
  display_years <- c(1980, 2000, 2020) # get_centered_decades(data$year)

  # Predict the fitted 90% quantile over an evenly spaced, unscaled log-QMD grid.
  df_pred <- purrr::map_dfr(
    as.list(display_years),
    ~ tibble(
      logQMD = seq(
        from = min(data$logQMD),
        to = max(data$logQMD),
        length.out = 100
      ),
      year = .x,
      # Preserve the ID type expected by the recipe; level = 0 omits random effects.
      plotID = data$plotID[1]
    )
  ) |>
    mutate(
      pred_90 = predict_model(mod, new_data = pick(everything()), level = 0)
    ) |>
    mutate(year = as.factor(year)) |>

    # convert to "non-log"
    mutate(
      qmd = exp(logQMD),
      density = exp(pred_90)
    )

  # extract fit info
  out <- summary(mod)
  df_caption <- tibble(
    variable = c("year_sc"),
    estimate = out$tTable[c("year_sc"), "Value"], #out$tTable$`0.9`[c("year"), "Value"],
    pvalue = out$tTable[c("year_sc"), "Pr(>|t|)"] #out$tTable$`0.9`[c("year"), "Pr(>|t|)"]
  ) |>
    mutate(
      estimate_lab = round(estimate, 3),
      pval_lab = ifelse(pvalue < 0.001, "< 0.001 ***", paste0(round(pvalue, 3)))
    )

  # construct subtitle
  subtitle <- bquote(
    italic(n) == .(as.character(nobs(mod))) ~ ~ ~
      italic(p)(yr) == .(df_caption$pval_lab[1])
  )

  ggplot() +
    geom_point(
      data = data,
      # aes(x = logQMD, y = logDensity),
      aes(x = QMD, y = density),
      col = "grey20",
      alpha = 0.1,
      size = 1,
      shape = 16,
      inherit.aes = FALSE
    ) +
    geom_line(
      data = df_pred,
      # aes(logQMD, pred_90, color = year, group = year)
      aes(qmd, density, color = year, group = year)
    ) +
    labs(
      x = "QMD (cm)",
      y = expression(italic(N)),
      title = name,
      subtitle = subtitle,
      color = "Year"
    ) +
    scale_color_manual(
      "Year",
      breaks = display_years,
      values = c(viridis(3)[2], viridis(3)[3], viridis(3)[1])
    ) +
    scale_fill_manual(
      "Year",
      breaks = display_years,
      values = c(viridis(3)[2], viridis(3)[3], viridis(3)[1])
    ) +
    theme_classic() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 12),
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 10),
      plot.title = element_text(size = 12),
      plot.subtitle = element_text(size = 11),
      legend.key = element_rect(fill = NA, color = NA),
      legend.position = ifelse(plot_legend, "bottom", "none"),
      plot.caption = element_text(vjust = -1),
      plot.title.position = "plot"
    ) +
    # guides(color = guide_legend(direction = "horizontal")) +
    # scale_x_continuous(limits = c(2.2, 4.7), breaks = seq(3, 4, 1)) +
    # scale_y_continuous(limits = c(2.9, 9.3), breaks = seq(4, 8, 2))
    scale_x_log10(limits = c(10, 100)) +
    scale_y_log10(limits = c(20, 11000))

}

plot_lqmm_byqmdbin <- function(
  df_lqmm_byqmdbin,
  name,
  df_lqmm_byqmdbin_including_disturbed = NULL,
  x_limits = c(2.2, 4.7),
  y_limits = c(-0.56, 0.56),
  x_breaks = seq(3, 4, 1),
  y_breaks = seq(-0.4, 0.4, 0.4)
) {
  
  year_sd <- purrr::map_dbl(df_lqmm_byqmdbin$mod_lqmm, year_predictor_sd)

  df_lqmm_byqmdbin <- df_lqmm_byqmdbin |>
    dplyr::ungroup() |>
    dplyr::mutate(dplyr::across(
      c(coef_year, coef_year_lower, coef_year_upper), ~ 100 * expm1(.x / year_sd)
    ))
  
  gg <- ggplot()

  # if (!is.null(df_lqmm_byqmdbin_including_disturbed)){
  # }

  gg <- gg +
    geom_point(
      aes(
        as.numeric(as.character(bin_lqmm)),
        coef_year,
        size = nvals
      ),
      data = df_lqmm_byqmdbin,
      color = "#B3B3B3",
      show.legend = FALSE
    ) +
    geom_point(
      aes(
        as.numeric(as.character(bin_lqmm)),
        coef_year
      ),
      data = df_lqmm_byqmdbin,
      show.legend = FALSE
    ) +
    geom_errorbar(
      aes(
        as.numeric(as.character(bin_lqmm)),
        coef_year,
        ymin = coef_year_lower,
        ymax = coef_year_upper
      ),
      data = df_lqmm_byqmdbin,
      width = 0,
    ) +

  # gg <- gg +

  #   # excluding disturbed plots — black
  #   geom_point(
  #     aes(
  #       as.numeric(as.character(bin_lqmm)),
  #       coef_year,
  #       size = nvals
  #     ),
  #     data = df_lqmm_byqmdbin,
  #     color = "grey30"
  #   ) +
  #   geom_point(
  #     aes(
  #       as.numeric(as.character(bin_lqmm)),
  #       coef_year,
  #     ),
  #     data = df_lqmm_byqmdbin,
  #   ) +
  #   geom_errorbar(
  #     aes(
  #       as.numeric(as.character(bin_lqmm)),
  #       coef_year,
  #       ymin = coef_year_lower,
  #       ymax = coef_year_upper
  #     ),
  #     data = df_lqmm_byqmdbin,
  #     width = 0
  #   ) +

    # Theme + labels
    theme_classic() +
    geom_hline(yintercept = 0, linetype = "dotted") +
    labs(
      title = name,
      x = expression(ln(QMD)),
      y = "Annual change in stem density (%)"
    ) +

    # Scales
    # Point area is proportional to the number of observations in each bin.
    # scale_size_area(name = "Observations", max_size = 4) +
    guides(size = "none")

  # scale_x_continuous(limits = x_limits, breaks = x_breaks) +
  # scale_y_continuous(limits = y_limits, breaks = y_breaks)

  return(gg)
}

get_centered_decades <- function(years) {
  rng <- range(years, na.rm = TRUE)
  
  # center and spread
  mid <- mean(rng)
  span <- diff(rng)
  
  # three evenly spaced points
  pts <- mid + c(-1, 0, 1) * span / 4
  
  # round to nearest 10
  decades <- round(pts / 10) * 10
  
  unique(decades)
}
