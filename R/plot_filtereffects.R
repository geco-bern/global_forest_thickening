filtereffects_per_year <- function(data) {
  year_sd <- purrr::map_dbl(data$fit_lqmm, year_predictor_sd)
  dplyr::mutate(data, dplyr::across(c(estimate, lower, upper), ~ 100 * expm1(.x / year_sd)))
}

# Year coefficient across filter levels, as a separate plot for one group.
plot_filtereffects <- function(df_filtereffects, group_name) {
  filtereffects_per_year(df_filtereffects) |>
    dplyr::mutate(
      step = forcats::fct_relevel(
        step,
        "oldgrowth",
        "no_mgmt_100",
        "no_mgmt_30",
        "no_badslope",
        "no_badqmd",
        "no_disturbance",
        "orig",
      )
    ) |>
    ggplot(aes(x = step, y = estimate)) +
    geom_point(size = 2) +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 0) +
    geom_hline(yintercept = 0, linetype = "dotted") +
    labs(
      title = group_name,
      x = NULL,
      y = "Annual change in stem density (%)"
    ) +
    # Add observation counts to the right of points
    geom_text(
      aes(label = n),
      y = Inf,
      hjust = 1.1,
      vjust = 1.2,
      size = 3
    ) +
    theme_classic() +
    # ylim(-0.5, 0.5) +
    coord_flip()
}

# Publication layout for the biome sensitivity figure.
plot_biome_filtereffects <- function(groups, filtereffects) {
  filter_labels <- c(
    oldgrowth = "Old-growth",
    no_mgmt_100 = "100-year subset",
    no_mgmt_30 = "30-year subset",
    no_badqmd = "QMD filter",
    orig = "All observations"
  )

  titles <- purrr::map2(letters[seq_along(groups)], groups, function(label, group) {
    bquote(bold(.(label)) ~ ~ .(group))
  })
  panels <- purrr::map2(titles, filtereffects, function(title, data) {
    data <- dplyr::mutate(filtereffects_per_year(data), row = match(step, names(filter_labels)))
    rows <- seq_along(filter_labels)
    row_limits <- c(0.5, length(rows) + 0.5)

    coefficients <- ggplot(data, aes(y = row)) +
      geom_hline(yintercept = rows, colour = "grey90", linewidth = 0.25) +
      geom_vline(
        xintercept = 0,
        colour = "grey45",
        linetype = "dotted",
        linewidth = 0.35
      ) +
      geom_errorbar(
        aes(xmin = lower, xmax = upper),
        orientation = "y",
        width = 0.14,
        # colour = "#3d6959",
        linewidth = 0.5,
        na.rm = TRUE
      ) +
      geom_point(
        aes(x = estimate),
        # colour = "#3d6959",
        size = 1.4,
        na.rm = TRUE
      ) +
      scale_y_continuous(
        breaks = rows,
        labels = unname(filter_labels),
        limits = row_limits,
        expand = expansion(0)
      ) +
      scale_x_continuous(n.breaks = 4, expand = expansion(mult = 0.09)) +
      labs(title = title, x = "Annual change in stem density (%)", y = NULL) +
      theme_classic(
        # base_size = 9
      ) +
      theme(
        plot.title.position = "plot",
        plot.title = element_text(
          size = 10,
          # face = "plain",
          margin = margin(b = 7)
        ),
        axis.line.y = element_blank(),
        axis.ticks.y = element_blank(),
        axis.title.x = element_text(size = 8.5),
        plot.margin = margin(6, 5, 5, 5)
      )

    counts <- ggplot(data, aes(x = 1, y = row)) +
      geom_text(
        aes(label = scales::comma(n, accuracy = 1)),
        hjust = 1, size = 8, size.unit = "pt", colour = "grey20"
      ) +
      scale_x_continuous(limits = c(0, 1), expand = expansion(0)) +
      scale_y_continuous(limits = row_limits, expand = expansion(0)) +
      # labs(title = bquote(italic(N))) +
      theme_void(base_size = 9) +
      theme(
        plot.title = element_text(size = 8, hjust = 1, margin = margin(b = 7)),
        plot.margin = margin(6, 5, 5, 0)
      )

    cowplot::plot_grid(
      coefficients, counts, nrow = 1, rel_widths = c(1, 0.2),
      align = "h", axis = "tb"
    )
  })

  grid <- cowplot::plot_grid(plotlist = panels, ncol = 2)

  cowplot::ggdraw() +
    cowplot::draw_plot(grid, x = 0.035, width = 0.95, y = 0.065, height = 0.925) +
    cowplot::draw_label(
      "Bars show 95% confidence intervals. Missing points indicate unavailable estimates. X-axis scales vary by biome.",
      x = 0.045, y = 0.035, hjust = 0, size = 8, colour = "grey25"
    )
}
