# This script analyses the changes in the STLs over time (calendar year) by biome.

# For each biome
#   Analyse disturbance trends
#   Histogram of data availability (to be moved to other script)
#   Fit quantile regression on data after applying filters up to bad-slope (with and without interaction)
#   Fit quantile regression for each QMD bin and for each filter level.
#   Bootstrap quantile regression

# Load packages ----------------------------------------------------------------
# library(renv)
library(readr)
library(dplyr)
library(ggplot2)
library(tidyr)
library(lubridate)
library(lqmm)
library(here)
library(viridis)
library(purrr)
library(rsample)
library(cowplot)

# Load functions ---------------------------------------------------------------
source(here("R/functions.R"))
source(here("R/plot_stl_bygroup.R"))
source(here("R/identify_disturbed_plots.R"))
source(here("R/get_breaks.R"))
source(here("R/plot_lqmm_bygroup.R"))
source(here("R/calc_lqmm_byqmdbin.R"))
source(here("R/create_table_latex.R"))
source(here("R/process_cite_lines.R"))
source(here("R/calc_percent_change.R"))
source(here("R/plot_disturbed.R"))
source(here("R/fit_model.R"))
source(here("R/extract_coef.R"))
source(here("R/analyse_group.R"))
source(here("R/plot_boot.R"))
source(here("R/combine_plots.R"))
source(here("R/plot_filtereffects.R"))

analyse_groups <- function(df, group_column, workers) {
  groups <- df |>
    group_by(.data[[group_column]]) |>
    nest()

  old_plan <- future::plan("list")
  on.exit(future::plan(old_plan), add = TRUE)
  workers <- min(workers, nrow(groups))
  if (workers <= 1L) {
    future::plan(future::sequential)
  } else {
    future::plan(future::multisession, workers = workers)
  }

  # Map across all nested rows so each group can be scheduled independently.
  groups$out <- furrr::future_map2(
    groups$data,
    groups[[group_column]],
    analyse_group,
    .options = furrr::furrr_options(
      seed = TRUE,
      scheduling = Inf,
      packages = c("dplyr", "ggplot2", "lqmm", "purrr", "tidyr", "viridis")
    )
  )
  groups
}

# Read and process data ------------
df <- read_rds(here("data/inputs/df_unm_withfilters_v2026.rds"))

# Run workflow ---------------------
workers <- min(4L, parallelly::availableCores(omit = 1L))

## Apply workflow by biome -------------
df_biome_analysis <- analyse_groups(df, "biome_major", workers)

### Save results -------------
# (includes fitted models and ggplot objects for each major biome)
# warning: large file, approx 6 GB
write_rds(
  df_biome_analysis,
  file = here("data/df_biome_analysis.rds")
)

## Apply workflow by major dataset ------------------------------------------------------
df_dataset_major_analysis <- analyse_groups(df, "dataset_major", workers)

### Save results -------------
# (includes fitted models and ggplot objects for each major biome)
# warning: large file, approx 6 GB
write_rds(
  df_dataset_major_analysis,
  file = here("data/df_dataset_major_analysis.rds")
)

## Apply workflow by (minor) dataset ------------------------------------------------------
df_dataset_analysis <- analyse_groups(df, "dataset", workers)

### Save results -------------
# (includes fitted models and ggplot objects for each major biome)
# warning: large file, approx 6 GB
write_rds(
  df_dataset_analysis,
  file = here("data/df_dataset_analysis.rds")
)

# Plots -------------------------
## Panel biomes ------------------
# df_biome_analysis <- read_rds(here("data/df_biome_analysis.rds"))

### Classic LQMM logN-logQMD plot -----------------------
plots <- purrr::map(df_biome_analysis$out, "gg_lqmm_orig")

fig1_lqmm_onlystl <- cowplot::plot_grid(
  plots[[1]] + labs(title = bquote(bold("a") ~ ~"Temperate Forests")),
  plots[[2]] + labs(title = bquote(bold("b") ~ ~"Mediterranean Forests")),
  plots[[3]] + labs(title = bquote(bold("c") ~ ~"Boreal Forests/Taiga")),
  plots[[4]] +
    labs(
      title = bquote(bold("d") ~ ~"Tropical & Subtropical Broadleaf Forests")
    ) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.98),
      legend.justification.inside = c(1, 1)
    ),
  ncol = 2
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_onlystl_v2026.pdf"),
  plot = fig1_lqmm_onlystl,
  width = 11,
  height = 8
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_onlystl_v2026.pdf"),
  plot = fig1_lqmm_onlystl,
  width = 11,
  height = 8
)

# Numbers:
# Our estimates of the effect size of year were virtually certain to be greater than
# zero and ranged between XXX yr-1 across the individual four biomes.
tmp <- df_biome_analysis |>
  dplyr::mutate(fit = purrr::map(out, "fit_lqmm")) |>
  dplyr::mutate(fit = purrr::map(fit, 1)) |>
  dplyr::mutate(coef = purrr::map(fit, coef_original_units)) |>
  dplyr::mutate(coef = 100 * expm1(purrr::map_dbl(coef, "year"))) |>
  dplyr::select(biome_major, coef)

knitr::kable(tmp)

### Slopes --------------
plots <- purrr::map(df_biome_analysis$out, "gg_slopes")

fig_slope_distribution <- cowplot::plot_grid(
  plots[[1]] + labs(title = bquote(bold("a") ~ ~"Temperate Forests")),
  plots[[2]] + labs(title = bquote(bold("b") ~ ~"Mediterranean Forests")),
  plots[[3]] + labs(title = bquote(bold("c") ~ ~"Boreal Forests/Taiga")),
  plots[[4]] +
    labs(
      title = bquote(bold("d") ~ ~"Tropical & Subtropical Broadleaf Forests")
    ) +
    scale_linetype_manual(
      name = NULL,
      values = c(
        "Overall quantile regression" = "solid",
        "Median of plot-specific slopes" = "dashed"
      ),
      breaks = c(
        "Overall quantile regression",
        "Median of plot-specific slopes"
      ),
      labels = c("Overall", "Median across plots")
    ) +
    theme(
      legend.position = "inside",
      legend.position.inside = c(0.98, 0.98),
      legend.justification.inside = c(1, 1)
    ),
  ncol = 2
)

ggsave(
  filename = here("manuscript/figures/fig_slope_distribution.pdf"),
  plot = fig_slope_distribution,
  width = 11,
  height = 8
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_onlystl_v2026.pdf"),
  plot = fig1_lqmm_onlystl,
  width = 11,
  height = 8
)

### Sensitivity to filters -----------------------
gg_coef_filters <- plot_biome_filtereffects(
  df_biome_analysis$biome_major,
  purrr::map(df_biome_analysis$out, "df_filtereffects")
)

ggsave(
  here::here("manuscript/figures/coef_filters_biomes.pdf"),
  plot = gg_coef_filters,
  device = grDevices::cairo_pdf,
  width = 7.2,
  height = 4.7
)

### By QMD bin -----------------------
gg_lqmm_byqmdbin <- cowplot::plot_grid(
  plotlist = purrr::map(df_biome_analysis$out, "gg_lqmm_byqmdbin"),
  ncol = 2,
  labels = letters
)

ggsave(
  here::here("manuscript/figures/gg_lqmm_byqmdbin_biomes.pdf"),
  plot = gg_lqmm_byqmdbin,
  width = 10,
  height = 6
)

## Panels major datasets ----------
# df_dataset_major_analysis <- read_rds(here("data/df_dataset_major_analysis.rds"))

### Sensitivity to filters ----------
gg_coef_filters <- cowplot::plot_grid(
  plotlist = purrr::map(df_dataset_major_analysis$out, "gg_coef_filters"),
  ncol = 3,
  labels = letters
)

ggsave(
  here::here("manuscript/figures/coef_filters_datasets_major.pdf"),
  plot = gg_coef_filters,
  width = 12,
  height = 15
)

## Panels datasets ----------
# df_dataset_major_analysis <- read_rds(here("data/df_dataset_analysis.rds"))

### Sensitivity to filters ----------
gg_coef_filters <- cowplot::plot_grid(
  plotlist = purrr::map(df_dataset_analysis$out, "gg_coef_filters"),
  ncol = 3,
  labels = letters
)

ggsave(
  here::here("manuscript/figures/coef_filters_datasets.pdf"),
  plot = gg_coef_filters,
  width = 12,
  height = 20
)
# XXXXXXXXXXXXXXXXXX

# OLD CODE BELOW ----------------------------------------------------------

# # load data
# data_unm <- readRDS(here("data/inputs/df_unm.rds"))

# # optionally subset
# do_subset_primary <- FALSE  # <- manually adjust here

# if (do_subset_primary){
#   suffix_subset <- "_SUBSET"

#   table_s1 <- read_csv(here("data/table_s1_exported.csv"))
#   vec_datasets_subset <- table_s1 |>
#     filter(`Can be considered primary/old growth forest?` == "YES") |>
#     pull(Dataset)

#   data_unm <- data_unm |>
#     filter(dataset %in% vec_datasets_subset)

# } else {
#   suffix_subset <- ""
# }

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome1 <- plot_disturbed(
#   data_unm_biome,
#   "Tropical & Subtropical Moist Broadleaf Forests"
#   )

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome1.rds"))
# )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.9, # c(0.75, 0.90),
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # inner loop iterations
#     LP_tol_ll   = 1e-05, # inner loop tolerance
#     startQR     = TRUE
#   )
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome1.rds")))

# ### LQMM fit with interaction --------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.9, # c(0.75, 0.90),
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # inner loop iterations
#     LP_tol_ll   = 1e-05, # inner loop tolerance
#     startQR     = TRUE
#   )
# )
# # summary(fit_lqmm_int)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome1.rds")))

# #### STL shift -----------------------------------------------------------------
# # Opt 2: predicted logDensity at two years differing by one year (in scaled units)
# percent_change <- calc_percent_change(data_unm_biome, fit_lqmm)

# #### Bootstrapping LQMM fit ----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome1.rds")))
# #
# # df_boot <- boot_results |>
# #   filter(term == "year") |>
# #   mutate(biome = "Tropical & Subtropical Moist Broadleaf Forests")
# #
# # boot_results <- read_rds(file = here(paste0("data/boot_results_biome1.rds")))

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome1 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("a") ~ ~"Tropical Moist Broadleaf Forests")
# )
# gg_lqmm_biome1

# ### Plot STL-interaction from LQMM ---------------------------------------------
# gg_lqmm_int_biome1 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("a") ~ ~"Tropical Moist Broadleaf Forests")
# )
# gg_lqmm_int_biome1

# ### Within QMD bins ------------------------------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome1_byqmdbin <- plot_lqmm_byqmdbin(
#   df_lqmm_byqmdbin$df,
#   df_lqmm_byqmdbin_including_disturbed$df
#   )

# gg_lqmm_biome1_both <- cowplot::plot_grid(
#   gg_lqmm_biome1,
#   gg_lqmm_biome1_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   align = "v",
#   # labels = c("",  "g"),
#   label_y = 1.1
# )
# gg_lqmm_biome1_both

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome2 <- plot_disturbed(
#   data_unm_biome,
#   "Tropical Dry Broadleaf Forests"
# )

# gg_fdisturbed_biome2

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome2.rds"))
# )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # inner loop iterations
#     LP_tol_ll   = 1e-05, # inner loop tolerance
#     startQR     = TRUE
#   )
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome2.rds")))

# ### LQMM interaction fit -------------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # inner loop iterations
#     LP_tol_ll   = 1e-05, # inner loop tolerance
#     startQR     = TRUE
#   )
# )
# # summary(fit_lqmm_int)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome2.rds")))

# #### Bootstrapping LQMM fit -----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome2.rds")))
# #
# # df_boot <- bind_rows(
# #   df_boot,
# #   boot_results |>
# #     filter(term == "year") |>
# #     mutate(biome = "Tropical Dry Broadleaf Forests")
# # )

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome2 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("b") ~ ~"Tropical Dry Broadleaf Forests")
# )
# gg_lqmm_biome2

# ### Plot STL-interaction from LQMM ---------------------------------------------
# gg_lqmm_int_biome2 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("b") ~ ~"Tropical Dry Broadleaf Forests")
# )
# gg_lqmm_int_biome2

# ### Within QMD bins ----------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome2_byqmdbin <- plot_lqmm_byqmdbin(
#   df_lqmm_byqmdbin$df,
#   df_lqmm_byqmdbin_including_disturbed$df
#   )

# gg_lqmm_biome2_both <- cowplot::plot_grid(
#   gg_lqmm_biome2,
#   gg_lqmm_biome2_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   align = "v",
#   # labels = c("",  "h"),
#   label_y = 1.1
# )
# gg_lqmm_biome2_both

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome4 <- plot_disturbed(
#   data_unm_biome,
#   "Temperate Broadleaf & Mixed Forests"
# )

# gg_fdisturbed_biome4

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome4.rds"))
#   )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome4.rds")))

# ### LQMM with interaction fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm_int)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome4.rds")))

# #### Bootstrapping LQMM fit -----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome4.rds")))
# #
# # df_boot <- bind_rows(
# #   df_boot,
# #   boot_results |>
# #     filter(term == "year") |>
# #     mutate(biome = "Temperate Broadleaf & Mixed Forests")
# # )

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome4 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("c") ~ ~"Temperate Broadleaf & Mixed Forests")
# )
# gg_lqmm_biome4

# gg_lqmm_biome4 +
#   labs(title = NULL, subtitle = NULL)

# ggsave(here("fig/gg_lqmm_biome4.pdf"), width = 4, height = 3)

# ### Plot STL from LQMM with interaction ----------------------------------------
# gg_lqmm_int_biome4 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("c") ~ ~"Temperate Broadleaf & Mixed Forests")
# )
# gg_lqmm_int_biome4

# ### Within QMD bins ----------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome4_byqmdbin <- plot_lqmm_byqmdbin(
#   df_lqmm_byqmdbin$df,
#   df_lqmm_byqmdbin_including_disturbed$df
#   )

# gg_lqmm_biome4_both <- cowplot::plot_grid(
#   gg_lqmm_biome4,
#   gg_lqmm_biome4_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   # labels = c("",  "i"),
#   align = "v",
#   label_y = 1.1
# )
# gg_lqmm_biome4_both

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome5 <- plot_disturbed(
#   data_unm_biome,
#   "Temperate Conifer Forests"
# )

# gg_fdisturbed_biome5

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome5.rds"))
# )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome5.rds")))

# ### LQMM-interaction fit -------------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm_int)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome5.rds")))

# #### Bootstrapping LQMM fit -----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome5.rds")))
# #
# # df_boot <- bind_rows(
# #   df_boot,
# #   boot_results |>
# #     filter(term == "year") |>
# #     mutate(biome = "Temperate Conifer Forests")
# # )

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome5 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("d") ~ ~"Temperate Conifer Forest")
# )
# gg_lqmm_biome5

# ### Plot STL-interaction from LQMM ---------------------------------------------
# gg_lqmm_int_biome5 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("d") ~ ~"Temperate Conifer Forest")
# )
# gg_lqmm_int_biome5

# ### Within QMD bins ----------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome5_byqmdbin <- plot_lqmm_byqmdbin(
#   df_lqmm_byqmdbin$df,
#   df_lqmm_byqmdbin_including_disturbed$df
#   )

# gg_lqmm_biome5_both <- cowplot::plot_grid(
#   gg_lqmm_biome5,
#   gg_lqmm_biome5_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   # labels = c("",  "j"),
#   align = "v",
#   label_y = 1.1
# )
# gg_lqmm_biome5_both

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome6 <- plot_disturbed(
#   data_unm_biome,
#   "Boreal Forests/Taiga"
# )

# gg_fdisturbed_biome6

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome6.rds"))
# )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # increase max iterations
#     LP_tol_ll = 1e-4, # relax tolerance slightly (default is 1e-5)
#     startQR = TRUE # good to keep this TRUE
#   )
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome6.rds")))

# ### LQMM-interaction fit -------------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(
#     LP_max_iter = 500, # increase max iterations
#     LP_tol_ll = 1e-4, # relax tolerance slightly (default is 1e-5)
#     startQR = TRUE # good to keep this TRUE
#   )
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome6.rds")))

# #### Bootstrapping LQMM fit -----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome6.rds")))
# #
# # df_boot <- bind_rows(
# #   df_boot,
# #   boot_results |>
# #     filter(term == "year") |>
# #     mutate(biome = "Boreal Forests/Taiga")
# # )

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome6 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("e") ~ ~"Boreal Forests/Taiga")
# )
# gg_lqmm_biome6

# ### Plot STL-interaction from LQMM ---------------------------------------------
# gg_lqmm_int_biome6 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("e") ~ ~"Boreal Forests/Taiga")
# )
# gg_lqmm_int_biome6

# ### Within QMD bins ----------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome6_byqmdbin <- plot_lqmm_byqmdbin(df_lqmm_byqmdbin$df, df_lqmm_byqmdbin_including_disturbed$df)

# gg_lqmm_biome6_both <- cowplot::plot_grid(
#   gg_lqmm_biome6,
#   gg_lqmm_biome6_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   # labels = c("",  "k"),
#   align = "v",
#   label_y = 1.1
# )
# gg_lqmm_biome6_both

# ### Plot disturbed plots -------------------------------------------------------
# breaks <- get_breaks(data_unm_biome$year)

# gg_fdisturbed_biome12 <- plot_disturbed(
#   data_unm_biome,
#   "Mediterranean Forests"
# )

# gg_fdisturbed_biome12

# ### Remove disturbed plots -----------------------------------------------------
# data_unm_biome_including_disturbed <- data_unm_biome
# data_unm_biome <- data_unm_biome |>
#   filter(ndisturbed == 0)

# write_rds(
#   data_unm_biome,
#   file = here(paste0("data/data_unm_undist_biome12.rds"))
# )

# ### LQMM fit -------------------------------------------------------------------
# set.seed(123)
# fit_lqmm <- lqmm(
#   logDensity ~ logQMD_sc + year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm)

# write_rds(fit_lqmm, file = here(paste0("data/outputs/fit_lqmm_biome12.rds")))

# ### LQMM-interaction fit -------------------------------------------------------
# set.seed(123)
# fit_lqmm_int <- lqmm(
#   logDensity ~ logQMD_sc * year_sc,
#   random = ~1,
#   group = plotID,
#   tau = 0.90,
#   data = data_unm_biome,
#   type = "normal",
#   control = lqmmControl(startQR = TRUE)
# )
# # summary(fit_lqmm_int)

# write_rds(fit_lqmm_int, file = here(paste0("data/outputs/fit_lqmm_int_biome12.rds")))

# #### Bootstrapping LQMM fit -----------------------------------------------------
# # boot_data <- rsample::bootstraps(
# #   data_unm_biome %>%
# #     group_by(plotID),
# #   times = 500,
# #   apparent = FALSE
# # )
# #
# # # Apply model to each bootstrap sample
# # boot_results <- boot_data %>%
# #   mutate(coefs = map(splits, wrap_fit_lqmm)) %>%
# #   filter(!map_lgl(coefs, is.null)) %>% # drop failed fits
# #   unnest(coefs) |>
# #   dplyr::select(-splits)
# #
# # write_rds(boot_results, file = here(paste0("data/boot_results_biome12.rds")))
# #
# # df_boot <- bind_rows(
# #   df_boot,
# #   boot_results |>
# #     filter(term == "year") |>
# #     mutate(biome = "Mediterranean Forests")
# # )

# ### Plot STL from LQMM ---------------------------------------------------------
# gg_lqmm_biome12 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm,
#   name = bquote(bold("f") ~ ~"Mediterranean Forests")
# )
# gg_lqmm_biome12

# ### Plot STL-interaction from LQMM ---------------------------------------------
# gg_lqmm_int_biome12 <- plot_lqmm_bybiome(
#   data_unm_biome,
#   fit_lqmm_int,
#   name = bquote(bold("f") ~ ~"Mediterranean Forests")
# )
# gg_lqmm_int_biome12

# ### Within QMD bins ----------------------------------------
# # Test whether upward shift of 90% quantile is significant within logQMD-bins
# # returns data frame with pval indicating significance level of a positive
# # effect of year.
# df_lqmm_byqmdbin <- calc_lqmm_byqmdbin(data_unm_biome)
# df_lqmm_byqmdbin_including_disturbed <- calc_lqmm_byqmdbin(
#   data_unm_biome_including_disturbed,
#   breaks = df_lqmm_byqmdbin$breaks
# )

# # Build the plot to access internal structure
# gg_lqmm_biome12_byqmdbin <- plot_lqmm_byqmdbin(df_lqmm_byqmdbin$df, df_lqmm_byqmdbin_including_disturbed$df)

# gg_lqmm_biome12_both <- cowplot::plot_grid(
#   gg_lqmm_biome12,
#   gg_lqmm_biome12_byqmdbin,
#   ncol = 1,
#   rel_heights = c(1, 0.6),
#   # labels = c("",  "l"),
#   align = "v",
#   label_y = 1.1
# )
# gg_lqmm_biome12_both

# Publication figures, tables, and numbers  ----------------------------------------------

# Extract plot objects
# df_biome_analysis <- read_rds(here("data/df_biome_analysis.rds"))

df_plots <- df_biome_analysis |> 
  dplyr::select(biome_major, out) |> 
  mutate(
    gg_lqmm = purrr::map(out, "gg_lqmm"),
    gg_coef_filters = purrr::map(out, "gg_coef_filters"),
    gg_fdisturbed = purrr::map(out, "gg_fdisturbed"),
    gg_lqmm_byqmdbin = purrr::map(out, "gg_lqmm_byqmdbin")
  )


## Figure 1 --------------------------------------------------------------------
### Fig 1 only STL ------------------

### Filter effects on 'year' coefficient ---------------------------------------
fig_filters_biomes <- cowplot::plot_grid(
  df_plots$gg_coef_filters[[1]] +
    labs(title = bquote(bold("a") ~ ~"Temperate Forests")) +
    coord_flip(),
  df_plots$gg_coef_filters[[2]] +
    labs(title = bquote(bold("b") ~ ~"Mediterranean Forests")) +
    coord_flip(),
  df_plots$gg_coef_filters[[3]] +
    labs(title = bquote(bold("c") ~ ~"Boreal Forests/Taiga")) +
    coord_flip(),
  df_plots$gg_coef_filters[[4]] +
    labs(title = bquote(bold("d") ~ ~"Tropical & Subtropical Broadleaf Forests")) +
    coord_flip(),
  ncol = 2
)

ggsave(
  filename = here("manuscript/figures/fig_filters_biomes.png"),
  plot = fig_filters_biomes,
  width = 8,
  height = 6
)

ggsave(
  filename = here("manuscript/figures/fig_filters_biomes.pdf"),
  plot = fig_filters_biomes,
  width = 8,
  height = 6
)

### 'year' effect by QMD bin ---------------------------------------
fig_lqmm_byqmdbin_biomes <- cowplot::plot_grid(
  df_plots$gg_lqmm_byqmdbin[[1]] +
    labs(title = bquote(bold("a") ~ ~"Temperate Forests")),
  df_plots$gg_lqmm_byqmdbin[[2]] +
    labs(title = bquote(bold("b") ~ ~"Mediterranean Forests")),
  df_plots$gg_lqmm_byqmdbin[[3]] +
    labs(title = bquote(bold("c") ~ ~"Boreal Forests/Taiga")),
  df_plots$gg_lqmm_byqmdbin[[4]] +
    labs(title = bquote(bold("d") ~ ~"Tropical & Subtropical Broadleaf Forests")),
  ncol = 2
)

ggsave(
  filename = here("manuscript/figures/fig_lqmm_byqmdbin_biomes.png"),
  plot = fig_lqmm_byqmdbin_biomes,
  width = 8,
  height = 6
)

ggsave(
  filename = here("manuscript/figures/fig_lqmm_byqmdbin_biomes.pdf"),
  plot = fig_lqmm_byqmdbin_biomes,
  width = 8,
  height = 6
)

### Disturbance trends ---------------------------------------
fig_disturbance_biomes <- cowplot::plot_grid(
  df_plots$gg_fdisturbed[[1]] +
    labs(title = bquote(bold("a") ~ ~"Temperate Forests")),
  df_plots$gg_fdisturbed[[2]] +
    labs(title = bquote(bold("b") ~ ~"Mediterranean Forests")),
  df_plots$gg_fdisturbed[[3]] +
    labs(title = bquote(bold("c") ~ ~"Boreal Forests/Taiga")),
  df_plots$gg_fdisturbed[[4]] +
    labs(title = bquote(bold("d") ~ ~"Tropical & Subtropical Broadleaf Forests")),
  ncol = 2
)

ggsave(
  filename = here("manuscript/figures/fig_disturbance_biomes.png"),
  plot = fig_disturbance_biomes,
  width = 11,
  height = 8
)

ggsave(
  filename = here("manuscript/figures/fig_disturbance_biomes.pdf"),
  plot = fig_disturbance_biomes,
  width = 11,
  height = 8
)

# ### STL and dots combined ------------------------------------------------------
# legend <- get_legend(
#   gg_lqmm_biome1 +
#     theme(legend.position = "right")
# )

# # Arrange the 9 plots in a 3x3 grid
# fig1_lqmm <- cowplot::plot_grid(
#   gg_lqmm_biome1_both,
#   gg_lqmm_biome2_both,
#   gg_lqmm_biome4_both,
#   gg_lqmm_biome5_both,
#   gg_lqmm_biome6_both,
#   gg_lqmm_biome12_both,
#   ncol = 3
# )

# fig1_lqmm

# # Combine grid and legend
# fig1_lqmm <- cowplot::plot_grid(
#   fig1_lqmm,
#   legend,
#   ncol = 2,
#   rel_widths = c(1, 0.2)
# )

# ggsave(
#   filename = here("manuscript/figures/fig1_lqmm.pdf"),
#   plot = fig1_lqmm,
#   width = 11,
#   height = 12
# )

# ggsave(
#   filename = here("manuscript/figures/fig1_lqmm.png"),
#   plot = fig1_lqmm,
#   width = 11,
#   height = 12
# )


### Fig 1 ALTERNATIVE only STL with interactions  ------------------
fig1_lqmm_int_onlystl <- cowplot::plot_grid(
  gg_lqmm_int_biome1,
  gg_lqmm_int_biome2,
  gg_lqmm_int_biome4,
  gg_lqmm_int_biome5,
  gg_lqmm_int_biome6,
  gg_lqmm_int_biome12,
  ncol = 3
)

fig1_lqmm_int_onlystl <- cowplot::plot_grid(
  fig1_lqmm_int_onlystl,
  legend,
  ncol = 2,
  rel_widths = c(1, 0.2)
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_int_onlystl.pdf"),
  plot = fig1_lqmm_int_onlystl,
  width = 11,
  height = 8
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_int_onlystl.png"),
  plot = fig1_lqmm_int_onlystl,
  width = 11,
  height = 8
)


### Fig 1 only dots ------------------
fig1_lqmm_onlydots <- cowplot::plot_grid(
  gg_lqmm_biome1_byqmdbin,
  gg_lqmm_biome2_byqmdbin,
  gg_lqmm_biome4_byqmdbin,
  gg_lqmm_biome5_byqmdbin,
  gg_lqmm_biome6_byqmdbin,
  gg_lqmm_biome12_byqmdbin,
  ncol = 3,
  labels = letters[1:6]
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_onlydots.pdf"),
  plot = fig1_lqmm_onlydots,
  width = 9,
  height = 5
)

ggsave(
  filename = here("manuscript/figures/fig1_lqmm_onlystl.png"),
  plot = fig1_lqmm_onlydots,
  width = 9,
  height = 5
)

### Number: years covered -------------
df_tmp <- read_rds(here("data/data_unm_undist_biome1.rds")) |>
  bind_rows(
    read_rds(here("data/data_unm_undist_biome2.rds"))) |>
  bind_rows(
    read_rds(here("data/data_unm_undist_biome4.rds"))) |>
  bind_rows(
    read_rds(here("data/data_unm_undist_biome5.rds"))) |>
  bind_rows(
    read_rds(here("data/data_unm_undist_biome6.rds"))) |>
  bind_rows(
    read_rds(here("data/data_unm_undist_biome12.rds")))

df_tmp |>
  ggplot(aes(x = year, y = after_stat(density))) +
  geom_histogram() +
  facet_wrap(~biome)

# total years covered
min(df_tmp$year)
max(df_tmp$year)


## SI Figure: Bootstrapped percent change of N per year ------------------------
df_boot <- df_biome_analysis |>
  dplyr::mutate(df_boot = purrr::map(out, "df_boot")) |>
  dplyr::select(biome_major, df_boot) |>
  tidyr::unnest(df_boot)

df_boot |>
  dplyr::mutate(percent_change = 100 * (exp(estimate) - 1)) |>
  ggplot(aes(
    x = percent_change,
    group = biome_major,
    color = biome_major,
    fill = biome_major
  )) +
  geom_density(alpha = 0.5) +
  scale_fill_manual(
    values = c(
      "Boreal Forests/Taiga" = "dodgerblue4",
      "Mediterranean Forests" = "orangered3",
      "Temperate Forests" = "darkgreen",
      "Tropical & Subtropical Broadleaf Forests" = "springgreen3"
    ),
    na.value = NA,
    breaks = ~ .x[!is.na(.x)],
    name = ""
  ) +
  scale_color_manual(
    values = c(
      "Boreal Forests/Taiga" = "dodgerblue4",
      "Mediterranean Forests" = "orangered3",
      "Temperate Forests" = "darkgreen",
      "Tropical & Subtropical Broadleaf Forests" = "springgreen3"
    ),
    na.value = NA,
    breaks = ~ .x[!is.na(.x)],
    name = ""
  ) +
  theme_classic() +
  labs(
    x = expression(paste(
      "Change in density (%"^{
        -yr
      },
      ")"
    )),
    y = "Density",
    color = "",
    fill = ""
  ) +
  theme(
    legend.position = "bottom"
  )

ggsave(
  filename = here("manuscript/figures/distribution_percent_change.pdf"),
  width = 8,
  height = 4
)

# table of bootstrapped estimates for coefficient and percent change
summary_stats <- df_boot |>
  mutate(percent_change = 100*(exp(estimate) - 1)) |>
  ungroup() |>
  group_by(biome) %>%
  summarise(
    estimate_mean = mean(estimate),
    estimate_sd = sd(estimate),
    estimate_ci_low = quantile(estimate, 0.025),
    estimate_ci_high = quantile(estimate, 0.975),

    percent_change_mean = mean(percent_change),
    percent_change_sd = sd(percent_change),
    percent_change_ci_low = quantile(percent_change, 0.025),
    percent_change_ci_high = quantile(percent_change, 0.975),

    .groups = "drop"
  )

write_csv(summary_stats, file = here("data/summary_stats.csv"))

create_table_latex(
  summary_stats |>
    dplyr::select(
      Biome = biome,
      Mean = percent_change_mean,
      SD = percent_change_sd
      ),
    caption = "Percentage change of forest stand density.",
    filn = here("manuscript/tables/table_percentage_change.tex")
    # align = c("p{0.1cm}", "p{5cm}", "p{7cm}")
    )

## SI Figure: Disturbed plots --------------------------------------------------
cowplot::plot_grid(
  gg_fdisturbed_biome1,
  gg_fdisturbed_biome2,
  gg_fdisturbed_biome4,
  gg_fdisturbed_biome5,
  gg_fdisturbed_biome6,
  gg_fdisturbed_biome12,
  ncol = 2,
  labels = letters
)

ggsave(
  filename = here("manuscript/figures/fdisturbed.pdf"),
  width = 9,
  height = 9
)

## Table: datasets
df_datasets <- data_unm |>
  mutate(dataset = harmonise_dataset_names(dataset)) |>
  group_by(dataset) |>
  summarise(count = n()) |>
  arrange(-count) |>
  rename(Dataset = dataset, N = count) |>
  mutate(Description = "", Reference = "")

create_table_latex(
  df_datasets,
  caption = "Constituent forest dataset sizes and descriptions.",
  filn = here("manuscript/tables/datasets.tex")
  # align = c("p{0.1cm}", "p{5cm}", "p{7cm}")
)
