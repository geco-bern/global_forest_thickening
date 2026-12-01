# Run from the project root: Rscript tests/test_australian_management.R
suppressPackageStartupMessages(library(dplyr))
source("R/australian_management.R")
expressions <- as.list(parse("analysis/01_process_data_orig.R"))
assignment <- function(name) {
  Filter(function(expr) {
    is.call(expr) && identical(expr[[1]], as.name("<-")) &&
      identical(expr[[2]], as.name(name))
  }, expressions)
}
prepare <- function(data, protected_plot_ids = character()) {
  env <- new.env()
  env$aus_plots <- data
  env$aus_management <- classify_aus_management(data, protected_plot_ids)
  eval(tail(assignment("aus_plots"), 1L)[[1L]], env)
  env$aus_plots
}
stand <- tibble(
  plotID = rep(c("early", "late", "same_year", "during", "after", "mixed"), each = 2),
  year = c(1950, 1960, rep(c(2000, 2010), 5)),
  year_last_management = c(1940, 1940, 1980, 1980, 2000, 2000,
                           2005, 2005, 2020, 2020, 1980, 2005),
  longitude = 150, latitude = -30, TreesPerHectareAHC1_2 = 100,
  TreesPerHectareThinned = 0,
  DBHqAHC1_2_cm = 20, BasalAreaAHC1_2_m2perha = 10,
  plot_size = 1, dominant_species = "test", AbovegroundAHC1_2_Mgperha = 50
)
result <- prepare(stand)
stopifnot(
  identical(result$management, rep(c(0L, 0L, 1L, 1L, 1L, 1L), each = 2)),
  identical(result$management_since_census1_yrs, c(10, 10, 20, 20, rep(NA_real_, 6), 20, 20)),
  identical(result$management_cat, rep(c(1L, 1L, 3L, 3L, 3L, 1L), each = 2)),
  !is_grouped_df(result),
  nrow(result) == nrow(stand),
  identical(result, prepare(stand[nrow(stand):1, ])[nrow(stand):1, ])
)
missing_dates <- bind_rows(
  stand[1:2, ] |> mutate(plotID = "missing", year_last_management = NA_real_),
  stand[1:2, ] |> mutate(plotID = "partly_missing", year_last_management = c(NA, 1940)),
  stand[1:2, ] |> mutate(plotID = "managed_missing", year_last_management = c(NA, 1955))
)
missing_result <- prepare(missing_dates)
stopifnot(
  identical(missing_result$management, c(0L, 0L, 0L, 0L, 1L, 1L)),
  identical(missing_result$management_since_census1_yrs,
            c(NA_real_, NA_real_, 10, 10, NA_real_, NA_real_)),
  identical(missing_result$management_cat, rep(c(3L, 1L, 3L), each = 2))
)
decimal <- stand[1:2, ] |>
  mutate(year = c(2000.25, 2005.5), year_last_management = 2000)
decimal_result <- prepare(decimal)
stopifnot(all(decimal_result$management == 1L),
          all(is.na(decimal_result$management_since_census1_yrs)),
          all(decimal_result$management_cat == 3L))
earlier_decimal <- prepare(decimal |> mutate(year_last_management = 1998))
stopifnot(all(earlier_decimal$management == 0L),
          all(earlier_decimal$management_since_census1_yrs == 2))
# Conflicting earlier dates use the latest event for every census, including
# rows where the date is absent. All three management fields must be constant.
conflicting <- stand[1:2, ] |>
  mutate(year_last_management = c(1930, 1940))
conflicting_result <- prepare(conflicting)
stopifnot(all(conflicting_result$management_since_census1_yrs == 10))

thinning <- bind_rows(
  decimal |> mutate(plotID = "first_only", year_last_management = NA_real_,
                     TreesPerHectareThinned = c(4, NA_real_)),
  decimal |> mutate(plotID = "within_year", year = c(2000.25, 2000.5),
                     year_last_management = NA_real_, TreesPerHectareThinned = c(NA_real_, 4)),
  decimal |> mutate(plotID = "dated_then_thinned", year_last_management = 1980,
                     TreesPerHectareThinned = c(0, 4))
)
thinning_result <- prepare(thinning)
stopifnot(
  identical(thinning_result$management, rep(c(0L, 1L, 1L), each = 2)),
  identical(thinning_result$management_cat, rep(c(3L, 3L, 1L), each = 2)),
  identical(thinning_result$management_since_census1_yrs, c(rep(NA_real_, 4), 20, 20))
)

# Check every inclusive source boundary, including the gaps in NSW.
source_ranges <- tribble(
  ~first_id, ~last_id, ~source,
  75000000, 75774001, "aus_vic",
  74000000, 74727999, "aus_nsw",
  74872000, 74999999, "aus_nsw",
  80000000, 80096999, "aus_nsw",
  76000000, 76999999, "aus_tas",
  73000000, 73108999, "aus_qld",
  73200000, 73219999, "aus_qld_rain",
  73220000, 73455999, "aus_north",
  78001000, 79248999, "aus_mono",
  79249000, 79307999, "aus_tern"
)
stopifnot(
  identical(aus_plot_source(source_ranges$first_id), source_ranges$source),
  identical(aus_plot_source(as.character(source_ranges$last_id)), source_ranges$source),
  all(is.na(aus_plot_source(c(74728000, 74871999, 80097000, NA)))),
  identical(
    pool_aus_datasets(c(source_ranges$source, "aus_plots", "rainfor", NA_character_)),
    c(rep("aus_plots", nrow(source_ranges) + 1L), "rainfor", NA_character_)
  )
)

source_cases <- tribble(
  ~plotID,    ~category,
  "75000001", 2L, # Qualifying Victoria protection
  "74000001", 3L, # Unresolved NSW history
  "76000001", 1L, # Dated Tasmanian intervention before the first census
  "73000001", 3L, # Unresolved Queensland history
  "73203001", 3L, # EP9
  "73214001", 3L, # EP38
  "73200001", 2L, # Other Bradford rainforest plot
  "73220001", 2L, # Protected northern plot
  "73221001", 3L, # Northern plot with unresolved history
  "78001001", 1L, # Even-aged monoculture without a prior date
  "78002001", 1L, # Even-aged monoculture with a prior date
  "79249001", 2L, # TERN site qualifying by mapped protection
  "79250001", 2L, # Boyagin
  "79251001", 3L, # Calperum regrowth
  "79253001", 2L, # Cape Tribulation canopy crane
  "79290001", 3L  # Managed Tumbarumba site
)
source_plots <- decimal[rep(1:2, nrow(source_cases)), ] |>
  mutate(
    plotID = rep(source_cases$plotID, each = 2),
    year_last_management = if_else(plotID %in% c("76000001", "78002001"), 1980, NA_real_),
    TreesPerHectareThinned = if_else(plotID == "74000001" & year == 2005.5, 4, 0)
  )
protected <- setdiff(source_cases$plotID, c(
  "74000001", "73000001", "73200001", "73221001", "79250001", "79253001"
))
source_result <- prepare(source_plots, protected)
stopifnot(
  identical(source_result$management_cat, rep(source_cases$category, each = 2)),
  identical(source_result$management, as.integer(source_result$plotID == "74000001")),
  identical(source_result$management_since_census1_yrs,
            if_else(source_result$plotID %in% c("76000001", "78002001"), 20, NA_real_))
)

box <- function(lon) sf::st_polygon(list(rbind(
  c(lon - 0.1, -30.1), c(lon + 0.1, -30.1), c(lon + 0.1, -29.9),
  c(lon - 0.1, -29.9), c(lon - 0.1, -30.1)
)))
park_table <- tribble(
  ~lon, ~STATE, ~TYPE_ABBR, ~NAME,                     ~latest,
   130, "NT",   "NAP",     "NT park",                        2010,
   131, "WA",   "CP",      "WA park",                        2010,
   132, "NSW",  "SCA",     "NSW conservation",               2010,
   133, "NSW",  "FLR",     "NSW flora reserve",              1980,
   135, "VIC",  "NP",      "VIC baseline park",             1980,
   136, "VIC",  "NP",      "VIC amended after baseline",     2002,
   137, "VIC",  "NP",      "VIC logged through monitoring", 1980,
   138, "VIC",  "NP",      "VIC logged after monitoring",   1980,
   139, "VIC",  "NP",      "VIC first-census loss",          1980,
   140, "TAS",  "NP",      "TAS amended after baseline",     2002,
   141, "TAS",  "NP",      "TAS baseline park",              1980,
   142, "NSW",  "NP",      "NSW baseline park in old growth", 1980,
   143, "NSW",  "NP",      "NSW baseline park alone",        1980,
   144, "NSW",  "NP",      "NSW amended in baseline year",   2000,
   146, "QLD",  "NP",      "QLD baseline park",              1980,
   147, "QLD",  "NP",      "QLD amended after baseline",     2002
) |>
  mutate(
    ENVIRON = "T", NRS_PA = "Y", IUCN = "II",
    GAZ_DATE = as.Date("1970-01-01"),
    LATEST_GAZ = as.Date(paste0(latest, "-01-01"))
  )
parks <- sf::st_sf(park_table, geometry = sf::st_sfc(lapply(park_table$lon, box), crs = 4326))
layers <- list(
  protected_areas = parks,
  nsw_old_growth = sf::st_sfc(box(134), box(142), box(144), box(145), crs = 4326),
  vic_logging = sf::st_sf(
    SEASON = c("2005/06", "2006/07"),
    geometry = sf::st_sfc(box(137), box(138), crs = 4326)
  )
)
spatial_cases <- tribble(
  ~plotID,    ~longitude, ~category,
  "73220001",        130,        2L, # Northern fallback
  "79255001",        131,        2L, # TERN fallback
  "79252001",        132,        2L, # NSW park fallback for a TERN plot
  "74000001",        133,        3L, # Flora reserve alone
  "79257001",        134,        2L, # NSW old-growth fallback for a TERN plot
  "75000001",        135,        2L, # Qualifying VIC plot
  "75001001",        136,        3L, # Later change to park
  "75002001",        137,        3L, # Harvest season starts by last census
  "75003001",        138,        2L, # Harvest season starts after last census
  "75004001",        139,        3L, # Loss recorded at first census
  "76000001",        140,        3L, # Later change to park
  "76001001",        141,        2L, # Early park with no records of removals
  "74001001",        142,        2L, # NSW mapped old growth and baseline protection
  "74002001",        143,        3L, # NSW pre-census protection alone
  "74003001",        144,        2L, # Old growth and same-year amendment
  "74004001",        145,        2L, # NSW old growth alone
  "73000001",        146,        2L, # Early park with no records of removals
  "73001001",        147,        3L, # Later change to park
  "79258001",         NA,        3L  # Missing location
)
spatial_plots <- decimal[rep(1:2, nrow(spatial_cases)), ] |>
  mutate(
    plotID = rep(spatial_cases$plotID, each = 2),
    longitude = rep(spatial_cases$longitude, each = 2),
    year_last_management = NA_real_,
    TreesPerHectareThinned = if_else(plotID == "75004001" & year == 2000.25, 4, 0)
  ) |>
  bind_rows(decimal |> mutate(
    plotID = "74006001", longitude = c(143, 145), year_last_management = NA_real_
  ))
protected_matches <- match_aus_protected_areas(spatial_plots, layers)
spatial_result <- prepare(spatial_plots, protected_matches$plotID)
stopifnot(
  setequal(protected_matches$plotID, c(spatial_cases$plotID[spatial_cases$category == 2L], "74006001")),
  n_distinct(protected_matches$basis) == 3L,
  identical(spatial_result$management_cat, c(rep(spatial_cases$category, each = 2), 2L, 2L))
)

for (data in list(result, missing_result, decimal_result, earlier_decimal,
                  conflicting_result, thinning_result, source_result, spatial_result)) {
  labels <- data |> distinct(plotID, management, management_since_census1_yrs, management_cat)
  stopifnot(nrow(labels) == n_distinct(data$plotID))
}
cat("Australian source histories, protected-area overlays, and thinning checks passed.\n")
