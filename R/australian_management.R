# Query published polygons only. Raw plot coordinates stay local.
read_aus_arcgis_layer <- function(layer, fields, path, where = "1=1", page_size = 2500L) {
  if (nzchar(path)) return(sf::st_read(path, quiet = TRUE))

  query <- function(...) {
    params <- c(where = where, ...)
    encoded <- vapply(params, utils::URLencode, character(1), reserved = TRUE)
    paste0(layer, "/query?", paste(names(params), encoded, sep = "=", collapse = "&"))
  }
  count <- jsonlite::fromJSON(query(returnCountOnly = "true", f = "json"))$count
  if (length(count) != 1L || count < 1L) stop("Could not count features in ", layer)
  pages <- lapply(seq.int(0L, count - 1L, by = page_size), function(offset) {
    sf::st_read(query(
      outFields = paste(c("OBJECTID", fields), collapse = ","),
      orderByFields = "OBJECTID", resultOffset = offset, resultRecordCount = page_size,
      outSR = "4326", geometryPrecision = "6", f = "geojson"
    ), quiet = TRUE)
  })
  polygons <- do.call(rbind, pages)
  if (nrow(polygons) != count || !"OBJECTID" %in% names(polygons) || anyDuplicated(polygons$OBJECTID)) {
    stop("Incomplete or duplicated polygon download from ", layer)
  }
  polygons
}

aus_plot_source <- function(plot_id) {
  id <- suppressWarnings(as.numeric(as.character(plot_id)))
  case_when(
    between(id, 75000000, 75774001) ~ "aus_vic",
    between(id, 74000000, 74727999) | between(id, 74872000, 74999999) |
      between(id, 80000000, 80096999) ~ "aus_nsw",
    between(id, 76000000, 76999999) ~ "aus_tas",
    between(id, 73000000, 73108999) ~ "aus_qld",
    between(id, 73200000, 73219999) ~ "aus_qld_rain",
    between(id, 73220000, 73455999) ~ "aus_north",
    between(id, 78001000, 79248999) ~ "aus_mono",
    between(id, 79249000, 79307999) ~ "aus_tern"
  )
}

pool_aus_datasets <- function(dataset) {
  sources <- c(
    "aus_vic", "aus_nsw", "aus_tas", "aus_qld", "aus_qld_rain",
    "aus_north", "aus_mono", "aus_tern"
  )
  dplyr::if_else(dataset %in% sources, "aus_plots", dataset)
}

read_aus_management_layers <- function() {
  # Set the *_FILE variables to local exports for an offline run.
  list(
    protected_areas = read_aus_arcgis_layer(
      "https://gis.environment.gov.au/gispubmap/rest/services/ogc_services/CAPAD/FeatureServer/0",
      c("STATE", "NAME", "TYPE_ABBR", "ENVIRON", "NRS_PA", "IUCN", "GAZ_DATE", "LATEST_GAZ"),
      Sys.getenv("AUS_CAPAD_PARKS_FILE"),
      where = paste(
        "ENVIRON IN ('T','B') AND (",
        "(STATE IN ('NT','WA') AND TYPE_ABBR IN ('CP','NAP','NP','NPC')) OR",
        "(STATE = 'NSW' AND TYPE_ABBR IN ('NP','CCAZ1','NR','SCA','CCAZ3','REP')) OR",
        "(STATE IN ('VIC','TAS','QLD') AND NRS_PA = 'Y' AND IUCN = 'II'))"
      )
    ),
    nsw_old_growth = read_aus_arcgis_layer(
      "https://mapprod2.environment.nsw.gov.au/arcgis/rest/services/IFOA/Coastal_IFOA_ESAonly/MapServer/11",
      character(), Sys.getenv("AUS_NSW_OLD_GROWTH_FILE")
    ),
    vic_logging = read_aus_arcgis_layer(
      "https://biod-gis.mapshare.vic.gov.au/arcgis/rest/services/NatureKit/ReferenceMaps/MapServer/28",
      "SEASON", Sys.getenv("AUS_VIC_LOGGING_FILE"), page_size = 10000L
    )
  )
}

aus_gazettal_year <- function(date) {
  # ArcGIS REST can return the date as milliseconds since the Unix epoch.
  if (is.numeric(date)) date <- as.POSIXct(date / 1000, origin = "1970-01-01", tz = "UTC")
  as.integer(substr(as.character(date), 1L, 4L))
}

match_aus_protected_areas <- function(plots, layers) {
  baseline_sources <- c("aus_vic", "aus_tas", "aus_qld")
  required <- c("STATE", "NAME", "TYPE_ABBR", "ENVIRON", "NRS_PA", "IUCN", "GAZ_DATE", "LATEST_GAZ")
  missing <- setdiff(required, names(layers$protected_areas))
  if (length(missing)) stop("CAPAD layer is missing fields: ", paste(missing, collapse = ", "))

  points <- plots |>
    filter(is.finite(longitude), is.finite(latitude)) |>
    distinct(plotID, longitude, latitude) |>
    mutate(source = aus_plot_source(plotID)) |>
    sf::st_as_sf(coords = c("longitude", "latitude"), crs = 4326) |>
    sf::st_transform(3577)

  parks <- layers$protected_areas |>
    filter(
      ENVIRON %in% c("T", "B"),
      (STATE %in% c("NT", "WA") & TYPE_ABBR %in% c("CP", "NAP", "NP", "NPC")) |
        (STATE == "NSW" & TYPE_ABBR %in% c("NP", "CCAZ1", "NR", "SCA", "CCAZ3", "REP")) |
        (STATE %in% c("VIC", "TAS", "QLD") & NRS_PA == "Y" & IUCN == "II")
    ) |>
    transmute(
      state = STATE, area = NAME,
      original_gazettal = aus_gazettal_year(GAZ_DATE),
      latest_gazettal = aus_gazettal_year(LATEST_GAZ)
    ) |>
    sf::st_transform(3577) |>
    sf::st_make_valid()
  park_matches <- sf::st_join(points, parks, left = FALSE)

  census_history <- plots |>
    filter(is.finite(year)) |>
    summarise(
      first_year = floor(min(year)),
      last_year = floor(max(year)),
      .by = plotID
    )
  # A post-census amendment can change which plots the current boundary covers.
  pre_census_parks <- park_matches |>
    filter(source %in% baseline_sources, source == paste0("aus_", tolower(state))) |>
    inner_join(census_history, by = "plotID", relationship = "many-to-one") |>
    filter(original_gazettal < first_year, latest_gazettal < first_year)

  # For Victoria, Tasmania and Queensland, use the original Victorian screen
  # for recorded interventions or losses in addition to baseline protection.
  recorded <- plots |>
    filter(!is.na(year_last_management) | TreesPerHectareThinned > 0) |>
    distinct(plotID)
  baseline_matches <- pre_census_parks |>
    anti_join(recorded, by = "plotID")
  logging <- layers$vic_logging |>
    transmute(harvest_year = suppressWarnings(as.integer(substr(SEASON, 1L, 4L)))) |>
    sf::st_transform(3111) |>
    sf::st_make_valid() |>
    sf::st_transform(3577)
  logged <- baseline_matches |>
    filter(state == "VIC") |>
    sf::st_join(logging, left = FALSE) |>
    filter(harvest_year <= last_year) |>
    sf::st_drop_geometry() |>
    distinct(plotID)
  baseline_matches <- baseline_matches |>
    anti_join(logged, by = "plotID") |>
    mutate(basis = "CAPAD protected before first census")

  fallback_parks <- park_matches |>
    filter(!source %in% c(baseline_sources, "aus_nsw"), state %in% c("NT", "WA", "NSW")) |>
    mutate(basis = "CAPAD park")

  nsw_old_growth <- layers$nsw_old_growth |>
    sf::st_transform(3577) |>
    sf::st_make_valid()
  # Mapped old growth is the sole spatial criterion for the NSW inventory.
  old_growth_points <- filter(points, !source %in% baseline_sources)
  old_growth_matches <- old_growth_points[lengths(sf::st_intersects(old_growth_points, nsw_old_growth)) > 0L, ] |>
    mutate(state = "NSW", area = NA_character_, basis = "NSW EPA High Conservation Value Old Growth")

  bind_rows(lapply(
    list(baseline_matches, fallback_parks, old_growth_matches),
    sf::st_drop_geometry
  )) |>
    distinct(plotID, state, area, basis)
}

classify_aus_management <- function(plots, protected_plot_ids = character()) {
  # Keep the full census date for thinning checks. Management years have
  # annual precision, so only a strictly earlier year establishes prior use.
  plots |>
    group_by(plotID) |>
    summarise(
      first_census = if (all(is.na(year))) NA_real_ else min(year, na.rm = TRUE),
      thinned_after_first = any(year > first_census & TreesPerHectareThinned > 0, na.rm = TRUE),
      dated_management = any(year_last_management >= floor(first_census), na.rm = TRUE),
      has_management_year = any(!is.na(year_last_management)),
      prior_interval = {
        prior_years <- year_last_management[which(year_last_management < floor(first_census))]
        if (length(prior_years)) floor(first_census) - max(prior_years) else NA_real_
      },
      .groups = "drop"
    ) |>
    mutate(
      source = aus_plot_source(plotID),
      management = case_when(
        thinned_after_first | dated_management ~ 1L,
        is.na(first_census) & has_management_year ~ NA_integer_,
        TRUE ~ 0L
      ),
      management_cat = case_when(
        source == "aus_mono" | !is.na(prior_interval) ~ 1L,
        # Site-level evidence takes precedence over mapped tenure.
        # EP9 (Robson Creek) and EP38 (The Crater): Graham (2006) and
        # Bauman et al. (2022) give approximate timing only.
        plotID %in% c("73203001", "73214001") ~ 3L,
        source == "aus_qld_rain" ~ 2L,
        # TERN: Calperum is recent post-fire regrowth and Tumbarumba is
        # managed for timber production. Their plot-level histories are undated.
        plotID %in% c("79251001", "79290001") ~ 3L,
        # Boyagin is remnant woodland in a nature reserve. Bauman et al.
        # (2022) identify the Cape Tribulation crane plot as old-growth.
        plotID %in% c("79250001", "79253001") ~ 2L,
        as.character(plotID) %in% as.character(protected_plot_ids) ~ 2L,
        TRUE ~ 3L
      ),
      management_since_census1_yrs = if_else(management_cat == 1L, prior_interval, NA_real_)
    ) |>
    select(plotID, management, management_since_census1_yrs, management_cat)
}
