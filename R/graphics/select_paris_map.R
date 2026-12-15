# ---- Extended Compromise Candidate Screener (Regional Overlap + PhyloPic) ----
library(dplyr)
library(rphylopic)
library(sf)
library(stringr)
library(tibble)
library(tidyr)

sf::sf_use_s2(FALSE)

rd <- syntopy_predictors$route_data
ar <- syntopy_predictors$age_range_pred
sd <- syntopy_predictors$stop_data

# 1. Stop-level co-occurrence summary per pair_id (for the 50-stop zoom inset)
stop_summary <- sd |>
  dplyr::group_by(pair_id) |>
  dplyr::summarise(
    n_stop_routes = sum(k > 0, na.rm = TRUE),
    max_stop_k    = max(k, na.rm = TRUE),
    .groups       = "drop"
  )

# 2. Join route counts with `age_range_pred` (`sympatry`, `symmetry`, `pair_age`)
joined_df <- rd |>
  dplyr::left_join(
    ar |> dplyr::select(pair_id, dplyr::any_of(c("sympatry", "symmetry", "pair_age", "cen_dist"))),
    by = "pair_id"
  ) |>
  dplyr::left_join(stop_summary, by = "pair_id") |>
  dplyr::mutate(
    n_stop_routes = dplyr::coalesce(n_stop_routes, 0L),
    only1         = m1 - k,
    only2         = m2 - k,
    neither       = N - (m1 + m2 - k),
    balance       = pmin(k, only1, only2)
  )

cat(sprintf("Step 1 - Total pairs in route_data: %d\n", nrow(joined_df)))

# 3. Widened route & symmetry filter (25–160 routes, all 3 occupied classes >= 3)
pre_candidates <- joined_df |>
  dplyr::filter(
    N >= 25, N <= 160,
    k >= 3,
    only1 >= 3,
    only2 >= 3,
    n_stop_routes >= 1,
    !is.na(sympatry),
    !is.na(symmetry)
  )

cat(sprintf("Step 2 - Pairs passing widened route & stop filters (25 <= N <= 160): %d\n", nrow(pre_candidates)))

# 4. Measure overlap polygon bounding-box span (degrees) from `import_data$ranges`
get_range_4326 <- function(ranges_obj, sp_target) {
  sp_variants <- c(sp_target, gsub(" ", "_", sp_target))
  clean_sf <- function(obj) {
    if (inherits(obj, "Spatial")) obj <- sf::st_as_sf(obj)
    if (inherits(obj, "sfc"))     obj <- sf::st_sf(geometry = obj)
    if (!inherits(obj, "sf"))      return(NULL)
    seas_hits <- intersect(c("seasonal", "season", "SEASONAL", "presence_type"), names(obj))
    if (length(seas_hits) > 0) {
      sc <- seas_hits[1]
      if (is.numeric(obj[[sc]])) {
        obj <- dplyr::filter(obj, .data[[sc]] %in% c(1, 2))
      } else {
        obj <- dplyr::filter(obj, stringr::str_detect(tolower(as.character(.data[[sc]])), "resident|breeding"))
      }
    }
    if (nrow(obj) == 0) return(NULL)
    if (is.na(sf::st_crs(obj))) sf::st_crs(obj) <- 4326 else obj <- sf::st_transform(obj, 4326)
    obj |> sf::st_make_valid() |> sf::st_buffer(0) |> sf::st_union() |> sf::st_as_sf()
  }

  if (inherits(ranges_obj, c("sf", "Spatial"))) {
    if (inherits(ranges_obj, "Spatial")) ranges_obj <- sf::st_as_sf(ranges_obj)
    sp_hits <- intersect(c("sci_name", "SCINAME", "species", "binomial", "Species"), names(ranges_obj))
    return(clean_sf(dplyr::filter(ranges_obj, .data[[sp_hits[1]]] %in% sp_variants)))
  }
  if (is.list(ranges_obj)) {
    name_hits <- intersect(sp_variants, names(ranges_obj))
    if (length(name_hits) > 0) {
      matched <- ranges_obj[[name_hits[1]]]
      if (is.list(matched) && !inherits(matched, c("sf", "sfc", "Spatial"))) {
        parts <- Filter(Negate(is.null), lapply(matched, clean_sf))
        if (length(parts) > 0) return(do.call(rbind, parts) |> sf::st_make_valid() |> sf::st_buffer(0) |> sf::st_union() |> sf::st_as_sf())
      }
      return(clean_sf(matched))
    }
    parts <- lapply(ranges_obj, function(el) {
      if (inherits(el, "Spatial")) el <- sf::st_as_sf(el)
      if (inherits(el, "sf")) {
        sp_hits <- intersect(c("sci_name", "SCINAME", "species", "binomial", "Species"), names(el))
        if (length(sp_hits) == 0) return(NULL)
        return(clean_sf(dplyr::filter(el, .data[[sp_hits[1]]] %in% sp_variants)))
      }
      NULL
    })
    parts <- Filter(Negate(is.null), parts)
    if (length(parts) > 0) return(do.call(rbind, parts) |> sf::st_make_valid() |> sf::st_buffer(0) |> sf::st_union() |> sf::st_as_sf())
  }
  NULL
}

measure_overlap_span <- function(s1, s2) {
  r1 <- tryCatch(get_range_4326(import_data$ranges, s1), error = function(e) NULL)
  r2 <- tryCatch(get_range_4326(import_data$ranges, s2), error = function(e) NULL)
  if (is.null(r1) || is.null(r2)) return(tibble::tibble(lon_span = NA_real_, lat_span = NA_real_))
  ov <- suppressWarnings(sf::st_intersection(sf::st_geometry(r1), sf::st_geometry(r2)))
  if (length(ov) == 0 || sf::st_is_empty(ov)) return(tibble::tibble(lon_span = 0, lat_span = 0))
  bb <- sf::st_bbox(ov)
  tibble::tibble(
    lon_span = round(as.numeric(bb["xmax"] - bb["xmin"]), 1),
    lat_span = round(as.numeric(bb["ymax"] - bb["ymin"]), 1)
  )
}

spanned_candidates <- pre_candidates |>
  dplyr::rowwise() |>
  dplyr::mutate(span_tbl = list(measure_overlap_span(sp1, sp2))) |>
  dplyr::ungroup() |>
  tidyr::unnest(span_tbl)

# Keep meso-scale contact zones (exclude tiny <4° slivers & huge >30° transcontinental bands)
regional_candidates <- spanned_candidates |>
  dplyr::filter(
    !is.na(lon_span),
    lon_span >= 4.0, lon_span <= 30.0,
    lat_span >= 3.0, lat_span <= 22.0
  )

cat(sprintf("Step 3 - Meso-scale regional pairs (4° <= lon_span <= 30°): %d\n", nrow(regional_candidates)))

# Safety fallback: if < 5 pairs meet the 4°–30° window, keep all non-transcontinental pairs (< 38°)
if (nrow(regional_candidates) < 5) {
  regional_candidates <- spanned_candidates |>
    dplyr::filter(!is.na(lon_span), lon_span > 0, lon_span <= 38.0)
}

# 5. Soft compromise ranking (moderate-low sympatry, high symmetry, N ~ 60, span ~ 12°)
ranked_compromise <- regional_candidates |>
  dplyr::mutate(
    dist_ideal_N     = abs(N - 60) / 60,
    dist_ideal_span  = abs(lon_span - 12) / 14,
    rank_sympatry    = dplyr::percent_rank(sympatry),               # prefers smaller sympatry
    rank_symmetry    = dplyr::percent_rank(dplyr::desc(symmetry)),  # prefers symmetrical ranges
    rank_balance     = dplyr::percent_rank(dplyr::desc(balance)),   # prefers balanced k / only1 / only2
    score            = 0.25 * dist_ideal_N +
      0.25 * dist_ideal_span +
      0.20 * rank_sympatry +
      0.15 * rank_symmetry +
      0.15 * rank_balance
  ) |>
  dplyr::arrange(score)

# 6. Check PhyloPic across ALL ranked candidates (species-level AND genus-level fallback)
check_phylopic_tier <- function(sp_name) {
  # Tier 1: Exact species binomial
  u_sp <- tryCatch(suppressMessages(rphylopic::get_uuid(name = sp_name, n = 1)), error = function(e) NULL)
  if (!is.null(u_sp) && length(u_sp) > 0 && !is.na(u_sp[1])) {
    return(tibble::tibble(uuid = as.character(u_sp[1]), match_level = "species"))
  }
  # Tier 2: Genus fallback
  genus_nm <- strsplit(sp_name, " ")[[1]][1]
  u_gen <- tryCatch(suppressMessages(rphylopic::get_uuid(name = genus_nm, n = 1)), error = function(e) NULL)
  if (!is.null(u_gen) && length(u_gen) > 0 && !is.na(u_gen[1])) {
    return(tibble::tibble(uuid = as.character(u_gen[1]), match_level = "genus"))
  }
  tibble::tibble(uuid = NA_character_, match_level = "none")
}

compromise_table <- ranked_compromise |>
  dplyr::rowwise() |>
  dplyr::mutate(
    p1 = list(check_phylopic_tier(sp1)),
    p2 = list(check_phylopic_tier(sp2))
  ) |>
  dplyr::ungroup() |>
  dplyr::mutate(
    uuid_sp1         = purrr::map_chr(p1, "uuid"),
    level_sp1        = purrr::map_chr(p1, "match_level"),
    uuid_sp2         = purrr::map_chr(p2, "uuid"),
    level_sp2        = purrr::map_chr(p2, "match_level"),
    phylopic_exact   = (level_sp1 == "species") & (level_sp2 == "species"),
    phylopic_usable  = !is.na(uuid_sp1) & !is.na(uuid_sp2)
  ) |>
  dplyr::select(-p1, -p2)

cat("\n--- Top 25 Compromise Candidate Pairs ---\n")
print(
  compromise_table |>
    dplyr::select(
      sp1, sp2, N, k, only1, only2, neither,
      lon_span, lat_span, sympatry, symmetry, n_stop_routes,
      level_sp1, level_sp2
    ),
  n = 25
)

# Prioritize exact species PhyloPic matches, then genus-usable PhyloPic matches, then top compromise pair
best_compromise <- compromise_table |>
  dplyr::arrange(dplyr::desc(phylopic_exact), dplyr::desc(phylopic_usable), score)

if (nrow(best_compromise) > 0) {
  top <- best_compromise[1, ]
  cat(sprintf(
    "\nPlotting #1 compromise pair: %s (%s) vs. %s (%s) | N = %d | span = %.1f° x %.1f° | sympatry = %.3f | symmetry = %.3f\n",
    top$sp1, top$level_sp1, top$sp2, top$level_sp2,
    top$N, top$lon_span, top$lat_span, top$sympatry, top$symmetry
  ))
  plot_pair_route_map(
    top$sp1,
    top$sp2,
    palette = "set4_gold_indigo_crimson"
  )
}

plot_pair_route_map(best_compromise$sp1[3], best_compromise$sp2[3], palette = "set4_gold_indigo_crimson")


plot_pair_route_map(best_compromise$sp1[4], best_compromise$sp2[4], palette = "set4_gold_indigo_crimson")

# 1. Test Cardinalis sinuatus vs. Cardinalis cardinalis with 14 km jitter & 0.78 point opacity
plot_pair_route_map(
  "Cardinalis sinuatus",
  "Cardinalis cardinalis",
  palette     = "set4_gold_indigo_crimson",
  jitter_km   = 50,
  point_alpha = 1
)

# 2. If South Texas still feels too dense, run Passerina ciris vs. P. versicolor (no jitter needed)
# plot_pair_route_map(
#   "Passerina ciris",
#   "Passerina versicolor",
#   palette     = "set4_gold_indigo_crimson",
#   jitter_km   = 0,
#   point_alpha = 0.85
# )
