library(sf)
library(dplyr)
library(assertthat)
library(tibble)

#' Calculate Overlap-Route Mean of an Environmental Variable for a Species Pair
#'
#' Extracts BBS routes within the geographic range overlap of two species and
#' calculates the mean of a chosen environmental variable.
#'
#' @param variable_df Dataframe containing RTENO, Year, and the target variable column
#' @param variable_name Character string naming the variable column in variable_df
#' @param sp1 Scientific name of species 1
#' @param sp2 Scientific name of species 2
#' @param range_list Named list of sf range objects
#' @param bbs_dat Spatial sf object of BBS observations (RTENO, Year, Scientific_Name, geometry)
#' @param season_filter Seasons to include (default: c("breeding", "resident"))
#' @param route_subset Which routes in overlap to average over:
#'   "all_overlap" (all BBS routes in range overlap, matching Remeš & Harmáčková),
#'   "either_present" (routes in overlap where sp1 or sp2 was recorded), or
#'   "both_present" (routes in overlap where both sp1 and sp2 co-occurred)
#' @param level Whether to average equally across unique routes ("route", default)
#'   or across all route-year combinations ("route_year")
#'
#' @return A 1-row tibble with the pair names, route/survey counts, and variable mean
calculate_pair_var <- function(
    variable_df,
    variable_name,
    sp1,
    sp2,
    range_list,
    bbs_dat,
    season_filter = c("breeding", "resident"),
    route_subset = c("all_overlap", "either_present", "both_present"),
    level = c("route", "route_year")
) {
  route_subset <- match.arg(route_subset)
  level <- match.arg(level)

  # --- Assertions ---
  assert_that(is.character(variable_name) && length(variable_name) == 1 && nchar(variable_name) > 0,
              msg = "variable_name must be a non-empty character string.")
  assert_that(all(c("RTENO", "Year", variable_name) %in% names(variable_df)),
              msg = paste("variable_df must contain RTENO, Year, and", variable_name))
  assert_that(is.character(sp1) && length(sp1) == 1 && nchar(sp1) > 0,
              msg = "sp1 must be a non-empty character string.")
  assert_that(is.character(sp2) && length(sp2) == 1 && nchar(sp2) > 0,
              msg = "sp2 must be a non-empty character string.")
  assert_that(is.list(range_list) && !is.null(names(range_list)),
              msg = "range_list must be a named list.")
  assert_that(sp1 %in% names(range_list), msg = paste("Species missing from range_list:", sp1))
  assert_that(sp2 %in% names(range_list), msg = paste("Species missing from range_list:", sp2))
  assert_that(inherits(bbs_dat, "sf"), msg = "bbs_dat must be an sf object.")
  assert_that(all(c("RTENO", "Year", "Scientific_Name") %in% names(bbs_dat)),
              msg = "bbs_dat must contain RTENO, Year, and Scientific_Name columns.")

  # Helper for empty/NA output
  empty_out <- tibble::tibble(
    sp1 = sp1,
    sp2 = sp2,
    variable_name = variable_name,
    n_routes_overlap = 0L,
    n_routes_used = 0L,
    mean_val = NA_real_,
    sd_val = NA_real_
  )

  # 1. Extract ranges and filter seasons
  r1_raw <- range_list[[sp1]]
  r2_raw <- range_list[[sp2]]

  r1 <- if ("season" %in% names(r1_raw)) dplyr::filter(r1_raw, season %in% season_filter) else r1_raw
  r2 <- if ("season" %in% names(r2_raw)) dplyr::filter(r2_raw, season %in% season_filter) else r2_raw

  if (nrow(r1) == 0 || nrow(r2) == 0) {
    return(empty_out)
  }

  # 2. Compute spatial overlap polygon
  g1 <- sf::st_make_valid(sf::st_union(r1))
  g2 <- sf::st_make_valid(sf::st_union(r2))

  overlap_poly <- suppressWarnings(sf::st_intersection(g1, g2))

  if (length(overlap_poly) == 0 || sf::st_is_empty(overlap_poly)) {
    return(empty_out)
  }

  # Match CRS
  if (sf::st_crs(bbs_dat) != sf::st_crs(overlap_poly)) {
    bbs_dat <- sf::st_transform(bbs_dat, sf::st_crs(overlap_poly))
  }

  # 3. Filter unique routes inside spatial overlap polygon
  routes_unique <- bbs_dat |>
    dplyr::select(RTENO, geometry) |>
    dplyr::distinct(RTENO, .keep_all = TRUE)

  in_poly <- sf::st_intersects(routes_unique, overlap_poly, sparse = FALSE)[, 1]
  routes_in_overlap <- routes_unique[in_poly, ]

  n_overlap <- nrow(routes_in_overlap)
  if (n_overlap == 0) {
    return(empty_out)
  }

  # 4. Determine which routes within the overlap to average over
  bbs_overlap_obs <- bbs_dat |>
    sf::st_drop_geometry() |>
    dplyr::filter(RTENO %in% routes_in_overlap$RTENO)

  if (route_subset == "all_overlap") {
    target_rteno <- routes_in_overlap$RTENO
  } else {
    sp_obs <- bbs_overlap_obs |>
      dplyr::filter(Scientific_Name %in% c(sp1, sp2)) |>
      dplyr::distinct(RTENO, Scientific_Name)

    sp1_routes <- sp_obs |> dplyr::filter(Scientific_Name == sp1) |> dplyr::pull(RTENO)
    sp2_routes <- sp_obs |> dplyr::filter(Scientific_Name == sp2) |> dplyr::pull(RTENO)

    target_rteno <- if (route_subset == "either_present") {
      union(sp1_routes, sp2_routes)
    } else {
      intersect(sp1_routes, sp2_routes)
    }
  }

  if (length(target_rteno) == 0) {
    empty_out$n_routes_overlap <- n_overlap
    return(empty_out)
  }

  # 5. Match with actual surveyed (RTENO, Year) pairs and extract variable values
  surveyed_keys <- bbs_overlap_obs |>
    dplyr::filter(RTENO %in% target_rteno) |>
    dplyr::distinct(RTENO, Year)

  env_sub <- variable_df |>
    dplyr::inner_join(surveyed_keys, by = c("RTENO", "Year")) |>
    dplyr::filter(!is.na(.data[[variable_name]]))

  if (nrow(env_sub) == 0) {
    empty_out$n_routes_overlap <- n_overlap
    return(empty_out)
  }

  # 6. Aggregate at route level (equal weight per route) or route-year level
  if (level == "route") {
    route_means <- env_sub |>
      dplyr::group_by(RTENO) |>
      dplyr::summarise(val = mean(.data[[variable_name]], na.rm = TRUE), .groups = "drop")

    vals <- route_means$val
  } else {
    vals <- env_sub[[variable_name]]
  }

  tibble::tibble(
    sp1 = sp1,
    sp2 = sp2,
    variable_name = variable_name,
    n_routes_overlap = n_overlap,
    n_routes_used = dplyr::n_distinct(env_sub$RTENO),
    mean_val = mean(vals, na.rm = TRUE),
    sd_val = if (length(vals) > 1) stats::sd(vals, na.rm = TRUE) else NA_real_
  )
}
