# ---- Reusable Route-Scale Map Function with Matched Range & Route Colors ----
library(dplyr)
library(ggplot2)
library(here)
library(rnaturalearth)
library(rphylopic)
library(sf)
library(stringr)
library(tibble)

sf::sf_use_s2(FALSE)

fig_dir <- here::here("output", "figures/map")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

find_col <- function(df, candidates, required = TRUE) {
  hit <- intersect(candidates, names(df))
  if (length(hit) > 0) return(hit[1])
  if (required) {
    stop(sprintf(
      "Could not find any of [%s] in columns: %s",
      paste(candidates, collapse = ", "),
      paste(names(df), collapse = ", ")
    ))
  }
  NULL
}

norm_route_id <- function(x) {
  sub("^0+", "", stringr::str_trim(as.character(x)))
}

is_non_data_obj <- function(x) {
  inherits(x, c(
    "ggplot", "gg", "grob", "gtable", "unit", "theme", "ggproto",
    "sfc", "Spatial", "phylo", "brmsfit", "lm", "glm", "formula", "function"
  ))
}

# Pre-load basemap layers once so plotting multiple candidate pairs is fast
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  sf::st_transform(4326) |>
  sf::st_make_valid()

continent_outline <- world_sf |>
  dplyr::filter(continent == "North America") |>
  sf::st_buffer(0) |>
  sf::st_union() |>
  sf::st_as_sf() |>
  sf::st_make_valid()

states_sf <- rnaturalearth::ne_states(
  country = c("United States of America", "Canada", "Mexico"),
  returnclass = "sf"
) |>
  sf::st_transform(4326)

lakes_sf <- rnaturalearth::ne_download(
  scale = "medium", type = "lakes", category = "physical", returnclass = "sf"
) |>
  sf::st_transform(4326)

color_palettes <- list(
  set1_emerald_cobalt_orchid = list(
    range_sp1      = "#4ADE80",
    range_sp2      = "#38BDF8",
    range_overlap  = "#E879F9",
    overlap_border = "#A21CAF",
    route_both     = "#C026D3",
    route_sp1      = "#15803D",
    route_sp2      = "#1D4ED8",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set2_orange_teal_violet = list(
    range_sp1      = "#FDBA74",
    range_sp2      = "#5EEAD4",
    range_overlap  = "#C4B5FD",
    overlap_border = "#6D28D9",
    route_both     = "#6D28D9",
    route_sp1      = "#EA580C",
    route_sp2      = "#0F766E",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set3_vermilion_cerulean_plum = list(
    range_sp1      = "#FCA5A5",
    range_sp2      = "#7DD3FC",
    range_overlap  = "#F0ABFC",
    overlap_border = "#86198F",
    route_both     = "#86198F",
    route_sp1      = "#DC2626",
    route_sp2      = "#0284C7",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set4_gold_indigo_crimson = list(
    range_sp1      = "#FDE047",
    range_sp2      = "#93C5FD",
    range_overlap  = "#FDA4AF",
    overlap_border = "#BE123C",
    route_both     = "#BE123C",
    route_sp1      = "#CA8A04",
    route_sp2      = "#1E40AF",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  )
)

# Update the function header to accept `palette`:
plot_pair_route_map <- function(
    sp1_name,
    sp2_name,
    palette   = "set1_emerald_cobalt_orchid",
    save_plot = TRUE
) {
  id_candidates  <- c("route_id", "Route_ID", "rteno", "RTENO", "route", "Route", "site_id", "ID")
  lon_candidates <- c("Longitude", "longitude", "lon", "LON", "long", "x", "DecLong")
  lat_candidates <- c("Latitude", "latitude", "lat", "LAT", "y", "DecLat")

  rd_obj <- if (exists("route_data", envir = .GlobalEnv)) {
    get("route_data", envir = .GlobalEnv)
  } else if (exists("syntopy_predictors", envir = .GlobalEnv) && "route_data" %in% names(syntopy_predictors)) {
    syntopy_predictors$route_data
  } else if (exists("import_data", envir = .GlobalEnv) && "route_data" %in% names(import_data)) {
    import_data$route_data
  } else {
    NULL
  }

  # 1. Extract route coordinates
  extract_coords_from_container <- function(obj_container) {
    if (is.data.frame(obj_container)) obj_container <- list(main = obj_container)
    if (!is.list(obj_container)) return(NULL)

    for (nm in names(obj_container)) {
      obj <- obj_container[[nm]]
      if (inherits(obj, "Spatial")) obj <- sf::st_as_sf(obj)
      if (!is.data.frame(obj)) next
      id_hit <- find_col(obj, id_candidates, required = FALSE)
      if (is.null(id_hit)) next

      if (inherits(obj, "sf")) {
        coords <- sf::st_coordinates(sf::st_transform(obj, 4326))
        coord_tbl <- tibble::tibble(
          route_key = norm_route_id(obj[[id_hit]]),
          lon_tmp   = coords[, "X"],
          lat_tmp   = coords[, "Y"]
        ) |> dplyr::distinct(route_key, .keep_all = TRUE)
        return(sf::st_as_sf(coord_tbl, coords = c("lon_tmp", "lat_tmp"), crs = 4326))
      } else {
        lo <- find_col(obj, lon_candidates, required = FALSE)
        la <- find_col(obj, lat_candidates, required = FALSE)
        if (is.null(lo) || is.null(la)) next
        coord_tbl <- obj |>
          dplyr::transmute(
            route_key = norm_route_id(.data[[id_hit]]),
            lon_tmp   = as.numeric(.data[[lo]]),
            lat_tmp   = as.numeric(.data[[la]])
          ) |>
          dplyr::filter(!is.na(lon_tmp), !is.na(lat_tmp)) |>
          dplyr::distinct(route_key, .keep_all = TRUE)
        return(sf::st_as_sf(coord_tbl, coords = c("lon_tmp", "lat_tmp"), crs = 4326))
      }
    }
    NULL
  }

  all_routes_sf <- extract_coords_from_container(rd_obj)
  if (is.null(all_routes_sf) && exists("import_data", envir = .GlobalEnv)) {
    all_routes_sf <- extract_coords_from_container(import_data)
  }
  if (is.null(all_routes_sf)) stop("Could not locate route coordinates.")
  known_route_ids <- all_routes_sf$route_key

  # 2. Collect species-specific aliases (excluding genus/family/order)
  make_sp_variants <- function(sp_target) {
    unique(tolower(c(
      sp_target,
      gsub(" ", "_", sp_target),
      gsub(" ", ".", sp_target, fixed = TRUE),
      gsub(" ", "", sp_target)
    )))
  }

  collect_species_aliases <- function(data_obj, sp_target, depth = 0) {
    base_vars <- make_sp_variants(sp_target)
    if (depth > 3 || is.null(data_obj) || is_non_data_obj(data_obj)) return(base_vars)

    aliases <- base_vars
    if (is.data.frame(data_obj)) {
      df <- if (inherits(data_obj, "sf")) sf::st_drop_geometry(data_obj) else data_obj
      valid_id_cols <- grep(
        "species|sci|binomial|taxon|tip|aou|code|common|english|french|spanish|gensp|sp_",
        names(df), ignore.case = TRUE, value = TRUE
      )
      valid_id_cols <- valid_id_cols[!grepl("genus|family|order|class|clade|tribe|subfam|diet|forag|hab|mass|wing|beak|tarsus", valid_id_cols, ignore.case = TRUE)]

      for (col_nm in valid_id_cols) {
        if (!is.character(df[[col_nm]]) && !is.factor(df[[col_nm]])) next
        vals <- tolower(trimws(as.character(df[[col_nm]])))
        hits <- which(vals %in% base_vars)
        if (length(hits) > 0 && nrow(df) < 25000) {
          for (other_col in setdiff(valid_id_cols, col_nm)) {
            cand <- tolower(trimws(as.character(df[[other_col]][hits])))
            cand <- cand[!is.na(cand) & nzchar(cand)]
            cand <- cand[!grepl("^[a-z]+$", cand) | grepl("aou|code", other_col, ignore.case = TRUE)]
            padded <- ifelse(grepl("^[0-9]{4}$", cand), paste0("0", cand), cand)
            aliases <- unique(c(aliases, cand, padded))
          }
        }
      }
    } else if (is.list(data_obj) && !isS4(data_obj)) {
      sub <- data_obj[setdiff(names(data_obj), c("ranges", "range", "polygons"))]
      aliases <- unique(c(aliases, unlist(lapply(sub, collect_species_aliases, sp_target = sp_target, depth = depth + 1))))
    }
    aliases
  }

  aliases_sp1 <- unique(c(
    collect_species_aliases(rd_obj, sp1_name),
    if (exists("import_data", envir = .GlobalEnv)) collect_species_aliases(import_data, sp1_name) else character(0)
  ))
  aliases_sp2 <- unique(c(
    collect_species_aliases(rd_obj, sp2_name),
    if (exists("import_data", envir = .GlobalEnv)) collect_species_aliases(import_data, sp2_name) else character(0)
  ))

  shared_aliases <- intersect(aliases_sp1, aliases_sp2)
  if (length(shared_aliases) > 0) {
    aliases_sp1 <- setdiff(aliases_sp1, shared_aliases)
    aliases_sp2 <- setdiff(aliases_sp2, shared_aliases)
  }

  # 3. Extract active routes & species detections
  extract_occupancy_info <- function(data_obj, sp1, sp2, aliases1, aliases2, known_ids, depth = 0) {
    out <- list(active_routes = character(0), sp1 = character(0), sp2 = character(0))
    if (depth > 4 || is.null(data_obj) || is_non_data_obj(data_obj)) return(out)

    if (is.data.frame(data_obj)) {
      df <- if (inherits(data_obj, "sf")) sf::st_drop_geometry(data_obj) else as.data.frame(data_obj)
      id_col <- find_col(df, id_candidates, required = FALSE)
      if (is.null(id_col)) {
        id_pat <- grep("rteno|route", names(df), ignore.case = TRUE, value = TRUE)
        if (length(id_pat) > 0) id_col <- id_pat[1]
      }

      if (!is.null(id_col) && (all(c("sp1", "sp2") %in% names(df)) || "pair_id" %in% names(df))) {
        if (all(c("sp1", "sp2") %in% names(df))) {
          sub_df <- df[(df$sp1 == sp1 & df$sp2 == sp2) | (df$sp1 == sp2 & df$sp2 == sp1), , drop = FALSE]
          swapped <- sub_df$sp1 == sp2
        } else {
          p1 <- paste(sp1, sp2, sep = "_")
          p2 <- paste(sp2, sp1, sep = "_")
          sub_df <- df[df$pair_id %in% c(p1, p2), , drop = FALSE]
          swapped <- sub_df$pair_id == p2
        }
        if (nrow(sub_df) > 0) {
          rids <- norm_route_id(sub_df[[id_col]])
          out$active_routes <- unique(rids)
          c1_hit <- find_col(sub_df, c("m1", "sp1_pres", "pres1", "y1", "occ1", "count1", "stops1", "sp1_count"), required = FALSE)
          c2_hit <- find_col(sub_df, c("m2", "sp2_pres", "pres2", "y2", "occ2", "count2", "stops2", "sp2_count"), required = FALSE)
          if (!is.null(c1_hit) && !is.null(c2_hit)) {
            v1_raw <- as.numeric(sub_df[[c1_hit]])
            v2_raw <- as.numeric(sub_df[[c2_hit]])
            v1 <- ifelse(swapped, v2_raw, v1_raw)
            v2 <- ifelse(swapped, v1_raw, v2_raw)
            out$sp1 <- unique(rids[!is.na(v1) & v1 > 0])
            out$sp2 <- unique(rids[!is.na(v2) & v2 > 0])
          }
          return(out)
        }
      }

      m1_col <- which(tolower(colnames(df)) %in% aliases1)
      m2_col <- which(tolower(colnames(df)) %in% aliases2)
      if (length(m1_col) > 0 || length(m2_col) > 0) {
        rids <- if (!is.null(id_col)) norm_route_id(df[[id_col]]) else norm_route_id(rownames(df))
        out$active_routes <- unique(rids)
        if (length(m1_col) > 0) {
          vals1 <- df[[m1_col[1]]]
          p1 <- if (is.logical(vals1)) which(vals1) else which(suppressWarnings(as.numeric(vals1)) > 0)
          out$sp1 <- unique(rids[p1])
        }
        if (length(m2_col) > 0) {
          vals2 <- df[[m2_col[1]]]
          p2 <- if (is.logical(vals2)) which(vals2) else which(suppressWarnings(as.numeric(vals2)) > 0)
          out$sp2 <- unique(rids[p2])
        }
        return(out)
      }

      if (!is.null(id_col)) {
        sp_cols <- grep("species|sci|name|taxon|tip|aou|code|bird|gensp", names(df), ignore.case = TRUE, value = TRUE)
        sp_cols <- setdiff(sp_cols, id_col)
        sp_cols <- sp_cols[!grepl("genus|family|order|class|clade|tribe|subfam", sp_cols, ignore.case = TRUE)]
        cnt_col <- find_col(df, c("count", "stops", "n_stops", "abundance", "pres", "presence", "total", "y", "SpeciesTotal"), required = FALSE)
        if (length(sp_cols) > 0) out$active_routes <- unique(norm_route_id(df[[id_col]]))
        for (sc in sp_cols) {
          if (is.list(df[[sc]])) next
          vals <- tolower(trimws(as.character(df[[sc]])))
          h1 <- which(vals %in% aliases1)
          h2 <- which(vals %in% aliases2)
          if (length(h1) > 0) {
            s1 <- df[h1, , drop = FALSE]
            if (!is.null(cnt_col)) {
              v <- suppressWarnings(as.numeric(s1[[cnt_col]]))
              s1 <- s1[is.na(v) | v > 0, , drop = FALSE]
            }
            out$sp1 <- unique(c(out$sp1, norm_route_id(s1[[id_col]])))
          }
          if (length(h2) > 0) {
            s2 <- df[h2, , drop = FALSE]
            if (!is.null(cnt_col)) {
              v <- suppressWarnings(as.numeric(s2[[cnt_col]]))
              s2 <- s2[is.na(v) | v > 0, , drop = FALSE]
            }
            out$sp2 <- unique(c(out$sp2, norm_route_id(s2[[id_col]])))
          }
        }
        if (length(out$sp1) > 0 || length(out$sp2) > 0) return(out)
      }
      return(out)
    }

    if (is.matrix(data_obj) || is.array(data_obj) || inherits(data_obj, "Matrix")) {
      dn <- dimnames(data_obj)
      if (is.null(dn)) return(out)
      sp_dim <- which(vapply(dn, function(x) any(tolower(trimws(x)) %in% c(aliases1, aliases2)), logical(1)))
      if (length(sp_dim) > 0) {
        sd <- sp_dim[1]
        rt_dim <- which(vapply(dn, function(x) sum(norm_route_id(x) %in% known_ids) > 5, logical(1)))
        if (length(rt_dim) == 0) rt_dim <- setdiff(seq_along(dn), sd)[1]
        rd <- rt_dim[1]
        out$active_routes <- unique(norm_route_id(dn[[rd]]))

        get_slice_routes <- function(al_vec) {
          idx <- which(tolower(trimws(dn[[sd]])) %in% al_vec)
          if (length(idx) == 0) return(character(0))
          sp_idx <- idx[1]
          if (length(dim(data_obj)) == 2) {
            vec <- if (sd == 2) as.numeric(data_obj[, sp_idx]) else as.numeric(data_obj[sp_idx, ])
            present <- which(!is.na(vec) & vec > 0)
            return(unique(norm_route_id(dn[[rd]][present])))
          } else {
            idx_list <- rep(list(quote(expr = )), length(dim(data_obj)))
            idx_list[[sd]] <- sp_idx
            sub_arr <- do.call(`[`, c(list(data_obj), idx_list, list(drop = FALSE)))
            rd_new <- if (rd > sd) rd - 1L else rd
            sums <- apply(sub_arr, rd_new, function(z) sum(as.numeric(z), na.rm = TRUE))
            return(unique(norm_route_id(dn[[rd]][which(sums > 0)])))
          }
        }
        out$sp1 <- get_slice_routes(aliases1)
        out$sp2 <- get_slice_routes(aliases2)
        return(out)
      }
      return(out)
    }

    if (is.list(data_obj) && !isS4(data_obj)) {
      nms <- names(data_obj)
      if (!is.null(nms)) {
        h1 <- which(tolower(trimws(nms)) %in% aliases1)
        h2 <- which(tolower(trimws(nms)) %in% aliases2)
        if (length(h1) > 0 || length(h2) > 0) {
          extract_ids_from_el <- function(el) {
            if (is.atomic(el) && !is.object(el)) return(unique(norm_route_id(el)))
            if (is.data.frame(el)) {
              idc <- find_col(el, id_candidates, required = FALSE)
              if (!is.null(idc)) return(unique(norm_route_id(el[[idc]])))
            }
            character(0)
          }
          out$active_routes <- unique(unlist(lapply(data_obj, extract_ids_from_el)))
          if (length(h1) > 0) out$sp1 <- extract_ids_from_el(data_obj[[h1[1]]])
          if (length(h2) > 0) out$sp2 <- extract_ids_from_el(data_obj[[h2[1]]])
          return(out)
        }

        norm_nms <- norm_route_id(nms)
        if (sum(norm_nms %in% known_ids) > 10) {
          out$active_routes <- unique(norm_nms[norm_nms %in% known_ids])
          check_route_el <- function(el, al_vec) {
            if (is.null(el) || is_non_data_obj(el)) return(FALSE)
            if (is.character(el) || is.factor(el)) return(any(tolower(trimws(as.character(el))) %in% al_vec))
            if (is.data.frame(el) || is.matrix(el) || is.array(el)) {
              if (any(tolower(trimws(unlist(dimnames(el)))) %in% al_vec)) return(TRUE)
              if (is.data.frame(el)) {
                valid_c <- setdiff(names(el), grep("genus|family|order|class|clade", names(el), ignore.case = TRUE, value = TRUE))
                return(any(vapply(el[valid_c], function(col) (is.character(col) || is.factor(col)) && any(tolower(trimws(as.character(col))) %in% al_vec), logical(1))))
              }
            }
            FALSE
          }
          out$sp1 <- unique(norm_nms[vapply(data_obj, check_route_el, logical(1), al_vec = aliases1)])
          out$sp2 <- unique(norm_nms[vapply(data_obj, check_route_el, logical(1), al_vec = aliases2)])
          return(out)
        }
      }

      search_names <- setdiff(nms, c("ranges", "range", "polygons"))
      sub_list <- if (length(search_names) > 0) data_obj[search_names] else data_obj
      for (el in sub_list) {
        res <- extract_occupancy_info(el, sp1, sp2, aliases1, aliases2, known_ids, depth = depth + 1)
        if (length(res$active_routes) > 0) out$active_routes <- unique(c(out$active_routes, res$active_routes))
        out$sp1 <- unique(c(out$sp1, res$sp1))
        out$sp2 <- unique(c(out$sp2, res$sp2))
      }
      return(out)
    }

    out
  }

  occ_res <- extract_occupancy_info(rd_obj, sp1_name, sp2_name, aliases_sp1, aliases_sp2, known_route_ids)
  if (length(occ_res$sp1) == 0 && length(occ_res$sp2) == 0 && exists("import_data", envir = .GlobalEnv)) {
    occ_res <- extract_occupancy_info(import_data, sp1_name, sp2_name, aliases_sp1, aliases_sp2, known_route_ids)
  }

  analyzed_routes_sf <- if (length(occ_res$active_routes) > 0) {
    dplyr::filter(all_routes_sf, route_key %in% occ_res$active_routes)
  } else {
    all_routes_sf
  }

  # 4. Extract ranges & exact overlap
  extract_species_range <- function(ranges_obj, sp_target) {
    sp_variants <- c(sp_target, gsub(" ", "_", sp_target))
    clean_to_sf <- function(obj) {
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
      return(clean_to_sf(dplyr::filter(ranges_obj, .data[[sp_hits[1]]] %in% sp_variants)))
    }
    if (is.list(ranges_obj)) {
      name_hits <- intersect(sp_variants, names(ranges_obj))
      if (length(name_hits) > 0) {
        matched <- ranges_obj[[name_hits[1]]]
        if (is.list(matched) && !inherits(matched, c("sf", "sfc", "Spatial"))) {
          parts <- Filter(Negate(is.null), lapply(matched, clean_to_sf))
          return(do.call(rbind, parts) |> sf::st_make_valid() |> sf::st_buffer(0) |> sf::st_union() |> sf::st_as_sf())
        }
        return(clean_to_sf(matched))
      }
      parts <- lapply(ranges_obj, function(el) {
        if (inherits(el, "Spatial")) el <- sf::st_as_sf(el)
        if (inherits(el, "sf")) {
          sp_hits <- intersect(c("sci_name", "SCINAME", "species", "binomial", "Species"), names(el))
          if (length(sp_hits) == 0) return(NULL)
          return(clean_to_sf(dplyr::filter(el, .data[[sp_hits[1]]] %in% sp_variants)))
        }
        if (is.list(el)) return(tryCatch(extract_species_range(el, sp_target), error = function(e) NULL))
        NULL
      })
      parts <- Filter(Negate(is.null), parts)
      if (length(parts) > 0) {
        return(do.call(rbind, parts) |> sf::st_make_valid() |> sf::st_buffer(0) |> sf::st_union() |> sf::st_as_sf())
      }
    }
    stop(sprintf("Could not extract range for '%s'.", sp_target))
  }

  r1_raw <- extract_species_range(import_data$ranges, sp1_name)
  r2_raw <- extract_species_range(import_data$ranges, sp2_name)
  exact_overlap_geom <- suppressWarnings(sf::st_intersection(sf::st_geometry(r1_raw), sf::st_geometry(r2_raw)))

  smooth_and_clip_range <- function(sf_poly, land_4326) {
    poly_proj <- sf_poly |>
      sf::st_transform(5070) |>
      sf::st_make_valid() |>
      sf::st_buffer(14000) |>
      sf::st_buffer(-14000) |>
      sf::st_simplify(dTolerance = 4500, preserveTopology = TRUE) |>
      sf::st_make_valid()
    if (requireNamespace("smoothr", quietly = TRUE)) {
      poly_proj <- smoothr::smooth(poly_proj, method = "ksmooth", smoothness = 2.5) |> sf::st_make_valid()
    }
    poly_4326 <- sf::st_transform(poly_proj, 4326) |> sf::st_make_valid()
    suppressWarnings(sf::st_intersection(poly_4326, sf::st_geometry(land_4326))) |> sf::st_make_valid()
  }

  range_levels <- c(sp1_name, sp2_name, "Range overlap (Sympatry)")
  r1_disp <- smooth_and_clip_range(r1_raw, continent_outline)
  r2_disp <- smooth_and_clip_range(r2_raw, continent_outline)

  geom_ov_disp <- suppressWarnings(sf::st_intersection(sf::st_geometry(r1_disp), sf::st_geometry(r2_disp)))
  geom_only1   <- suppressWarnings(sf::st_difference(sf::st_geometry(r1_disp), sf::st_geometry(r2_disp)))
  geom_only2   <- suppressWarnings(sf::st_difference(sf::st_geometry(r2_disp), sf::st_geometry(r1_disp)))

  # 5. Classify routes inside exact overlap
  in_exact_ov <- lengths(sf::st_intersects(analyzed_routes_sf, exact_overlap_geom)) > 0
  routes_ov_raw <- analyzed_routes_sf[in_exact_ov, ] |>
    dplyr::mutate(
      has_sp1 = route_key %in% occ_res$sp1,
      has_sp2 = route_key %in% occ_res$sp2
    )

  n_both    <- sum(routes_ov_raw$has_sp1 & routes_ov_raw$has_sp2)
  n_only1   <- sum(routes_ov_raw$has_sp1 & !routes_ov_raw$has_sp2)
  n_only2   <- sum(!routes_ov_raw$has_sp1 & routes_ov_raw$has_sp2)
  n_neither <- sum(!routes_ov_raw$has_sp1 & !routes_ov_raw$has_sp2)
  n_tot     <- nrow(routes_ov_raw)
  m1_tot    <- n_both + n_only1
  m2_tot    <- n_both + n_only2

  lbl_both    <- sprintf("Both species (k = %d)", n_both)
  lbl_sp1     <- sprintf("%s only (m1 − k = %d; m1 = %d)", sp1_name, n_only1, m1_tot)
  lbl_sp2     <- sprintf("%s only (m2 − k = %d; m2 = %d)", sp2_name, n_only2, m2_tot)
  lbl_neither <- sprintf("Neither species (%d; N = %d)", n_neither, n_tot)

  scenario_levels <- c(lbl_both, lbl_sp1, lbl_sp2, lbl_neither)

  # 5. Select active palette & classify routes inside exact overlap
  if (!palette %in% names(color_palettes)) {
    stop(sprintf(
      "Unknown palette '%s'. Choose from: %s",
      palette, paste(names(color_palettes), collapse = ", ")
    ))
  }
  pal <- color_palettes[[palette]]

  in_exact_ov <- lengths(sf::st_intersects(analyzed_routes_sf, exact_overlap_geom)) > 0
  routes_ov_raw <- analyzed_routes_sf[in_exact_ov, ] |>
    dplyr::mutate(
      has_sp1 = route_key %in% occ_res$sp1,
      has_sp2 = route_key %in% occ_res$sp2
    )

  n_both    <- sum(routes_ov_raw$has_sp1 & routes_ov_raw$has_sp2)
  n_only1   <- sum(routes_ov_raw$has_sp1 & !routes_ov_raw$has_sp2)
  n_only2   <- sum(!routes_ov_raw$has_sp1 & routes_ov_raw$has_sp2)
  n_neither <- sum(!routes_ov_raw$has_sp1 & !routes_ov_raw$has_sp2)
  n_tot     <- nrow(routes_ov_raw)
  m1_tot    <- n_both + n_only1
  m2_tot    <- n_both + n_only2

  lbl_both    <- sprintf("Both species (k = %d)", n_both)
  lbl_sp1     <- sprintf("%s only (m1 − k = %d; m1 = %d)", sp1_name, n_only1, m1_tot)
  lbl_sp2     <- sprintf("%s only (m2 − k = %d; m2 = %d)", sp2_name, n_only2, m2_tot)
  lbl_neither <- sprintf("Neither species (%d; N = %d)", n_neither, n_tot)

  scenario_levels <- c(lbl_both, lbl_sp1, lbl_sp2, lbl_neither)

  range_fills <- setNames(
    c(pal$range_sp1, pal$range_sp2, pal$range_overlap),
    range_levels
  )
  range_alphas <- setNames(c(0.16, 0.16, 0.16), range_levels)

  scenario_fills <- setNames(
    c(pal$route_both, pal$route_sp1, pal$route_sp2, pal$route_neither),
    scenario_levels
  )
  scenario_strokes <- setNames(
    c("#FFFFFF", "#FFFFFF", "#FFFFFF", pal$neither_border),
    scenario_levels
  )

  routes_overlap_sf <- routes_ov_raw |>
    dplyr::mutate(
      route_scenario = dplyr::case_when(
        has_sp1 & has_sp2  ~ lbl_both,
        has_sp1 & !has_sp2 ~ lbl_sp1,
        !has_sp1 & has_sp2 ~ lbl_sp2,
        TRUE               ~ lbl_neither
      ),
      route_scenario = factor(route_scenario, levels = scenario_levels)
    )

  cat(sprintf("\n=== %s vs. %s [%s] (Plotted N = %d) ===\n", sp1_name, sp2_name, palette, n_tot))
  print(table(routes_overlap_sf$route_scenario))

  # 6. Build map zoomed around the routes in overlap
  overlap_active_sf <- sf::st_sf(geometry = geom_ov_disp) |>
    sf::st_union() |>
    sf::st_as_sf() |>
    dplyr::mutate(zone = factor("Range overlap (Sympatry)", levels = range_levels))

  ranges_clean_sf <- dplyr::bind_rows(
    sf::st_sf(zone = sp1_name,                   geometry = geom_only1),
    sf::st_sf(zone = sp2_name,                   geometry = geom_only2),
    sf::st_sf(zone = "Range overlap (Sympatry)", geometry = sf::st_geometry(overlap_active_sf))
  ) |>
    dplyr::filter(!sf::st_is_empty(geometry)) |>
    dplyr::mutate(zone = factor(zone, levels = range_levels))

  # A. Give wider regional context around the overlap routes (prevents claustrophobic cropping)
  routes_bbox <- sf::st_bbox(routes_overlap_sf)
  x_span <- max(as.numeric(routes_bbox["xmax"] - routes_bbox["xmin"]), 6.0)
  y_span <- max(as.numeric(routes_bbox["ymax"] - routes_bbox["ymin"]), 4.5)

  xlim_map <- c(as.numeric(routes_bbox["xmin"]) - 0.35 * x_span, as.numeric(routes_bbox["xmax"]) + 0.35 * x_span)
  ylim_map <- c(as.numeric(routes_bbox["ymin"]) - 0.38 * y_span, as.numeric(routes_bbox["ymax"]) + 0.38 * y_span)

  mid_lat    <- mean(ylim_map)
  geo_aspect <- ((xlim_map[2] - xlim_map[1]) * cos(mid_lat * pi / 180)) / (ylim_map[2] - ylim_map[1])
  fig_h      <- 6.2
  fig_w      <- max(9.5, min(13.5, round(fig_h * geo_aspect, 2)))

  p <- ggplot() +
    geom_sf(data = world_sf,  fill = "#F8FAFC", color = NA) +
    geom_sf(data = states_sf, fill = NA,        color = "#CBD5E1", linewidth = 0.35) +
    geom_sf(data = ranges_clean_sf, aes(fill = zone, alpha = zone), color = NA) +
    geom_sf(data = overlap_active_sf, fill = NA, color = pal$overlap_border, linewidth = 0.75) +
    geom_sf(data = lakes_sf, fill = "white", color = "#64748B", linewidth = 0.25) +
    geom_sf(data = continent_outline, fill = NA, color = "#1E293B", linewidth = 0.50) +

    # Neither species
    geom_sf(
      data = dplyr::filter(routes_overlap_sf, route_scenario == lbl_neither),
      aes(fill = route_scenario), shape = 21, color = pal$neither_border, stroke = 0.50, size = 2.75, alpha = 0.85
    ) +
    # Species 1 only
    geom_sf(
      data = dplyr::filter(routes_overlap_sf, route_scenario == lbl_sp1),
      aes(fill = route_scenario), shape = 21, color = "white", stroke = 0.65, size = 4.15, alpha = 1.00
    ) +
    # Species 2 only
    geom_sf(
      data = dplyr::filter(routes_overlap_sf, route_scenario == lbl_sp2),
      aes(fill = route_scenario), shape = 21, color = "white", stroke = 0.65, size = 4.15, alpha = 1.00
    ) +
    # Both species
    geom_sf(
      data = dplyr::filter(routes_overlap_sf, route_scenario == lbl_both),
      aes(fill = route_scenario), shape = 21, color = "white", stroke = 0.85, size = 4.80, alpha = 1.00
    ) +

    # Dummy layer so all 4 legend keys always render
    geom_sf(
      data = dplyr::slice(routes_overlap_sf, rep(1, 4)) |>
        dplyr::mutate(leg_scen = factor(scenario_levels, levels = scenario_levels)),
      aes(color = leg_scen), alpha = 0
    ) +

    scale_fill_manual(
      name   = "Breeding Range",
      values = c(range_fills, scenario_fills),
      breaks = range_levels,
      drop   = FALSE,
      guide  = guide_legend(
        order = 1,
        override.aes = list(
          alpha     = c(0.28, 0.28, 0.26),
          color     = c(NA, NA, pal$overlap_border),
          linewidth = c(0, 0, 0.75)
        )
      )
    ) +
    scale_alpha_manual(values = range_alphas, guide = "none") +
    # B. Wrap the 4 route legend keys into 2 clean rows so nothing clips at the figure edges
    scale_color_manual(
      name   = sprintf("BBS Routes in Overlap (N = %d)", n_tot),
      values = scenario_fills,
      breaks = scenario_levels,
      drop   = FALSE,
      guide  = guide_legend(
        order  = 2,
        nrow   = 2,
        byrow  = TRUE,
        override.aes = list(
          alpha  = 1,
          shape  = 21,
          fill   = scenario_fills,
          color  = scenario_strokes,
          stroke = c(0.85, 0.65, 0.65, 0.50),
          size   = c(4.80, 4.15, 4.15, 2.75)
        )
      )
    ) +
    coord_sf(xlim = xlim_map, ylim = ylim_map, expand = FALSE, datum = NA) +
    theme_void(base_size = 11) +
    theme(
      panel.background = element_rect(fill = "white", color = NA),
      panel.border     = element_rect(fill = NA, color = "#1E293B", linewidth = 1.8),
      plot.margin      = margin(6, 6, 6, 6),
      legend.position  = "bottom",
      legend.box       = "vertical",
      legend.margin    = margin(t = 6),
      legend.title     = element_text(face = "bold", size = 9.5, color = "#0F172A"),
      legend.text      = element_text(size = 8.8, color = "#1E293B"),
      legend.key.size  = unit(0.45, "cm"),
      legend.spacing.x = unit(0.55, "cm")
    )

  if (save_plot) {
    pair_slug <- gsub(" ", "_", paste(sp1_name, "vs", sp2_name, palette, sep = "_"))
    ggsave(file.path(fig_dir, paste0("Poster_Map_", pair_slug, ".pdf")), p, width = fig_w, height = fig_h + 1.05, device = grDevices::cairo_pdf)
    ggsave(file.path(fig_dir, paste0("Poster_Map_", pair_slug, ".png")), p, width = fig_w, height = fig_h + 1.05, dpi = 300)
  }

  print(p)
  invisible(p)
}

# Test one specific palette:
plot_pair_route_map("Passerina ciris", "Passerina versicolor", palette = "set4_gold_indigo_crimson")

# # Or export all 4 palettes at once to compare side-by-side:
# for (pal_name in names(color_palettes)) {
#   plot_pair_route_map("Passerina ciris", "Passerina versicolor", palette = pal_name)
# }
