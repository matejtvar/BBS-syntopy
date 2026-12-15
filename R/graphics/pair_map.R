# ---- BBS Syntopy Poster Map: Vertical Multi-Scale Layout ----
# Pair: Spinus psaltria (Lesser Goldfinch) vs. Spinus tristis (American Goldfinch)

library(cowplot)
library(dplyr)
library(ggplot2)
library(grid)
library(here)
library(rnaturalearth)
library(rphylopic)
library(sf)
library(stringr)
library(tibble)

sf::sf_use_s2(FALSE)

fig_dir <- here::here("output", "figures")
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

sp1_name <- "Spinus psaltria"
sp2_name <- "Spinus tristis"

scenario_levels <- c(
  "Both species (Syntopic)",
  "Spinus psaltria only",
  "Spinus tristis only",
  "Neither species"
)

scenario_colors <- c(
  "Both species (Syntopic)" = "#E11D48", # vivid crimson
  "Spinus psaltria only"    = "#F97316", # vivid orange
  "Spinus tristis only"     = "#1D4ED8", # vivid cobalt blue
  "Neither species"         = "#CBD5E1"  # soft neutral grey
)

range_fills <- c(
  "Spinus psaltria"          = "#FDE047", # soft warm yellow
  "Spinus tristis"           = "#7DD3FC", # soft sky blue
  "Range overlap (Sympatry)" = "#6EE7B7"  # soft mint-emerald
)


# =========================================================================
# 1. Extract Breeding/Resident Ranges & Overlap (import_data$ranges)
# =========================================================================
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
        # Keep Resident (1) & Breeding (2)
        obj <- dplyr::filter(obj, .data[[sc]] %in% c(1, 2))
      } else {
        obj <- dplyr::filter(
          obj,
          stringr::str_detect(tolower(as.character(.data[[sc]])), "resident|breeding")
        )
      }
    }

    if (nrow(obj) == 0) return(NULL)

    if (is.na(sf::st_crs(obj))) {
      sf::st_crs(obj) <- 4326
    } else {
      obj <- sf::st_transform(obj, 4326)
    }

    obj |>
      sf::st_make_valid() |>
      sf::st_buffer(0) |>
      sf::st_union() |>
      sf::st_as_sf() |>
      dplyr::mutate(species = sp_target)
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
        if (length(parts) == 0) return(NULL)
        return(
          do.call(rbind, parts) |>
            sf::st_make_valid() |>
            sf::st_buffer(0) |>
            sf::st_union() |>
            sf::st_as_sf() |>
            dplyr::mutate(species = sp_target)
        )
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
      return(
        do.call(rbind, parts) |>
          sf::st_make_valid() |>
          sf::st_buffer(0) |>
          sf::st_union() |>
          sf::st_as_sf() |>
          dplyr::mutate(species = sp_target)
      )
    }
  }

  stop(sprintf("Could not extract range for '%s'.", sp_target))
}

range_sp1 <- extract_species_range(import_data$ranges, sp1_name)
range_sp2 <- extract_species_range(import_data$ranges, sp2_name)

# Compute geographic sympatry with matched CRS and valid geometry
ov_geom <- tryCatch(
  sf::st_intersection(sf::st_geometry(range_sp1), sf::st_geometry(range_sp2)),
  error = function(e) sf::st_sfc(crs = 4326)
)
range_overlap <- sf::st_sf(zone = rep("Range overlap (Sympatry)", length(ov_geom)), geometry = ov_geom) |>
  dplyr::filter(!sf::st_is_empty(geometry))


# =========================================================================
# 2. Extract Route Occupancy & Attach Coordinates
# =========================================================================
stop_raw <- syntopy_predictors$stop_data

if (all(c("sp1", "sp2") %in% names(stop_raw))) {
  stop_pair <- stop_raw |>
    dplyr::filter((sp1 == sp1_name & sp2 == sp2_name) | (sp1 == sp2_name & sp2 == sp1_name))
  swapped <- stop_pair$sp1 == sp2_name
} else {
  p1 <- paste(sp1_name, sp2_name, sep = "_")
  p2 <- paste(sp2_name, sp1_name, sep = "_")
  stop_pair <- dplyr::filter(stop_raw, pair_id %in% c(p1, p2))
  swapped <- stop_pair$pair_id == p2
}

r_id_col <- find_col(stop_pair, c("route_id", "Route_ID", "rteno", "RTENO", "route"))

stop_pair <- stop_pair |>
  dplyr::mutate(
    route_id_clean = as.character(.data[[r_id_col]]),
    stops_sp1      = ifelse(swapped, m2, m1),
    stops_sp2      = ifelse(swapped, m1, m2),
    stops_both     = k,
    stops_only1    = stops_sp1 - stops_both,
    stops_only2    = stops_sp2 - stops_both,
    stops_neither  = pmax(0L, as.integer(N - (stops_sp1 + stops_sp2 - stops_both))),
    route_scenario = dplyr::case_when(
      stops_sp1 > 0 & stops_sp2 > 0 ~ "Both species (Syntopic)",
      stops_sp1 > 0 & stops_sp2 == 0 ~ "Spinus psaltria only",
      stops_sp1 == 0 & stops_sp2 > 0 ~ "Spinus tristis only",
      TRUE ~ "Neither species"
    ),
    route_scenario = factor(route_scenario, levels = scenario_levels)
  )

attach_route_coords <- function(pair_df, import_list, target_crs) {
  lon_candidates <- c("Longitude", "longitude", "lon", "LON", "long", "x", "DecLong")
  lat_candidates <- c("Latitude", "latitude", "lat", "LAT", "y", "DecLat")
  id_candidates  <- c("route_id", "Route_ID", "rteno", "RTENO", "route")

  for (nm in names(import_list)) {
    obj <- import_list[[nm]]
    if (inherits(obj, "Spatial")) obj <- sf::st_as_sf(obj)
    if (!is.data.frame(obj)) next
    id_hit <- find_col(obj, id_candidates, required = FALSE)
    if (is.null(id_hit)) next

    if (inherits(obj, "sf")) {
      coords <- sf::st_coordinates(sf::st_transform(obj, 4326))
      coord_tbl <- tibble::tibble(
        route_id_clean = as.character(obj[[id_hit]]),
        lon_tmp = coords[, "X"],
        lat_tmp = coords[, "Y"]
      ) |> dplyr::distinct(route_id_clean, .keep_all = TRUE)
    } else {
      lo <- find_col(obj, lon_candidates, required = FALSE)
      la <- find_col(obj, lat_candidates, required = FALSE)
      if (is.null(lo) || is.null(la)) next
      coord_tbl <- obj |>
        dplyr::transmute(
          route_id_clean = as.character(.data[[id_hit]]),
          lon_tmp = as.numeric(.data[[lo]]),
          lat_tmp = as.numeric(.data[[la]])
        ) |>
        dplyr::filter(!is.na(lon_tmp), !is.na(lat_tmp)) |>
        dplyr::distinct(route_id_clean, .keep_all = TRUE)
    }

    merged <- coord_tbl |>
      dplyr::left_join(pair_df, by = "route_id_clean") |>
      dplyr::mutate(
        route_scenario = factor(
          dplyr::coalesce(as.character(route_scenario), "Neither species"),
          levels = scenario_levels
        )
      )

    return(
      merged |>
        sf::st_as_sf(coords = c("lon_tmp", "lat_tmp"), crs = 4326) |>
        sf::st_transform(target_crs)
    )
  }
  stop("Could not locate route coordinates in `import_data`.")
}

routes_sf <- attach_route_coords(stop_pair, import_data, sf::st_crs(4326)) |>
  dplyr::arrange(dplyr::desc(as.integer(route_scenario)))


# =========================================================================
# 3. Zoom Map Tightly Around the Zone of Range Overlap (with Safe Fallback)
# =========================================================================
ov_bbox <- if (nrow(range_overlap) > 0) sf::st_bbox(range_overlap) else NULL

if (!is.null(ov_bbox) && !anyNA(ov_bbox)) {
  x_span   <- max(as.numeric(ov_bbox["xmax"] - ov_bbox["xmin"]), 5)
  y_span   <- max(as.numeric(ov_bbox["ymax"] - ov_bbox["ymin"]), 5)
  xlim_map <- c(as.numeric(ov_bbox["xmin"]) - 0.18 * x_span, as.numeric(ov_bbox["xmax"]) + 0.45 * x_span)
  ylim_map <- c(as.numeric(ov_bbox["ymin"]) - 0.15 * y_span, as.numeric(ov_bbox["ymax"]) + 0.25 * y_span)
} else {
  # Fallback if overlap polygon is empty: frame around co-occurring BBS routes
  syn_routes <- dplyr::filter(routes_sf, route_scenario == "Both species (Syntopic)")
  fb_bbox    <- sf::st_bbox(if (nrow(syn_routes) > 0) syn_routes else routes_sf)
  x_span     <- max(as.numeric(fb_bbox["xmax"] - fb_bbox["xmin"]), 10)
  y_span     <- max(as.numeric(fb_bbox["ymax"] - fb_bbox["ymin"]), 8)
  xlim_map   <- c(as.numeric(fb_bbox["xmin"]) - 0.25 * x_span, as.numeric(fb_bbox["xmax"]) + 0.35 * x_span)
  ylim_map   <- c(as.numeric(fb_bbox["ymin"]) - 0.25 * y_span, as.numeric(fb_bbox["ymax"]) + 0.25 * y_span)
}

routes_in_view <- suppressWarnings(
  sf::st_crop(routes_sf, xmin = xlim_map[1], xmax = xlim_map[2], ymin = ylim_map[1], ymax = ylim_map[2])
)

best_route_row <- stop_pair |>
  dplyr::filter(stops_both > 0, route_id_clean %in% routes_in_view$route_id_clean) |>
  dplyr::mutate(
    n_cats  = (stops_both > 0) + (stops_only1 > 0) + (stops_only2 > 0) + (stops_neither > 0),
    balance = pmin(stops_both, stops_only1, stops_only2)
  ) |>
  dplyr::arrange(dplyr::desc(n_cats), dplyr::desc(balance), dplyr::desc(stops_both)) |>
  dplyr::slice(1)

if (nrow(best_route_row) == 0) {
  best_route_row <- stop_pair |>
    dplyr::filter(stops_both > 0, route_id_clean %in% routes_sf$route_id_clean) |>
    dplyr::arrange(dplyr::desc(stops_both)) |>
    dplyr::slice(1)
}

best_route_id  <- best_route_row$route_id_clean
focal_route_sf <- dplyr::filter(routes_sf, route_id_clean == best_route_id)


# =========================================================================
# 4. Build Main Map (No Title, Focused on Sympatry Zone, Compact Labels)
# =========================================================================
world_sf <- rnaturalearth::ne_countries(scale = "medium", returnclass = "sf") |>
  sf::st_transform(4326)
states_sf <- rnaturalearth::ne_states(
  country = c("United States of America", "Canada", "Mexico"),
  returnclass = "sf"
) |>
  sf::st_transform(4326)

p_main_base <- ggplot() +
  geom_sf(data = world_sf, fill = "#F8FAFC", color = "grey65", linewidth = 0.25) +
  geom_sf(data = states_sf, fill = NA, color = "grey84", linewidth = 0.18) +

  # Species ranges & sympatric overlap (shown purely by color, no highlight circle)
  geom_sf(data = range_sp1, aes(fill = "Spinus psaltria"), color = "#CA8A04", alpha = 0.35, linewidth = 0.3) +
  geom_sf(data = range_sp2, aes(fill = "Spinus tristis"),  color = "#0284C7", alpha = 0.30, linewidth = 0.3)

if (nrow(range_overlap) > 0) {
  p_main_base <- p_main_base +
    geom_sf(data = range_overlap, aes(fill = "Range overlap (Sympatry)"), color = "#059669", alpha = 0.45, linewidth = 0.4)
}

p_main_base <- p_main_base +
  geom_sf(
    data = dplyr::filter(routes_sf, route_scenario == "Neither species"),
    aes(color = route_scenario), size = 0.9, alpha = 0.55
  ) +
  geom_sf(
    data = dplyr::filter(routes_sf, route_scenario != "Neither species"),
    aes(color = route_scenario), size = 1.75, alpha = 0.92
  ) +
  scale_fill_manual(name = "Breeding / Resident Range", values = range_fills) +
  scale_color_manual(name = "Route & Stop Occupancy", values = scenario_colors, drop = FALSE) +
  coord_sf(xlim = xlim_map, ylim = ylim_map, expand = FALSE) +
  theme_minimal(base_size = 9.5) +
  theme(
    panel.background = element_rect(fill = "#EFF6FF", color = "grey55", linewidth = 0.4),
    panel.grid.major = element_line(color = "grey88", linewidth = 0.2),
    axis.title       = element_blank(),
    axis.text        = element_text(size = 7.5, color = "grey35"),
    plot.margin      = margin(2, 4, 2, 4),
    legend.title     = element_text(face = "bold", size = 8.5),
    legend.text      = element_text(size = 8.0),
    legend.key.size  = unit(0.38, "cm"),
    legend.spacing.y = unit(0.15, "cm")
  )

shared_legend <- cowplot::get_legend(
  p_main_base + theme(legend.position = "right")
)
p_map_noleg <- p_main_base + theme(legend.position = "none")


# =========================================================================
# 5. Build 5-Point Sample Route Inset (Stop Scale)
# =========================================================================
sample_5_scenarios <- c(
  "Spinus tristis only",
  "Both species (Syntopic)",
  "Neither species",
  "Both species (Syntopic)",
  "Spinus psaltria only"
)

stops_5_df <- tibble::tibble(
  stop_idx = 1:5,
  x        = 1:5,
  y        = c(0.12, -0.08, 0.15, -0.10, 0.08),
  label    = paste0("Stop ", 1:5),
  scenario = factor(sample_5_scenarios, levels = scenario_levels)
)

p_stop_sample <- ggplot(stops_5_df, aes(x = x, y = y)) +
  geom_line(color = "grey65", linewidth = 1.1) +
  geom_point(aes(fill = scenario), shape = 21, size = 6.2, color = "grey20", stroke = 0.7) +
  geom_text(aes(label = stop_idx), size = 2.6, fontface = "bold", color = "white") +
  geom_text(aes(label = label), vjust = 2.4, size = 2.4, color = "grey30") +
  scale_fill_manual(values = scenario_colors, guide = "none") +
  coord_cartesian(xlim = c(0.5, 5.5), ylim = c(-0.48, 0.42)) +
  labs(
    title    = paste0("Stop Scale Sample (Route ", best_route_id, ")"),
    subtitle = "5 representative survey stops (~0.8 km apart)"
  ) +
  theme_bw(base_size = 9.5) +
  theme(
    plot.title      = element_text(face = "bold", hjust = 0.5, size = 9.5),
    plot.subtitle   = element_text(hjust = 0.5, size = 7.8, color = "grey35"),
    axis.text       = element_blank(),
    axis.ticks      = element_blank(),
    axis.title      = element_blank(),
    panel.grid      = element_blank(),
    plot.margin     = margin(4, 6, 4, 6),
    plot.background = element_rect(fill = "white", color = "#E11D48", linewidth = 0.8)
  )


# =========================================================================
# 6. PhyloPic Silhouettes Saying the Comments (Bottom-Right Panel)
# =========================================================================
fetch_bird_uuid <- function(candidates) {
  for (nm in candidates) {
    id <- tryCatch(rphylopic::get_uuid(name = nm), error = function(e) NULL)
    if (!is.null(id) && length(id) > 0 && !is.na(id[1])) return(id[1])
  }
  NULL
}

uuid_sp2 <- fetch_bird_uuid(c("Spinus tristis", "Carduelis tristis", "Spinus", "Carduelis", "Fringillidae", "Passeriformes"))
uuid_sp1 <- fetch_bird_uuid(c("Spinus psaltria", "Carduelis psaltria", "Spinus", "Carduelis", "Fringillidae", "Passeriformes"))

add_bird_silhouette <- function(p, uuid, x, y, size_val, fill_col, flip_x = FALSE) {
  if (is.null(uuid)) return(p)
  fmls <- names(formals(rphylopic::add_phylopic))
  args <- list(uuid = uuid, x = x, y = y, fill = fill_col, horizontal = flip_x)
  if ("height" %in% fmls) args$height <- size_val else args$ysize <- size_val
  p + do.call(rphylopic::add_phylopic, args)
}

pointer_top <- tibble::tibble(x = c(1.85, 2.55, 2.55), y = c(7.35, 7.65, 7.05))
pointer_bot <- tibble::tibble(x = c(8.15, 7.45, 7.45), y = c(2.65, 2.95, 2.35))

p_birds_dialogue <- ggplot() +
  xlim(0, 10) + ylim(0, 10) +
  geom_polygon(data = pointer_top, aes(x = x, y = y), fill = "#EFF6FF", color = "#1D4ED8", linewidth = 0.4) +
  geom_polygon(data = pointer_bot, aes(x = x, y = y), fill = "#FFF7ED", color = "#F97316", linewidth = 0.4) +
  annotate(
    "label", x = 6.15, y = 7.4,
    label = "Spinus tristis (American Goldfinch):\n\"Our breeding ranges overlap across\nhalf the continent—so we're syntopic?\"",
    size = 2.65, hjust = 0.5, vjust = 0.5, lineheight = 1.12,
    fill = "#EFF6FF", color = "#1D4ED8", fontface = "bold",
    label.padding = unit(0.38, "lines"), label.r = unit(0.28, "lines")
  ) +
  annotate(
    "label", x = 3.85, y = 2.6,
    label = "Spinus psaltria (Lesser Goldfinch):\n\"Only when we share the SAME local\nBBS stops! Range overlap is sympatry;\nlocal co-occurrence is true syntopy.\"",
    size = 2.65, hjust = 0.5, vjust = 0.5, lineheight = 1.12,
    fill = "#FFF7ED", color = "#C2410C", fontface = "bold",
    label.padding = unit(0.38, "lines"), label.r = unit(0.28, "lines")
  ) +
  theme_void() +
  theme(plot.margin = margin(2, 2, 2, 2))

p_birds_dialogue <- add_bird_silhouette(p_birds_dialogue, uuid_sp2, x = 1.05, y = 7.4, size_val = 2.4, fill_col = "#1D4ED8", flip_x = FALSE)
p_birds_dialogue <- add_bird_silhouette(p_birds_dialogue, uuid_sp1, x = 8.95, y = 2.6, size_val = 2.4, fill_col = "#F97316", flip_x = TRUE)


# =========================================================================
# 7. Exact Vertical Cone Alignment & Composite Assembly
# =========================================================================
fig_w <- 11.5
fig_h <- 8.2

map_box <- list(x = 0.01, y = 0.36, w = 0.76, h = 0.63)

focal_xy <- sf::st_coordinates(focal_route_sf)[1, ]
norm_x   <- (focal_xy["X"] - xlim_map[1]) / (xlim_map[2] - xlim_map[1])
norm_y   <- (focal_xy["Y"] - ylim_map[1]) / (ylim_map[2] - ylim_map[1])

measure_exact_pin <- function() {
  tmp_pdf <- tempfile(fileext = ".pdf")
  grDevices::pdf(tmp_pdf, width = fig_w, height = fig_h)
  on.exit({ grDevices::dev.off(); unlink(tmp_pdf) }, add = TRUE)

  grid::pushViewport(grid::viewport(
    x = map_box$x, y = map_box$y, width = map_box$w, height = map_box$h,
    just = c("left", "bottom")
  ))
  grid::grid.draw(ggplot2::ggplotGrob(p_map_noleg))

  vps <- grid::grid.ls(grobs = FALSE, viewports = TRUE, print = FALSE)$name
  panel_vp <- vps[grep("^panel", vps)][1]
  grid::seekViewport(panel_vp)

  loc <- grid::deviceLoc(grid::unit(norm_x, "npc"), grid::unit(norm_y, "npc"))
  c(
    x = grid::convertX(loc$x, "in", valueOnly = TRUE) / fig_w,
    y = grid::convertY(loc$y, "in", valueOnly = TRUE) / fig_h
  )
}

pin_pt <- measure_exact_pin()

stop_box <- list(x = 0.03, y = 0.03, w = 0.43, h = 0.27)

cone_df <- tibble::tibble(
  x = c(pin_pt["x"], stop_box$x + 0.02, stop_box$x + stop_box$w - 0.02),
  y = c(pin_pt["y"], stop_box$y + stop_box$h, stop_box$y + stop_box$h)
)

final_poster_map <- cowplot::ggdraw() +
  cowplot::draw_plot(p_map_noleg,   x = map_box$x, y = map_box$y, width = map_box$w, height = map_box$h) +
  cowplot::draw_grob(shared_legend, x = 0.78,      y = 0.44,      width = 0.21,      height = 0.48) +
  ggplot2::geom_polygon(
    data = cone_df,
    aes(x = x, y = y),
    fill = "#E11D48", alpha = 0.14, color = "#E11D48", linetype = "dashed", linewidth = 0.55
  ) +
  cowplot::draw_plot(p_stop_sample,    x = stop_box$x, y = stop_box$y, width = stop_box$w, height = stop_box$h) +
  cowplot::draw_plot(p_birds_dialogue, x = 0.48, y = 0.02, width = 0.51, height = 0.32)

print(final_poster_map)

ggsave(file.path(fig_dir, "Poster_Map_Spinus_pair.pdf"), final_poster_map, width = fig_w, height = fig_h)
ggsave(file.path(fig_dir, "Poster_Map_Spinus_pair.png"), final_poster_map, width = fig_w, height = fig_h, dpi = 300)
