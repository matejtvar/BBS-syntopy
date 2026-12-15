# ---- Stop-Scale Representative 10-Stop Transect (Matches Route Map Palette) ----
library(dplyr)
library(ggplot2)
library(here)
library(stringr)
library(tibble)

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

norm_route_id <- function(x) {
  sub("^0+", "", stringr::str_trim(as.character(x)))
}

# Exact same palette definitions as `plot_pair_route_map()`
color_palettes <- list(
  set1_emerald_cobalt_orchid = list(
    route_both     = "#C026D3",
    route_sp1      = "#15803D",
    route_sp2      = "#1D4ED8",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set2_orange_teal_violet = list(
    route_both     = "#6D28D9",
    route_sp1      = "#EA580C",
    route_sp2      = "#0F766E",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set3_vermilion_cerulean_plum = list(
    route_both     = "#86198F",
    route_sp1      = "#DC2626",
    route_sp2      = "#0284C7",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  ),
  set4_gold_indigo_crimson = list(
    route_both     = "#BE123C",
    route_sp1      = "#B45309",
    route_sp2      = "#1E40AF",
    route_neither  = "#E2E8F0",
    neither_border = "#475569"
  )
)

# Largest-remainder (Hamilton) allocation so 10 stops faithfully reflect route counts
allocate_sample_stops <- function(counts, n_sample = 10L) {
  tot <- sum(counts)
  if (tot <= 0) stop("Total stop count N must be > 0.")

  exact <- counts / tot * n_sample
  alloc <- floor(exact)

  # Guarantee at least 1 stop for every non-zero category when n_sample >= number of categories
  non_zero <- which(counts > 0)
  if (n_sample >= length(non_zero)) {
    zero_alloc <- non_zero[alloc[non_zero] == 0L]
    alloc[zero_alloc] <- 1L
  }

  diff_n <- n_sample - sum(alloc)
  if (diff_n > 0) {
    rem <- exact - floor(exact)
    rem[counts == 0] <- -Inf
    add_idx <- order(rem, decreasing = TRUE)[seq_len(diff_n)]
    alloc[add_idx] <- alloc[add_idx] + 1L
  } else if (diff_n < 0) {
    rem <- exact - floor(exact)
    for (i in seq_len(abs(diff_n))) {
      can_trim <- which(alloc > ifelse(counts > 0, 1L, 0L))
      if (length(can_trim) == 0) can_trim <- which(alloc > 0L)
      drop_idx <- can_trim[which.min(rem[can_trim])]
      alloc[drop_idx] <- alloc[drop_idx] - 1L
    }
  }
  as.integer(alloc)
}

plot_stop_transect <- function(
    sp1_name,
    sp2_name,
    n_sample       = 10L,
    target_rteno   = NULL,
    palette        = "set4_gold_indigo_crimson",
    show_stop_nums = TRUE,
    show_legend    = FALSE,
    save_plot      = TRUE
) {
  if (!palette %in% names(color_palettes)) {
    stop(sprintf(
      "Unknown palette '%s'. Choose from: %s",
      palette, paste(names(color_palettes), collapse = ", ")
    ))
  }
  pal <- color_palettes[[palette]]

  # 1. Locate `stop_data`
  sd_df <- if (exists("stop_data", envir = .GlobalEnv)) {
    get("stop_data", envir = .GlobalEnv)
  } else if (exists("syntopy_predictors", envir = .GlobalEnv) && "stop_data" %in% names(syntopy_predictors)) {
    syntopy_predictors$stop_data
  } else if (exists("import_data", envir = .GlobalEnv) && "stop_data" %in% names(import_data)) {
    import_data$stop_data
  } else {
    stop("Could not find `stop_data` in `.GlobalEnv`, `syntopy_predictors`, or `import_data`.")
  }

  # 2. Filter to focal species pair & align m1/m2 orientation
  if (all(c("sp1", "sp2") %in% names(sd_df))) {
    sub_df <- sd_df |>
      dplyr::filter(
        (sp1 == sp1_name & sp2 == sp2_name) | (sp1 == sp2_name & sp2 == sp1_name)
      )
    swapped <- sub_df$sp1 == sp2_name
  } else if ("pair_id" %in% names(sd_df)) {
    p1 <- paste(sp1_name, sp2_name, sep = "_")
    p2 <- paste(sp2_name, sp1_name, sep = "_")
    sub_df <- dplyr::filter(sd_df, pair_id %in% c(p1, p2))
    swapped <- sub_df$pair_id == p2
  } else {
    stop("Expected `sp1`/`sp2` or `pair_id` column in `stop_data`.")
  }

  if (nrow(sub_df) == 0) {
    stop(sprintf("No rows found in `stop_data` for %s vs. %s.", sp1_name, sp2_name))
  }

  id_col <- find_col(sub_df, c("RTENO", "rteno", "route_id", "Route_ID", "route"))

  routes_stop_tbl <- sub_df |>
    dplyr::mutate(
      route_key     = norm_route_id(.data[[id_col]]),
      route_raw     = as.character(.data[[id_col]]),
      stops_tot     = as.integer(N),
      stops_sp1     = as.integer(ifelse(swapped, m2, m1)),
      stops_sp2     = as.integer(ifelse(swapped, m1, m2)),
      stops_both    = as.integer(k),
      stops_only1   = pmax(0L, stops_sp1 - stops_both),
      stops_only2   = pmax(0L, stops_sp2 - stops_both),
      stops_neither = pmax(0L, stops_tot - (stops_sp1 + stops_sp2 - stops_both))
    )

  # 3. Pick a representative co-occurring route (or use user-specified `target_rteno`)
  if (!is.null(target_rteno)) {
    focal_row <- dplyr::filter(routes_stop_tbl, route_key == norm_route_id(target_rteno)) |>
      dplyr::slice(1)
    if (nrow(focal_row) == 0) stop(sprintf("Route '%s' not found for this pair.", target_rteno))
  } else {
    focal_row <- routes_stop_tbl |>
      dplyr::filter(stops_both > 0) |>
      dplyr::mutate(
        n_cats      = (stops_both > 0) + (stops_only1 > 0) + (stops_only2 > 0) + (stops_neither > 0),
        min_cat     = pmin(stops_both, stops_only1, stops_only2, stops_neither),
        balance_idx = pmin(stops_both, stops_only1, stops_only2)
      ) |>
      dplyr::arrange(
        dplyr::desc(n_cats),
        dplyr::desc(min_cat),
        dplyr::desc(balance_idx),
        dplyr::desc(stops_both)
      ) |>
      dplyr::slice(1)
  }

  # Look up focal route coordinates in `import_data` so you know which map dot it corresponds to
  coord_str <- ""
  if (exists("import_data", envir = .GlobalEnv) && is.list(import_data)) {
    for (el in import_data) {
      if (!is.data.frame(el)) next
      idc <- find_col(el, c("RTENO", "rteno", "route_id", "Route_ID", "route"), required = FALSE)
      loc <- find_col(el, c("Longitude", "longitude", "lon", "LON", "DecLong"), required = FALSE)
      lac <- find_col(el, c("Latitude", "latitude", "lat", "LAT", "DecLat"), required = FALSE)
      if (!is.null(idc) && !is.null(loc) && !is.null(lac)) {
        hit <- el[norm_route_id(el[[idc]]) == focal_row$route_key, , drop = FALSE]
        if (nrow(hit) > 0) {
          coord_str <- sprintf(" (Lon: %.3f, Lat: %.3f)", as.numeric(hit[[loc]][1]), as.numeric(hit[[lac]][1]))
          break
        }
      }
    }
  }

  # 4. Proportionally sample `n_sample` stops & arrange along a natural ecotone transect
  sp1_epithet <- sub("^\\S+\\s+", "", stringr::str_trim(sp1_name))
  sp2_epithet <- sub("^\\S+\\s+", "", stringr::str_trim(sp2_name))

  lbl_both    <- "Both present"
  lbl_sp1     <- sprintf("Only %s", sp1_epithet)
  lbl_sp2     <- sprintf("Only %s", sp2_epithet)
  lbl_neither <- "Neither present"

  scenario_levels <- c(lbl_both, lbl_sp1, lbl_sp2, lbl_neither)

  raw_counts <- c(
    focal_row$stops_both,
    focal_row$stops_only1,
    focal_row$stops_only2,
    focal_row$stops_neither
  )
  samp_counts <- allocate_sample_stops(raw_counts, n_sample = as.integer(n_sample))

  cat(sprintf(
    "\n=== Stop-Scale Transect: %s vs. %s | Route %s%s ===\n",
    sp1_name, sp2_name, focal_row$route_raw, coord_str
  ))
  cat(sprintf(
    "Full route (N = %d): Both = %d | %s = %d | %s = %d | Neither = %d\n",
    focal_row$stops_tot, focal_row$stops_both,
    lbl_sp1, focal_row$stops_only1,
    lbl_sp2, focal_row$stops_only2,
    focal_row$stops_neither
  ))
  cat(sprintf(
    "Sampled transect (n = %d): Both = %d | %s = %d | %s = %d | Neither = %d\n",
    n_sample, samp_counts[1], lbl_sp1, samp_counts[2], lbl_sp2, samp_counts[3], samp_counts[4]
  ))

  # Arrange stops in a realistic ecotone sequence along the transect line:
  # Neither -> Only sp1 -> Both present -> Only sp2 -> Neither
  n_neith_left  <- ceiling(samp_counts[4] / 2)
  n_neith_right <- floor(samp_counts[4] / 2)

  transect_seq <- c(
    rep(lbl_neither, n_neith_left),
    rep(lbl_sp1,     samp_counts[2]),
    rep(lbl_both,    samp_counts[1]),
    rep(lbl_sp2,     samp_counts[3]),
    rep(lbl_neither, n_neith_right)
  )

  transect_df <- tibble::tibble(
    stop_idx       = seq_len(n_sample),
    x              = seq_len(n_sample),
    y              = 0,
    stop_scenario  = factor(transect_seq, levels = scenario_levels),
    is_neither     = transect_seq == lbl_neither,
    is_both        = transect_seq == lbl_both
  )

  scenario_fills <- setNames(
    c(pal$route_both, pal$route_sp1, pal$route_sp2, pal$route_neither),
    scenario_levels
  )
  scenario_strokes <- setNames(
    c("#FFFFFF", "#FFFFFF", "#FFFFFF", pal$neither_border),
    scenario_levels
  )

  # 5. Plot ONLY the single transect line (no box, no titles, clean vector objects for Inkscape)
  p <- ggplot(transect_df, aes(x = x, y = y)) +
    # Underlying BBS route line connecting the 10 sampled stops
    geom_segment(
      aes(x = 1, xend = n_sample, y = 0, yend = 0),
      color = "#475569", linewidth = 1.45, lineend = "round"
    ) +
    # Occupied stops (with crisp white halo)
    geom_point(
      data = dplyr::filter(transect_df, !is_neither),
      aes(fill = stop_scenario, size = is_both),
      shape = 21, color = "white", stroke = 1.15
    ) +
    # Unoccupied stops ("Neither present", muted slate outline)
    geom_point(
      data = dplyr::filter(transect_df, is_neither),
      aes(fill = stop_scenario),
      shape = 21, color = pal$neither_border, size = 6.2, stroke = 0.85
    ) +
    scale_fill_manual(
      name   = sprintf("Sampled BBS Stops (n = %d of %d)", n_sample, focal_row$stops_tot),
      values = scenario_fills,
      breaks = scenario_levels,
      drop   = FALSE,
      guide  = if (show_legend) {
        guide_legend(
          nrow = 1,
          override.aes = list(
            shape  = 21,
            fill   = scenario_fills,
            color  = scenario_strokes,
            stroke = c(1.15, 1.0, 1.0, 0.85),
            size   = c(6.5, 5.8, 5.8, 4.8)
          )
        )
      } else {
        "none"
      }
    ) +
    scale_size_manual(values = c(`FALSE` = 7.4, `TRUE` = 8.4), guide = "none") +
    coord_fixed(
      ratio  = 1,
      xlim   = c(0.45, n_sample + 0.55),
      ylim   = if (show_stop_nums) c(-0.65, 0.55) else c(-0.50, 0.50),
      expand = FALSE
    ) +
    theme_void(base_size = 11) +
    theme(
      plot.background  = element_rect(fill = "transparent", color = NA),
      panel.background = element_rect(fill = "transparent", color = NA),
      plot.margin      = margin(4, 4, 4, 4),
      legend.position  = if (show_legend) "bottom" else "none",
      legend.title     = element_text(face = "bold", size = 9.5, color = "#0F172A"),
      legend.text      = element_text(size = 8.8, color = "#1E293B")
    )

  if (show_stop_nums) {
    p <- p +
      geom_text(
        aes(y = -0.36, label = stop_idx),
        size = 3.1, fontface = "bold", color = "#334155"
      )
  }

  fig_w <- 7.5
  fig_h <- if (show_legend) 1.55 else 1.05

  if (save_plot) {
    pair_slug <- gsub(" ", "_", paste(sp1_name, "vs", sp2_name, "route", focal_row$route_key, palette, sep = "_"))
    ggsave(file.path(fig_dir, paste0("Poster_Stop_Transect_", pair_slug, ".pdf")), p, width = fig_w, height = fig_h, device = grDevices::cairo_pdf, bg = "transparent")
    ggsave(file.path(fig_dir, paste0("Poster_Stop_Transect_", pair_slug, ".png")), p, width = fig_w, height = fig_h, dpi = 300, bg = "transparent")
  }

  print(p)
  invisible(list(plot = p, focal_route = focal_row, transect = transect_df))
}
