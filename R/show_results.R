# ---- BBS Syntopy: Poster Figures (show_results.R) ----
# Adapted from Remeš & Harmáčková (2025) for two-scale (Route vs. Stop) BBS analysis

library(brms)
library(dplyr)
library(ggplot2)
library(here)
library(patchwork)
library(purrr)
library(stringr)
library(tibble)
library(tidyr)

# =========================================================================
# 0. Global Styling, Output Directory & Model Loading
# =========================================================================
fig_dir <- here::here("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# High-contrast, colorblind-friendly palette (Blue = Route, Vermilion = Stop)
scale_colors <- c(
  "Route Scale" = "#0072B2",
  "Stop Scale"  = "#D55E00"
)

poster_theme <- theme_bw(base_size = 14) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 15),
    plot.subtitle    = element_text(hjust = 0.5, size = 11, color = "grey30"),
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 13),
    axis.text        = element_text(size = 11),
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 12)
  )

# Load saved brms .rds models and standardize list names (e.g., "M1_age_range")
load_rds_folder <- function(folder_path) {
  files <- list.files(path = folder_path, pattern = "\\.rds$", full.names = TRUE)
  files <- stringr::str_sort(files, numeric = TRUE)
  models <- lapply(files, readRDS)
  names(models) <- stringr::str_remove(
    tools::file_path_sans_ext(basename(files)),
    "^(route|stop)_"
  )
  models
}

route_fits <- load_rds_folder(here::here("output", "brms_fits/route_level"))
stop_fits  <- load_rds_folder(here::here("output", "brms_fits/stop_level"))


# =========================================================================
# 1. Bayesian Figure 1: Two-Scale Forest Plots by Hypothesis
# =========================================================================
spec_tbl <- tibble::tribble(
  ~hypothesis,                 ~model,              ~term,                  ~label,
  "Geography & Time",          "M1_age_range",      "sympatry_z",           "Range sympatry",
  "Geography & Time",          "M1_age_range",      "symmetry_z",           "Range symmetry",
  "Geography & Time",          "M1_age_range",      "sqrt_cen_dist_z",      "Centroid dist. (sqrt)",
  "Geography & Time",          "M1_age_range",      "pair_age_z",           "Pair age",

  "Habitat Selection",         "M2_habitat",        "hab_diff_z",           "Habitat difference",

  "Resource Partitioning",     "M3a_res_mass",      "sqrt_mass_diff_z",     "Body mass diff. (sqrt)",
  "Resource Partitioning",     "M3b_res_beak",      "sqrt_beak.PCA_dist_z", "Beak PCA dist. (sqrt)",
  "Resource Partitioning",     "M3a_res_mass",      "diet_z",               "Diet distance",
  "Resource Partitioning",     "M3a_res_mass",      "forag_strat_z",        "Foraging strat. dist.",

  "Ecological Specialization", "M4_specialization", "diet_spec_mean_z",     "Diet specialization",
  "Ecological Specialization", "M4_specialization", "forag_spec_mean_z",    "Foraging specialization",

  "Energy & Demand",           "M5a_energy_canopy", "sqrt_canopy_height_z", "Canopy height (sqrt)",
  "Energy & Demand",           "M5b_energy_ndvi",   "NDVI_loc_z",           "Local NDVI",
  "Energy & Demand",           "M6_energy_mass",    "log_mass_mean_z",      "Mean body mass (log10)"
)

extract_scale_fe <- function(fit_list, scale_label, spec) {
  purrr::imap_dfr(fit_list, function(fit, m_name) {
    fe <- as.data.frame(brms::fixef(fit, probs = c(0.025, 0.975)))
    fe$term  <- rownames(fe)
    fe$model <- m_name
    fe
  }) |>
    dplyr::inner_join(spec, by = c("model", "term")) |>
    dplyr::transmute(
      scale         = scale_label,
      hypothesis    = factor(hypothesis, levels = unique(spec$hypothesis)),
      label         = factor(label, levels = rev(unique(spec$label))),
      estimate      = Estimate,
      q2.5          = Q2.5,
      q97.5         = Q97.5,
      excludes_zero = (Q2.5 > 0) | (Q97.5 < 0)
    )
}

poster_df <- dplyr::bind_rows(
  extract_scale_fe(route_fits, "Route Scale", spec_tbl),
  extract_scale_fe(stop_fits,  "Stop Scale",  spec_tbl)
) |>
  dplyr::mutate(scale = factor(scale, levels = c("Route Scale", "Stop Scale")))

# Lock x-axis across both forest plot panels
x_lim <- range(c(poster_df$q2.5, poster_df$q97.5), na.rm = TRUE)
x_lim <- x_lim + c(-0.08, 0.08) * diff(x_lim)

make_forest_panel <- function(df, title_txt, show_legend = TRUE) {
  ggplot(
    df,
    aes(
      x     = estimate,
      y     = label,
      color = scale,
      fill  = ifelse(excludes_zero, as.character(scale), "none")
    )
  ) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey45") +
    geom_errorbarh(
      aes(xmin = q2.5, xmax = q97.5),
      height    = 0,
      linewidth = 0.9,
      position  = position_dodge(width = 0.55)
    ) +
    geom_point(
      shape    = 21,
      size     = 3.2,
      stroke   = 1.0,
      position = position_dodge(width = 0.55)
    ) +
    facet_grid(hypothesis ~ ., scales = "free_y", space = "free_y", switch = "y") +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = c(scale_colors, "none" = "white"), guide = "none") +
    coord_cartesian(xlim = x_lim) +
    labs(title = title_txt, x = "Standardized effect size (95% CrI)", y = NULL) +
    poster_theme +
    theme(
      strip.placement   = "outside",
      strip.background  = element_rect(fill = "grey94", color = "grey75"),
      strip.text.y.left = element_text(angle = 0, face = "bold", size = 11, hjust = 0.5),
      panel.grid.major.y = element_line(color = "grey92"),
      legend.position   = if (show_legend) "top" else "none"
    )
}

p_forest_env <- make_forest_panel(
  dplyr::filter(poster_df, hypothesis %in% c("Geography & Time", "Habitat Selection", "Energy & Demand")),
  "Geography, Habitat & Energy"
)

p_forest_traits <- make_forest_panel(
  dplyr::filter(poster_df, hypothesis %in% c("Resource Partitioning", "Ecological Specialization")),
  "Resource Partitioning & Specialization"
)

ggsave(file.path(fig_dir, "Fig1a_forest_env.pdf"),    p_forest_env,    width = 7.5, height = 5.5)
ggsave(file.path(fig_dir, "Fig1b_forest_traits.pdf"), p_forest_traits, width = 7.5, height = 4.6)

fig1_combined <- (p_forest_env + p_forest_traits) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig1_forest_side_by_side.pdf"), fig1_combined, width = 14.5, height = 5.5)
ggsave(file.path(fig_dir, "Fig1_forest_side_by_side.png"), fig1_combined, width = 14.5, height = 5.5, dpi = 300)


# =========================================================================
# 2. Posterior Drawing Helpers for Bayesian Figures 2 & 3
# =========================================================================
# Master lookup of raw pair-level predictors (1 row per sister pair)
pair_raw_lookup <- syntopy_predictors$age_range_pred |>
  dplyr::left_join(syntopy_predictors$res_partition_pred, by = "pair_id") |>
  dplyr::left_join(syntopy_predictors$route_habitat_energy_pred, by = "pair_id") |>
  dplyr::distinct(pair_id, .keep_all = TRUE)

# Internal helper: resolve pair_id vector matching rows of fit$data
resolve_fit_pair_ids <- function(fit, pair_ids = NULL) {
  n_obs <- nrow(fit$data)
  if (!is.null(pair_ids)) {
    if (length(pair_ids) != n_obs) stop("`pair_ids` length must match nrow(fit$data).")
    return(pair_ids)
  }
  if ("pair_id" %in% names(fit$data)) {
    return(fit$data$pair_id)
  }
  if (exists("route.model_df", inherits = TRUE) &&
      nrow(route.model_df) == n_obs &&
      "pair_id" %in% names(route.model_df)) {
    return(route.model_df$pair_id)
  }
  if (nrow(syntopy_predictors$route_data_indicies) == n_obs &&
      "pair_id" %in% names(syntopy_predictors$route_data_indicies)) {
    return(syntopy_predictors$route_data_indicies$pair_id)
  }
  stop("Could not infer `pair_id` for fit$data; pass `pair_ids` explicitly.")
}

# Helper A: Extract pair-level posterior log_OR draws (including random effects)
get_posterior_pair_draws <- function(fit, scale_label, pair_ids = NULL, ndraws = 1000) {
  lin_mat <- brms::posterior_linpred(fit, re_formula = NULL, ndraws = ndraws) # [draws x obs]
  obs_pairs <- resolve_fit_pair_ids(fit, pair_ids)
  unique_pairs <- unique(obs_pairs)

  # Aggregate across routes/stops within each pair for every posterior draw
  pair_mat <- vapply(
    unique_pairs,
    function(pid) {
      idx <- which(obs_pairs == pid)
      if (length(idx) == 1L) lin_mat[, idx] else rowMeans(lin_mat[, idx, drop = FALSE])
    },
    FUN.VALUE = numeric(nrow(lin_mat))
  )
  if (!is.matrix(pair_mat)) {
    pair_mat <- matrix(pair_mat, nrow = nrow(lin_mat))
  }

  pair_summary <- tibble::tibble(
    Scale     = scale_label,
    pair_id   = unique_pairs,
    logOR_est = colMeans(pair_mat),
    logOR_low = apply(pair_mat, 2, quantile, probs = 0.025),
    logOR_up  = apply(pair_mat, 2, quantile, probs = 0.975)
  ) |>
    dplyr::left_join(pair_raw_lookup, by = "pair_id")

  list(
    pair_summary = pair_summary,
    draws_long   = tibble::tibble(
      Scale = scale_label,
      logOR = as.vector(pair_mat)
    )
  )
}

# Helper B: Extract population-level conditional regression curve + 95% CrI
get_posterior_smooth <- function(fit, z_var, raw_col, scale_label, pair_ids = NULL, ndraws = 1000) {
  obs_pairs <- resolve_fit_pair_ids(fit, pair_ids)
  z_obs <- fit$data[[z_var]]
  raw_obs <- pair_raw_lookup[[raw_col]][match(obs_pairs, pair_raw_lookup$pair_id)]

  # Map standardized z-score back to raw predictor units on matching row lengths
  affine_fit <- stats::lm(raw_obs ~ z_obs, na.action = stats::na.omit)
  z_seq <- seq(min(z_obs, na.rm = TRUE), max(z_obs, na.rm = TRUE), length.out = 100)
  x_seq <- as.numeric(stats::predict(affine_fit, newdata = data.frame(z_obs = z_seq)))

  # Hold all other predictors in the model at their mean (0)
  nd <- as.data.frame(matrix(0, nrow = length(z_seq), ncol = ncol(fit$data)))
  names(nd) <- names(fit$data)
  nd[[z_var]] <- z_seq
  if ("pair_id" %in% names(nd)) nd$pair_id <- NA
  if ("m1" %in% names(nd)) nd$m1 <- 10
  if ("m2" %in% names(nd)) nd$m2 <- 10
  if ("N"  %in% names(nd)) nd$N  <- 50

  lin_mat <- brms::posterior_linpred(fit, newdata = nd, re_formula = NA, ndraws = ndraws)

  tibble::tibble(
    Scale = scale_label,
    x     = x_seq,
    est   = colMeans(lin_mat),
    low   = apply(lin_mat, 2, quantile, probs = 0.025),
    up    = apply(lin_mat, 2, quantile, probs = 0.975)
  )
}


# =========================================================================
# 3. Bayesian Figure 2: Baseline Covariates + Posterior Marginal Density
# =========================================================================
post_m1_route <- get_posterior_pair_draws(route_fits$M1_age_range, "Route Scale")
post_m1_stop  <- get_posterior_pair_draws(stop_fits$M1_age_range,  "Stop Scale")

df_m1_pairs <- dplyr::bind_rows(post_m1_route$pair_summary, post_m1_stop$pair_summary) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

df_m1_draws <- dplyr::bind_rows(post_m1_route$draws_long, post_m1_stop$draws_long) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

smooth_symp <- dplyr::bind_rows(
  get_posterior_smooth(route_fits$M1_age_range, "sympatry_z", "sympatry", "Route Scale"),
  get_posterior_smooth(stop_fits$M1_age_range,  "sympatry_z", "sympatry", "Stop Scale")
) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

smooth_age <- dplyr::bind_rows(
  get_posterior_smooth(route_fits$M1_age_range, "pair_age_z", "pair_age", "Route Scale"),
  get_posterior_smooth(stop_fits$M1_age_range,  "pair_age_z", "pair_age", "Stop Scale")
) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

y_lim_bayes <- range(
  c(df_m1_pairs$logOR_est, smooth_symp$low, smooth_symp$up, smooth_age$low, smooth_age$up),
  na.rm = TRUE
)
y_lim_bayes <- y_lim_bayes + c(-0.08, 0.08) * diff(y_lim_bayes)

p_bayes_symp <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(
    data = df_m1_pairs,
    aes(x = sympatry, y = logOR_est, color = Scale),
    size = 2.0, alpha = 0.65
  ) +
  geom_ribbon(
    data = smooth_symp,
    aes(x = x, ymin = low, ymax = up, fill = Scale),
    alpha = 0.20
  ) +
  geom_line(
    data = smooth_symp,
    aes(x = x, y = est, color = Scale),
    linewidth = 1.1
  ) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_bayes) +
  labs(
    tag = "A",
    x   = "Degree of range sympatry",
    y   = expression("Posterior syntopy (log"[e] * " Odds Ratio)")
  ) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_bayes_age <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(
    data = df_m1_pairs,
    aes(x = pair_age, y = logOR_est, color = Scale),
    size = 2.0, alpha = 0.65
  ) +
  geom_ribbon(
    data = smooth_age,
    aes(x = x, ymin = low, ymax = up, fill = Scale),
    alpha = 0.20
  ) +
  geom_line(
    data = smooth_age,
    aes(x = x, y = est, color = Scale),
    linewidth = 1.1
  ) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_bayes) +
  labs(tag = "B", x = "Pair age (My)", y = NULL) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

p_bayes_marg <- ggplot(df_m1_draws, aes(x = logOR, fill = Scale, color = Scale)) +
  geom_vline(xintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_density(alpha = 0.40, linewidth = 0.7) +
  coord_flip(xlim = y_lim_bayes) +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  labs(x = NULL, y = "Posterior density") +
  poster_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

fig2_bayes <- (p_bayes_symp + p_bayes_age + p_bayes_marg) +
  plot_layout(widths = c(1, 1, 0.38), guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig2_BAYES_baseline_covariates.pdf"), fig2_bayes, width = 10, height = 4.8)
ggsave(file.path(fig_dir, "Fig2_BAYES_baseline_covariates.png"), fig2_bayes, width = 10, height = 4.8, dpi = 300)


# =========================================================================
# 4. Bayesian Figure 3: 2x2 Key Ecological Predictors (Posterior Draws)
# =========================================================================
# Panel A: Local NDVI (from M5b_energy_ndvi)
post_m5b_route <- get_posterior_pair_draws(route_fits$M5b_energy_ndvi, "Route Scale")
post_m5b_stop  <- get_posterior_pair_draws(stop_fits$M5b_energy_ndvi,  "Stop Scale")
df_m5b_pairs   <- dplyr::bind_rows(post_m5b_route$pair_summary, post_m5b_stop$pair_summary) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

smooth_ndvi <- dplyr::bind_rows(
  get_posterior_smooth(route_fits$M5b_energy_ndvi, "NDVI_loc_z", "NDVI_loc", "Route Scale"),
  get_posterior_smooth(stop_fits$M5b_energy_ndvi,  "NDVI_loc_z", "NDVI_loc", "Stop Scale")
) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

# Panel B: Habitat Category (from M2_habitat)
post_m2_route <- get_posterior_pair_draws(route_fits$M2_habitat, "Route Scale")
post_m2_stop  <- get_posterior_pair_draws(stop_fits$M2_habitat,  "Stop Scale")
df_m2_pairs   <- dplyr::bind_rows(post_m2_route$pair_summary, post_m2_stop$pair_summary) |>
  dplyr::filter(!is.na(hab_diff)) |>
  dplyr::mutate(
    Scale          = factor(Scale, levels = c("Route Scale", "Stop Scale")),
    Habitat_factor = factor(ifelse(hab_diff == 0, "Same", "Different"), levels = c("Same", "Different"))
  )

get_hab_posterior_means <- function(fit, scale_label, ndraws = 1000) {
  z_vals <- sort(unique(fit$data$hab_diff_z))
  nd <- as.data.frame(matrix(0, nrow = 2, ncol = ncol(fit$data)))
  names(nd) <- names(fit$data)
  nd$hab_diff_z <- z_vals
  if ("pair_id" %in% names(nd)) nd$pair_id <- NA
  if ("m1" %in% names(nd)) nd$m1 <- 10
  if ("m2" %in% names(nd)) nd$m2 <- 10
  if ("N"  %in% names(nd)) nd$N  <- 50
  lin_mat <- brms::posterior_linpred(fit, newdata = nd, re_formula = NA, ndraws = ndraws)
  tibble::tibble(
    Scale          = factor(scale_label, levels = c("Route Scale", "Stop Scale")),
    Habitat_factor = factor(c("Same", "Different"), levels = c("Same", "Different")),
    est            = colMeans(lin_mat),
    low            = apply(lin_mat, 2, quantile, probs = 0.025),
    up             = apply(lin_mat, 2, quantile, probs = 0.975)
  )
}
hab_post_means <- dplyr::bind_rows(
  get_hab_posterior_means(route_fits$M2_habitat, "Route Scale"),
  get_hab_posterior_means(stop_fits$M2_habitat,  "Stop Scale")
)

# Panels C & D: Diet & Foraging Specialization (from M4_specialization)
post_m4_route <- get_posterior_pair_draws(route_fits$M4_specialization, "Route Scale")
post_m4_stop  <- get_posterior_pair_draws(stop_fits$M4_specialization,  "Stop Scale")
df_m4_pairs   <- dplyr::bind_rows(post_m4_route$pair_summary, post_m4_stop$pair_summary) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

smooth_diet_spec <- dplyr::bind_rows(
  get_posterior_smooth(route_fits$M4_specialization, "diet_spec_mean_z", "diet_spec_mean", "Route Scale"),
  get_posterior_smooth(stop_fits$M4_specialization,  "diet_spec_mean_z", "diet_spec_mean", "Stop Scale")
) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

smooth_forag_spec <- dplyr::bind_rows(
  get_posterior_smooth(route_fits$M4_specialization, "forag_spec_mean_z", "forag_spec_mean", "Route Scale"),
  get_posterior_smooth(stop_fits$M4_specialization,  "forag_spec_mean_z", "forag_spec_mean", "Stop Scale")
) |>
  dplyr::mutate(Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")))

y_lim_f3 <- range(
  c(df_m5b_pairs$logOR_est, df_m2_pairs$logOR_est, df_m4_pairs$logOR_est,
    smooth_ndvi$low, smooth_ndvi$up, smooth_diet_spec$low, smooth_diet_spec$up),
  na.rm = TRUE
)
y_lim_f3 <- y_lim_f3 + c(-0.08, 0.08) * diff(y_lim_f3)

p_b_ndvi <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(data = df_m5b_pairs, aes(x = NDVI_loc, y = logOR_est, color = Scale), size = 2.0, alpha = 0.65) +
  geom_ribbon(data = smooth_ndvi, aes(x = x, ymin = low, ymax = up, fill = Scale), alpha = 0.20) +
  geom_line(data = smooth_ndvi, aes(x = x, y = est, color = Scale), linewidth = 1.1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_f3) +
  labs(tag = "A", x = "Local NDVI", y = expression("Posterior syntopy (log"[e] * " Odds Ratio)")) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_b_hab <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_boxplot(
    data = df_m2_pairs,
    aes(x = Habitat_factor, y = logOR_est, fill = Scale, color = Scale),
    alpha = 0.35, width = 0.55, outlier.shape = NA,
    position = position_dodge(width = 0.68)
  ) +
  geom_pointrange(
    data = hab_post_means,
    aes(x = Habitat_factor, y = est, ymin = low, ymax = up, color = Scale),
    position = position_dodge(width = 0.68),
    linewidth = 0.95, fatten = 3.0
  ) +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_f3) +
  labs(tag = "B", x = "Habitat category", y = NULL) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

p_b_diet <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(data = df_m4_pairs, aes(x = diet_spec_mean, y = logOR_est, color = Scale), size = 2.0, alpha = 0.65) +
  geom_ribbon(data = smooth_diet_spec, aes(x = x, ymin = low, ymax = up, fill = Scale), alpha = 0.20) +
  geom_line(data = smooth_diet_spec, aes(x = x, y = est, color = Scale), linewidth = 1.1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_f3) +
  labs(tag = "C", x = "Diet specialization (Levins index)", y = expression("Posterior syntopy (log"[e] * " Odds Ratio)")) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_b_forag <- ggplot() +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(data = df_m4_pairs, aes(x = forag_spec_mean, y = logOR_est, color = Scale), size = 2.0, alpha = 0.65) +
  geom_ribbon(data = smooth_forag_spec, aes(x = x, ymin = low, ymax = up, fill = Scale), alpha = 0.20) +
  geom_line(data = smooth_forag_spec, aes(x = x, y = est, color = Scale), linewidth = 1.1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim_f3) +
  labs(tag = "D", x = "Foraging specialization (Levins index)", y = NULL) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

fig3_bayes <- ((p_b_ndvi + p_b_hab) / (p_b_diet + p_b_forag)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig3_BAYES_key_predictors.pdf"), fig3_bayes, width = 9.0, height = 8.2)
ggsave(file.path(fig_dir, "Fig3_BAYES_key_predictors.png"), fig3_bayes, width = 9.0, height = 8.2, dpi = 300)


# =========================================================================
# 5. Empirical Co-occurrence Indices (log_OR & Extensible Comparison)
# =========================================================================
# Reusable function: works for "log_OR" now AND any other index column later
# (e.g., Veech's SES, Jaccard, Sorensen, Schoener_D) in route/stop_data_indicies
plot_empirical_index <- function(
    index_col   = "log_OR",
    y_label     = expression("Empirical syntopy (log"[e] * " Odds Ratio)"),
    file_prefix = "Fig_EMPIRICAL_logOR",
    zero_line   = TRUE
) {
  route_scores <- syntopy_predictors$route_data_indicies |>
    dplyr::select(pair_id, sp1, sp2, score = dplyr::all_of(index_col)) |>
    dplyr::mutate(Scale = "Route Scale")

  stop_scores <- syntopy_predictors$stop_data_indicies |>
    dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_")) |>
    dplyr::group_by(pair_id, sp1, sp2) |>
    dplyr::summarise(score = mean(.data[[index_col]], na.rm = TRUE), .groups = "drop") |>
    dplyr::mutate(Scale = "Stop Scale")

  emp_df <- dplyr::bind_rows(route_scores, stop_scores) |>
    dplyr::left_join(pair_raw_lookup, by = "pair_id") |>
    dplyr::mutate(
      Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")),
      Habitat_factor = factor(
        ifelse(hab_diff == 0, "Same", "Different"),
        levels = c("Same", "Different")
      )
    ) |>
    dplyr::filter(is.finite(score))

  y_lim_emp <- range(emp_df$score, na.rm = TRUE)
  y_lim_emp <- y_lim_emp + c(-0.05, 0.08) * diff(y_lim_emp)

  ref_hline <- if (zero_line) {
    geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45")
  } else {
    NULL
  }

  # Fig 2 style: Baseline covariates + marginal histogram
  p_e_symp <- ggplot(emp_df, aes(x = sympatry, y = score, color = Scale, fill = Scale)) +
    ref_hline +
    geom_point(size = 2.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "A", x = "Degree of range sympatry", y = y_label) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14))

  p_e_age <- ggplot(emp_df, aes(x = pair_age, y = score, color = Scale, fill = Scale)) +
    ref_hline +
    geom_point(size = 2.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "B", x = "Pair age (My)", y = NULL) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14), axis.text.y = element_blank(), axis.ticks.y = element_blank())

  p_e_marg <- ggplot(emp_df, aes(x = score, fill = Scale, color = Scale)) +
    (if (zero_line) geom_vline(xintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") else NULL) +
    geom_histogram(position = "identity", alpha = 0.45, bins = 22, linewidth = 0.35) +
    coord_flip(xlim = y_lim_emp) +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    labs(x = NULL, y = "Pairs (n)") +
    poster_theme +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank())

  emp_fig2 <- (p_e_symp + p_e_age + p_e_marg) +
    plot_layout(widths = c(1, 1, 0.35), guides = "collect") &
    theme(legend.position = "top")

  # Fig 3 style: 2x2 key ecological predictors
  p_e_ndvi <- ggplot(emp_df, aes(x = NDVI_loc, y = score, color = Scale, fill = Scale)) +
    ref_hline +
    geom_point(size = 2.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "A", x = "Local NDVI", y = y_label) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14))

  p_e_hab <- ggplot(dplyr::filter(emp_df, !is.na(Habitat_factor)),
                    aes(x = Habitat_factor, y = score, fill = Scale, color = Scale)) +
    ref_hline +
    geom_boxplot(alpha = 0.75, width = 0.55, outlier.size = 1.4, position = position_dodge(width = 0.68)) +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "B", x = "Habitat category", y = NULL) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14), axis.text.y = element_blank(), axis.ticks.y = element_blank())

  p_e_diet <- ggplot(emp_df, aes(x = diet_spec_mean, y = score, color = Scale, fill = Scale)) +
    ref_hline +
    geom_point(size = 2.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "C", x = "Diet specialization (Levins index)", y = y_label) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14))

  p_e_forag <- ggplot(emp_df, aes(x = forag_spec_mean, y = score, color = Scale, fill = Scale)) +
    ref_hline +
    geom_point(size = 2.1, alpha = 0.7) +
    geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = scale_colors, name = "Spatial scale") +
    coord_cartesian(ylim = y_lim_emp) +
    labs(tag = "D", x = "Foraging specialization (Levins index)", y = NULL) +
    poster_theme +
    theme(plot.tag = element_text(face = "bold", size = 14), axis.text.y = element_blank(), axis.ticks.y = element_blank())

  emp_fig3 <- ((p_e_ndvi + p_e_hab) / (p_e_diet + p_e_forag)) +
    plot_layout(guides = "collect") &
    theme(legend.position = "top")

  ggsave(file.path(fig_dir, paste0(file_prefix, "_Fig2_baseline.pdf")), emp_fig2, width = 10, height = 4.8)
  ggsave(file.path(fig_dir, paste0(file_prefix, "_Fig3_predictors.pdf")), emp_fig3, width = 9.0, height = 8.2)

  invisible(list(data = emp_df, fig2 = emp_fig2, fig3 = emp_fig3))
}

# Run for empirical log_OR:
emp_logOR_plots <- plot_empirical_index(
  index_col   = "log_OR",
  y_label     = expression("Empirical syntopy (log"[e] * " Odds Ratio)"),
  file_prefix = "Fig_EMPIRICAL_logOR",
  zero_line   = TRUE
)

# Example for comparing with other co-occurrence indices in your dataframes
# (check names(syntopy_predictors$route_data_indicies) and uncomment as needed):
emp_ses_plots <- plot_empirical_index(
  index_col   = "alpha_mle",
  y_label     = "Co-occurrence Alpha",
  file_prefix = "Fig_EMPIRICAL_Alpha",
  zero_line   = TRUE
)
emp_jaccard_plots <- plot_empirical_index(
  index_col   = "jaccard",
  y_label     = "Jaccard similarity index",
  file_prefix = "Fig_EMPIRICAL_Jaccard",
  zero_line   = FALSE
)


# =========================================================================
# 6. Supplementary Figure S2.7: Sympatry vs. Pair Age (Unique Sister Pairs)
# =========================================================================
ct <- cor.test(pair_raw_lookup$pair_age, pair_raw_lookup$sympatry)
cor_label <- sprintf("r = %.2f (p = %.3f, n = %d)", ct$estimate, ct$p.value, nrow(pair_raw_lookup))

fig_s2_7 <- ggplot(pair_raw_lookup, aes(x = pair_age, y = sympatry)) +
  geom_point(size = 2.2, alpha = 0.75, color = "#0072B2") +
  geom_smooth(method = "lm", se = TRUE, color = "#0072B2", fill = "#0072B2", alpha = 0.2) +
  annotate(
    "text", x = Inf, y = Inf, label = cor_label,
    hjust = 1.08, vjust = 1.6, size = 4.2, fontface = "italic"
  ) +
  labs(x = "Pair age (My)", y = "Degree of range sympatry") +
  poster_theme

ggsave(file.path(fig_dir, "FigS2_7_sympatry_vs_age.pdf"), fig_s2_7, width = 6.0, height = 4.8)
