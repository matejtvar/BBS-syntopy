library(ggplot2)
library(dplyr)
library(brms)

# Check range overlap visually with map
ranges_sf <- dplyr::bind_rows(ranges)
species_1 <- "Acridotheres tristis"
species_2 <- "Sturnus vulgaris"
ranges_sf |>
  dplyr::filter(scientific_name %in% c(species_1, species_2)) |>
  dplyr::filter(season == "breeding" | season == "resident") |>
  ggplot() +
  geom_sf(aes(fill = scientific_name), alpha = 0.5, color = "black") +
  theme_minimal() +
  scale_fill_manual(
    values = stats::setNames(c("firebrick", "steelblue"), c(species_1, species_2))
  ) +
  labs(
    title = "Test Dataset Range Overlap",
    fill = "Species"
  )


# Helper: extract posterior mean (Estimate) and 95% CrI (Q2.5, Q97.5)
# from a brmsfit object for specific term names (excluding Intercept)
extract_brms_terms <- function(fit, scale_label, terms = NULL) {
  fe <- as.data.frame(brms::fixef(fit, probs = c(0.025, 0.975)))
  fe$term <- rownames(fe)
  fe <- fe[fe$term != "Intercept", , drop = FALSE]

  if (!is.null(terms)) {
    fe <- fe[fe$term %in% names(terms), , drop = FALSE]
    fe$predictor <- unname(terms[fe$term])
  } else {
    fe$predictor <- fe$term
  }

  tibble::tibble(
    scale     = scale_label,
    term      = fe$term,
    predictor = fe$predictor,
    est       = fe$Estimate,
    low       = fe$Q2.5,
    up        = fe$Q97.5
  )
}

# Map your brms model parameter names -> clean poster labels
# Replace these term names with the exact fixed-effect names in fixef(fit)
term_labels <- c(
  "pair_age_z"     = "Pair age",
  "sympatry_z"     = "Sympatry",
  "symmetry_z"     = "Symmetry",
  "sqrt_cen_dist_z" = "Sqrt centroid dist."
)

# Suppose you have fitted brms models for Scale A and Scale B
# (e.g., from your targets pipeline for 2017 or 2018)
df_plot <- dplyr::bind_rows(
  extract_brms_terms(route_brm_fit_1, scale_label = "Route Scale", terms = term_labels),
  extract_brms_terms(stop_brm_fit_1, scale_label = "Stop Scale", terms = term_labels)
) |>
  dplyr::mutate(
    scale     = factor(scale, levels = c("Route Scale", "Stop Scale")),
    predictor = factor(predictor, levels = rev(unname(term_labels)))
  )

scale_colors <- c(
  "Route Scale" = "#009E73",
  "Stop Scale"  = "#E69F00"
)

forest_plot <- ggplot(df_plot, aes(x = est, y = predictor, color = scale)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey40") +
  geom_pointrange(
    aes(xmin = low, xmax = up),
    position = position_dodge(width = 0.45),
    linewidth = 0.8,
    fatten = 2.5
  ) +
  scale_color_manual(values = scale_colors, name = "Scale") +
  labs(
    title = "Effect comparison across spatial scales",
    x = "Posterior estimate (95% CrI)",
    y = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

forest_plot

load_rds_folder <- function(folder_path) {
  files <- list.files(
    path = folder_path,
    pattern = "\\.rds$",
    full.names = TRUE
  )
  files <- sort(files)

  models <- lapply(files, readRDS)
  names(models) <- tools::file_path_sans_ext(basename(files))
  models
}

route_fits <- load_rds_folder(here::here("output", "brms_fits/route_level"))
stop_fits  <- load_rds_folder(here::here("output", "brms_fits/stop_level"))

library(ggplot2)
library(dplyr)
library(stringr)
library(brms)

# One row per unique predictor (no duplicates)
unique_predictors <- tibble::tribble(
  ~term,                  ~label,
  "pair_age_z",           "Pair age",
  "sympatry_z",           "Sympatry",
  "symmetry_z",           "Range symmetry",
  "sqrt_cen_dist_z",      "Sqrt centroid dist.",
  "mass_diff_z",          "Body mass diff.",
  "diet_z",               "Diet",
  "forag_strat_z",        "Foraging strategy",
  "sqrt_mass_diff_z",     "Sqrt body mass diff.",
  "sqrt_beak.PC1_diff_z", "Sqrt beak PC1 diff.",
  "sqrt_beak.PC2_diff_z", "Sqrt beak PC2 diff.",
  "sqrt_beak.PC3_diff_z", "Sqrt beak PC3 diff.",
  "sqrt_beak.PCA_dist_z", "Sqrt beak PCA dist.",
  "canopy_height_z",      "Canopy height",
  "sqrt_canopy_height_z", "Sqrt canopy height",
  "NDVI_loc_z",           "Local NDVI"
)

# Pull the first occurrence of each unique predictor across a list of fitted models
extract_unique_terms <- function(model_list, scale_label, pred_tbl = unique_predictors) {
  all_fe <- purrr::map_dfr(model_list, function(fit) {
    fe <- as.data.frame(brms::fixef(fit, probs = c(0.025, 0.975)))
    fe$term <- rownames(fe)
    fe
  })

  all_fe |>
    dplyr::filter(term %in% pred_tbl$term) |>
    dplyr::distinct(term, .keep_all = TRUE) |>
    dplyr::inner_join(pred_tbl, by = "term") |>
    dplyr::mutate(
      scale = scale_label,
      est   = Estimate,
      low   = Q2.5,
      up    = Q97.5
    ) |>
    dplyr::select(scale, term, label, est, low, up)
}

df_unique_scales <- dplyr::bind_rows(
  extract_unique_terms(route_fits, "Route Scale"),
  extract_unique_terms(stop_fits,  "Stop Scale")
) |>
  dplyr::mutate(
    scale = factor(scale, levels = c("Route Scale", "Stop Scale")),
    label = factor(label, levels = rev(unique_predictors$label))
  )

scale_colors <- c(
  "Route Scale" = "#009E73",
  "Stop Scale"  = "#E69F00"
)

unique_forest_plot <- ggplot(df_unique_scales, aes(x = est, y = label, color = scale)) +
  geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey40") +
  geom_pointrange(
    aes(xmin = low, xmax = up),
    position = position_dodge(width = 0.55),
    linewidth = 0.85,
    fatten = 2.5
  ) +
  scale_color_manual(values = scale_colors, name = "Scale") +
  scale_y_discrete(labels = function(x) str_wrap(x, width = 22)) +
  labs(
    title = "Unique predictors across spatial scales",
    x = "Posterior estimate (95% CrI)",
    y = NULL
  ) +
  theme_bw(base_size = 13) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "top"
  )

unique_forest_plot
