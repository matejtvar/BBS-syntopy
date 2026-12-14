# ---- BBS Syntopy: Poster Figures (show_results.R) ----
# Adapted from Remeš & Harmáčková (2025) for two-scale (Route vs. Stop) BBS analysis

library(brms)
library(cowplot)
library(dplyr)
library(ggExtra)
library(ggplot2)
library(ggpubr)
library(grid)
library(here)
library(phytools)
library(purrr)
library(stringr)
library(tibble)
library(tidyr)

# 0. Global styling & output directory ------------------------------------
fig_dir <- here::here("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# High-contrast, colorblind-friendly palette (Blue = Route, Red/Vermilion = Stop)
# Swap to c("Route Scale" = "#009E73", "Stop Scale" = "#E69F00") if preferred
scale_colors <- c(
  "Route Scale" = "#0072B2",
  "Stop Scale"  = "#D55E00"
)

poster_theme <- theme_bw(base_size = 14) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 15),
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 13),
    axis.text        = element_text(size = 11),
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 12)
  )

# Helper to load saved brms .rds models in numeric order (1..10)
load_rds_folder <- function(folder_path) {
  files <- list.files(path = folder_path, pattern = "\\.rds$", full.names = TRUE)
  files <- stringr::str_sort(files, numeric = TRUE)
  models <- lapply(files, readRDS)
  names(models) <- tools::file_path_sans_ext(basename(files))
  models
}

route_fits <- load_rds_folder(here::here("output", "brms_fits/route_level"))
stop_fits  <- load_rds_folder(here::here("output", "brms_fits/stop_level"))

library(dplyr)
library(ggplot2)
library(patchwork) # for optional side-by-side export

# Shared x-axis limits across both plots (with a little padding)
x_lim <- range(c(poster_df$q2.5, poster_df$q97.5), na.rm = TRUE)
x_lim <- x_lim + c(-0.08, 0.08) * diff(x_lim)

# Reusable plotting function so both panels look identical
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
    facet_grid(
      hypothesis ~ .,
      scales = "free_y",
      space  = "free_y",
      switch = "y"
    ) +
    scale_color_manual(values = scale_colors, name = "Spatial scale") +
    scale_fill_manual(values = c(scale_colors, "none" = "white"), guide = "none") +
    coord_cartesian(xlim = x_lim) +
    labs(
      title = title_txt,
      x     = "Standardized effect size (95% CrI)",
      y     = NULL
    ) +
    theme_bw(base_size = 14) +
    theme(
      plot.title         = element_text(hjust = 0.5, face = "bold", size = 14),
      strip.placement    = "outside",
      strip.background   = element_rect(fill = "grey94", color = "grey75"),
      strip.text.y.left  = element_text(angle = 0, face = "bold", size = 11, hjust = 0.5),
      panel.grid.minor   = element_blank(),
      panel.grid.major.y = element_line(color = "grey92"),
      legend.position    = if (show_legend) "top" else "none",
      legend.title       = element_text(face = "bold")
    )
}

# Plot 1: Geography, Habitat & Energy
df_env <- poster_df |>
  dplyr::filter(hypothesis %in% c("Geography & Time", "Habitat Selection", "Energy & Demand"))

p_forest_env <- make_forest_panel(df_env, "Geography, Habitat & Energy")

# Plot 2: Resource Partitioning & Specialization
df_traits <- poster_df |>
  dplyr::filter(hypothesis %in% c("Resource Partitioning", "Ecological Specialization"))

p_forest_traits <- make_forest_panel(df_traits, "Resource Partitioning & Specialization")

# Save individually (flexible placement on poster)
ggsave(
  here::here("output", "figures", "poster_forest_1_env.pdf"),
  plot = p_forest_env, width = 7.5, height = 5.5
)
ggsave(
  here::here("output", "figures", "poster_forest_2_traits.pdf"),
  plot = p_forest_traits, width = 7.5, height = 4.6
)

# Optional: save side-by-side as one wide poster figure with a single shared legend
p_combined <- (p_forest_env + p_forest_traits) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(
  here::here("output", "figures", "poster_forest_side_by_side.pdf"),
  plot = p_combined, width = 14.5, height = 5.5
)

# ---- BBS Syntopy: Figures 2, 3 & S2.7 (Adapted from Remeš & Harmáčková 2025) ----

library(dplyr)
library(ggplot2)
library(here)
library(patchwork)

fig_dir <- here::here("output", "figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

scale_colors <- c(
  "Route Scale" = "#0072B2",
  "Stop Scale"  = "#D55E00"
)

poster_theme <- theme_bw(base_size = 14) +
  theme(
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 15),
    panel.grid.minor = element_blank(),
    axis.title       = element_text(size = 13),
    axis.text        = element_text(size = 11),
    legend.title     = element_text(size = 13, face = "bold"),
    legend.text      = element_text(size = 12)
  )

# 1. Prepare combined two-scale dataframe ---------------------------------
route_scores <- syntopy_predictors$route_data_indicies |>
  dplyr::select(pair_id, sp1, sp2, log_OR) |>
  dplyr::mutate(Scale = "Route Scale")

stop_scores <- syntopy_predictors$stop_data_indicies |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_")) |>
  dplyr::group_by(pair_id, sp1, sp2) |>
  dplyr::summarise(log_OR = mean(log_OR, na.rm = TRUE), .groups = "drop") |>
  dplyr::mutate(Scale = "Stop Scale")

plot_df <- dplyr::bind_rows(route_scores, stop_scores) |>
  dplyr::left_join(syntopy_predictors$age_range_pred, by = "pair_id") |>
  dplyr::left_join(syntopy_predictors$res_partition_pred, by = "pair_id") |>
  dplyr::left_join(syntopy_predictors$route_habitat_energy_pred, by = "pair_id") |>
  dplyr::mutate(
    Scale = factor(Scale, levels = c("Route Scale", "Stop Scale")),
    Habitat_factor = factor(
      ifelse(hab_diff == 0, "Same", "Different"),
      levels = c("Same", "Different")
    )
  ) |>
  dplyr::filter(is.finite(log_OR))

# Shared y-axis limits across Figures 2 and 3
y_lim <- range(plot_df$log_OR, na.rm = TRUE)
y_lim <- y_lim + c(-0.05, 0.08) * diff(y_lim)


# 2. Figure 2: Baseline Covariates + Aligned Marginal Histogram -----------
# Linear x-axes match the untransformed pair_age_z and sympatry_z terms in M1
p_symp <- ggplot(plot_df, aes(x = sympatry, y = log_OR, color = Scale, fill = Scale)) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "A",
    x   = "Degree of range sympatry",
    y   = expression("Syntopy (log"[e] * " Odds Ratio)")
  ) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_age <- ggplot(plot_df, aes(x = pair_age, y = log_OR, color = Scale, fill = Scale)) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "B",
    x   = "Pair age (My)",
    y   = NULL
  ) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

p_marg <- ggplot(plot_df, aes(x = log_OR, fill = Scale, color = Scale)) +
  geom_vline(xintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_histogram(position = "identity", alpha = 0.45, bins = 22, linewidth = 0.35) +
  coord_flip(xlim = y_lim) +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  labs(x = NULL, y = "Pairs (n)") +
  poster_theme +
  theme(
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

fig2 <- (p_symp + p_age + p_marg) +
  plot_layout(widths = c(1, 1, 0.35), guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig2_baseline_covariates.pdf"), fig2, width = 10, height = 4.8)
ggsave(file.path(fig_dir, "Fig2_baseline_covariates.png"), fig2, width = 10, height = 4.8, dpi = 300)


# 3. Figure 3: 2x2 Key Ecological Predictors (Scatter + Boxplot) ----------
# Highlighting your strongest predictors (NDVI, Habitat, Diet & Foraging specialization).
# Swap x-variables if you prefer mass_diff (scale_x_sqrt), canopy_height (scale_x_sqrt),
# or mass_mean (scale_x_log10).

p_ndvi <- ggplot(plot_df, aes(x = NDVI_loc, y = log_OR, color = Scale, fill = Scale)) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "A",
    x   = "Local NDVI",
    y   = expression("Syntopy (log"[e] * " Odds Ratio)")
  ) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_hab <- ggplot(
  dplyr::filter(plot_df, !is.na(Habitat_factor)),
  aes(x = Habitat_factor, y = log_OR, fill = Scale, color = Scale)
) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_boxplot(
    alpha          = 0.75,
    width          = 0.55,
    outlier.size   = 1.4,
    position       = position_dodge(width = 0.68)
  ) +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "B",
    x   = "Habitat category",
    y   = NULL
  ) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

p_diet_spec <- ggplot(plot_df, aes(x = diet_spec_mean, y = log_OR, color = Scale, fill = Scale)) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "C",
    x   = "Diet specialization (Levins index)",
    y   = expression("Syntopy (log"[e] * " Odds Ratio)")
  ) +
  poster_theme +
  theme(plot.tag = element_text(face = "bold", size = 14))

p_forag_spec <- ggplot(plot_df, aes(x = forag_spec_mean, y = log_OR, color = Scale, fill = Scale)) +
  geom_hline(yintercept = 0, linewidth = 0.6, linetype = "dashed", color = "grey45") +
  geom_point(size = 2.1, alpha = 0.7) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.18, linewidth = 1) +
  scale_color_manual(values = scale_colors, name = "Spatial scale") +
  scale_fill_manual(values = scale_colors, name = "Spatial scale") +
  coord_cartesian(ylim = y_lim) +
  labs(
    tag = "D",
    x   = "Foraging specialization (Levins index)",
    y   = NULL
  ) +
  poster_theme +
  theme(
    plot.tag     = element_text(face = "bold", size = 14),
    axis.text.y  = element_blank(),
    axis.ticks.y = element_blank()
  )

fig3 <- ((p_ndvi + p_hab) / (p_diet_spec + p_forag_spec)) +
  plot_layout(guides = "collect") &
  theme(legend.position = "top")

ggsave(file.path(fig_dir, "Fig3_key_predictors.pdf"), fig3, width = 9.0, height = 8.2)
ggsave(file.path(fig_dir, "Fig3_key_predictors.png"), fig3, width = 9.0, height = 8.2, dpi = 300)


# 4. Optional Figure S2.7: Sympatry vs. Pair Age (Unique Sister Pairs) ----
pairs_unique <- plot_df |>
  dplyr::filter(Scale == "Route Scale") |>
  dplyr::distinct(pair_id, .keep_all = TRUE)

ct <- cor.test(pairs_unique$pair_age, pairs_unique$sympatry)
cor_label <- sprintf("r = %.2f (p = %.3f, n = %d)", ct$estimate, ct$p.value, nrow(pairs_unique))

fig_s2_7 <- ggplot(pairs_unique, aes(x = pair_age, y = sympatry)) +
  geom_point(size = 2.2, alpha = 0.75, color = "#0072B2") +
  geom_smooth(method = "lm", se = TRUE, color = "#0072B2", fill = "#0072B2", alpha = 0.2) +
  annotate(
    "text", x = Inf, y = Inf, label = cor_label,
    hjust = 1.08, vjust = 1.6, size = 4.2, fontface = "italic"
  ) +
  labs(
    x = "Pair age (My)",
    y = "Degree of range sympatry"
  ) +
  poster_theme

ggsave(file.path(fig_dir, "FigS2_7_sympatry_vs_age.pdf"), fig_s2_7, width = 6.0, height = 4.8)

