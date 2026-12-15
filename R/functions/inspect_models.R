library(brms)
library(dplyr)
library(ggplot2)
library(purrr)
library(stringr)
library(tibble)

inspect_brms_models <- function(
    fit_list,
    include_intercept = FALSE,
    focal_only        = FALSE,
    show_trace_plots  = FALSE,
    save_trace_pdf    = NULL
) {
  # Clean model names (handles both "M1_age_range" and "route_M1_age_range")
  clean_names <- stringr::str_remove(names(fit_list), "^(route|stop)_")
  names(fit_list) <- clean_names

  # Human-readable labels for predictors and models
  term_labels <- c(
    "Intercept"            = "Intercept",
    "pair_age_z"           = "Pair age",
    "sympatry_z"           = "Range sympatry",
    "symmetry_z"           = "Range symmetry",
    "sqrt_cen_dist_z"      = "Centroid dist. (sqrt)",
    "hab_diff_z"           = "Habitat diff.",
    "sqrt_mass_diff_z"     = "Body mass diff. (sqrt)",
    "diet_z"               = "Diet dist.",
    "forag_strat_z"        = "Foraging strat. dist.",
    "sqrt_beak.PCA_dist_z" = "Beak PCA dist. (sqrt)",
    "diet_spec_mean_z"     = "Diet specialization",
    "forag_spec_mean_z"    = "Foraging specialization",
    "sqrt_canopy_height_z" = "Canopy height (sqrt)",
    "NDVI_loc_z"           = "Local NDVI",
    "log_mass_mean_z"      = "Mean body mass (log10)"
  )

  model_labels <- c(
    "M1_age_range"      = "M1: Age & Range",
    "M2_habitat"        = "M2: Habitat",
    "M3a_res_mass"      = "M3a: Resource (Mass)",
    "M3b_res_beak"      = "M3b: Resource (Beak)",
    "M4_specialization" = "M4: Specialization",
    "M5a_energy_canopy" = "M5a: Energy (Canopy)",
    "M5b_energy_ndvi"   = "M5b: Energy (NDVI)",
    "M6_energy_mass"    = "M6: Energy (Mass)"
  )

  # 1. Extract fixef() table + per-parameter Rhat
  fixef_tbl <- purrr::imap_dfr(fit_list, function(fit, m_name) {
    fe <- as.data.frame(brms::fixef(fit, probs = c(0.025, 0.975)))
    fe$term <- rownames(fe)

    rhats <- brms::rhat(fit)
    b_names <- ifelse(fe$term == "Intercept", "b_Intercept", paste0("b_", fe$term))

    tibble::tibble(
      model         = m_name,
      model_label   = dplyr::coalesce(unname(model_labels[m_name]), m_name),
      term          = fe$term,
      label         = dplyr::coalesce(unname(term_labels[fe$term]), fe$term),
      estimate      = fe$Estimate,
      est_error     = fe$Est.Error,
      q2.5          = fe$Q2.5,
      q97.5         = fe$Q97.5,
      excludes_zero = (fe$Q2.5 > 0) | (fe$Q97.5 < 0),
      rhat          = unname(rhats[b_names])
    )
  })

  # 2. Model-level MCMC diagnostics
  diag_tbl <- purrr::imap_dfr(fit_list, function(fit, m_name) {
    rhats <- brms::rhat(fit)
    np <- brms::nuts_params(fit)
    n_div <- sum(np$Value[np$Parameter == "divergent__"])

    tibble::tibble(
      model       = m_name,
      max_rhat    = round(max(rhats, na.rm = TRUE), 4),
      n_divergent = as.integer(n_div)
    )
  })

  # 3. Forest plot (faceted by model so repeated covariates stay separated)
  plot_df <- fixef_tbl
  if (!include_intercept) {
    plot_df <- dplyr::filter(plot_df, term != "Intercept")
  }
  if (focal_only) {
    plot_df <- dplyr::filter(
      plot_df,
      model == "M1_age_range" | !(term %in% c("pair_age_z", "sympatry_z"))
    )
  }

  plot_df <- plot_df |>
    dplyr::mutate(
      model_label = factor(model_label, levels = unique(model_label)),
      label       = factor(label, levels = rev(unique(label)))
    )

  forest_plot <- ggplot(plot_df, aes(x = estimate, y = label, color = excludes_zero)) +
    geom_vline(xintercept = 0, linetype = "dashed", linewidth = 0.6, color = "grey45") +
    geom_pointrange(aes(xmin = q2.5, xmax = q97.5), linewidth = 0.8, fatten = 2.5) +
    facet_wrap(~ model_label, scales = "free_y", ncol = 2) +
    scale_color_manual(
      values = c("FALSE" = "#7F8C8D", "TRUE" = "#0072B2"),
      labels = c("FALSE" = "95% CrI crosses 0", "TRUE" = "95% CrI excludes 0"),
      name   = NULL
    ) +
    labs(
      title = "Route-Scale brms Models: Posterior Estimates (95% CrI)",
      x     = "Standardized posterior estimate (log-odds scale)",
      y     = NULL
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title       = element_text(hjust = 0.5, face = "bold"),
      strip.background = element_rect(fill = "grey94"),
      strip.text       = element_text(face = "bold", size = 10),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom"
    )

  # 4. brms::plot() trace & density diagnostics
  if (!is.null(save_trace_pdf)) {
    dir.create(dirname(save_trace_pdf), recursive = TRUE, showWarnings = FALSE)
    grDevices::pdf(save_trace_pdf, width = 10, height = 7)
    purrr::iwalk(fit_list, function(fit, m_name) {
      plot(fit, ask = FALSE)
    })
    grDevices::dev.off()
    message("Saved brms trace/density plots to: ", save_trace_pdf)
  }

  if (show_trace_plots) {
    purrr::iwalk(fit_list, function(fit, m_name) {
      message("Showing brms plot() for: ", m_name)
      plot(fit, ask = TRUE)
    })
  }

  list(
    fixef_table = fixef_tbl,
    diagnostics = diag_tbl,
    forest_plot = forest_plot
  )
}
