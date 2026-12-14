library(brms)
library(tidyverse)
library(GGally)

# Prepare Fischer's hypergeometric likelihood function
source(here::here("R/functions/fisher_hyper_model.R"))
fisher_hyper <- fisher_hyper_model(here::here("stan/fisher_hyper.stan"))


# 1. Predictors check --------------------------------------------------

a <- GGally::ggpairs(syntopy_predictors$age_range_pred[,2:5])
b <- GGally::ggpairs(syntopy_predictors$res_partition_pred[,2:7])
c <- GGally::ggpairs(syntopy_predictors$res_partition_pred[,8:15])
d <- GGally::ggpairs(syntopy_predictors$stop_habitat_energy_pred[, c("hab_diff", "NDVI_loc", "NDVI_reg", "canopy_height")])
e <- GGally::ggpairs(syntopy_predictors$route_habitat_energy_pred[, c("hab_diff", "NDVI_loc", "NDVI_reg", "canopy_height")])

# Standardize pair-level predictors once across unique pairs
# (keeps 1-SD units identical between Route and Stop scales)
z <- function(x) as.numeric(scale(x))

age_range_z <- syntopy_predictors$age_range_pred |>
  dplyr::mutate(
    pair_age_z      = z(pair_age),
    sympatry_z      = z(sympatry),
    symmetry_z      = z(symmetry),
    sqrt_cen_dist_z = z(sqrt(cen_dist))
  )

res_partition_z <- syntopy_predictors$res_partition_pred |>
  dplyr::mutate(
    sqrt_mass_diff_z     = z(sqrt(mass_diff)),
    log_mass_mean_z      = z(log10(mass_mean)),
    diet_z               = z(diet),
    forag_strat_z        = z(forag_strat),
    diet_spec_mean_z     = z(diet_spec_mean),
    forag_spec_mean_z    = z(forag_spec_mean),
    sqrt_beak.PCA_dist_z = z(sqrt(beak.PCA_dist)),
    sqrt_beak.PC1_diff_z = z(sqrt(beak.PC1_diff)),
    sqrt_beak.PC2_diff_z = z(sqrt(beak.PC2_diff)),
    sqrt_beak.PC3_diff_z = z(sqrt(beak.PC3_diff))
  )

pair_hab_z <- syntopy_predictors$route_habitat_energy_pred |>
  dplyr::select(pair_id, hab_diff) |>
  dplyr::mutate(hab_diff_z = z(hab_diff))

model_priors <- c(
  prior(normal(0, 3), class = "b"),        # Prior for predictors
  prior(normal(0, 3), class = "Intercept") # Prior for the Intercept
)

# 2. Route-scale models ----------------------------------------------------

# Sanity checks for physical bounds
stopifnot(all(syntopy_predictors$route_data$k >= (syntopy_predictors$route_data$m1 + syntopy_predictors$route_data$m2 - syntopy_predictors$route_data$N)))
stopifnot(all(syntopy_predictors$route_data$k <= syntopy_predictors$route_data$m1))
stopifnot(all(syntopy_predictors$route_data$k <= syntopy_predictors$route_data$m2))
stopifnot(all(syntopy_predictors$route_data$N > 0))

route.model_df <- syntopy_predictors$route_data |>
  dplyr::left_join(age_range_z,     by = "pair_id", relationship = "one-to-one") |>
  dplyr::left_join(res_partition_z, by = "pair_id", relationship = "one-to-one") |>
  dplyr::left_join(pair_hab_z,      by = "pair_id", relationship = "one-to-one") |>
  dplyr::left_join(
    syntopy_predictors$route_habitat_energy_pred |>
      dplyr::select(pair_id, NDVI_loc, canopy_height),
    by = "pair_id",
    relationship = "one-to-one"
  ) |>
  dplyr::mutate(
    sqrt_canopy_height_z = z(sqrt(canopy_height)),
    NDVI_loc_z           = z(NDVI_loc)
  )

### + model formulas ----
route.brm.models <- list(
  # 1. Age-range metrics
  M1_age_range = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + symmetry_z + sqrt_cen_dist_z,

  # 2. Habitat selection
  M2_habitat = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + hab_diff_z,

  # 3. Resource partitioning: sqrt(mass_diff) + diet + foraging strategy
  M3a_res_mass = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_mass_diff_z + diet_z + forag_strat_z,

  # 4. Resource partitioning: sqrt(beak.PCA_dist) + diet + foraging strategy
  M3b_res_beak = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PCA_dist_z + diet_z + forag_strat_z,

  # 5. Ecological specialization (Levins)
  M4_specialization = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + diet_spec_mean_z + forag_spec_mean_z,

  # 6. Energy: sqrt(canopy_height)
  M5a_energy_canopy = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_canopy_height_z,

  # 7. Energy: local NDVI
  M5b_energy_ndvi = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + NDVI_loc_z,

  # 8. Energy: resource demand (mean body mass)
  M6_energy_mass = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + log_mass_mean_z
)

### + fit models ----
out_dir_route <- here::here("output", "brms_fits/route_level")
dir.create(out_dir_route, recursive = TRUE, showWarnings = FALSE)

route.brm.fits <- purrr::imap(route.brm.models, function(form, m_name) {
  message(sprintf("Fitting route_%s ...", m_name))
  brm(
    formula    = form,
    data       = route.model_df,
    family     = fisher_hyper$family,
    stanvars   = fisher_hyper$stanvar,
    prior      = model_priors,
    init       = 0,     # Initializes all parameters at 0 for safe start
    chains     = 4,
    iter       = 3000,
    warmup     = 1500,
    cores      = 4,
    control    = list(adapt_delta = 0.95),
    file       = file.path(out_dir_route, paste0("route_", m_name)),
    file_refit = "on_change"
  )
})

summary(route.brm.fits$M1_age_range)
fixef(route.brm.fits$M1_age_range)
fixef(route_M3c_res_beak_axes)
plot(route_M3c_res_beak_axes)
# Model inspection
route_check <- inspect_brms_models(
  fit_list         = route.brm.fits,
  include_intercept = FALSE,
  focal_only        = FALSE,   # set TRUE to hide repeated pair_age_z / sympatry_z in M2–M6
  show_trace_plots  = FALSE,   # set TRUE to step through plot(fit) in RStudio
  save_trace_pdf    = here::here("output", "figures", "route_brms_traceplots.pdf")
)

# 1. Check convergence (want max_rhat <= 1.01 and n_divergent == 0)
print(route_check$diagnostics)

# 2. View full fixef() table across all 8 models
print(route_check$fixef_table, n = Inf)

# 3. Display the structured forest plot
print(route_check$forest_plot)

ggplot2::ggsave(
  filename = here::here("output", "figures", "route_brms_forestplot.pdf"),
  plot     = route_check$forest_plot,
  width    = 10,
  height   = 9,
  units    = "in"
)

# 3. Stop-scale model -----------------------------------------------

# Sanity checks for physical bounds
stopifnot(all(syntopy_predictors$stop_data$k >= (syntopy_predictors$stop_data$m1 + syntopy_predictors$stop_data$m2 - syntopy_predictors$stop_data$N)))
stopifnot(all(syntopy_predictors$stop_data$k <= syntopy_predictors$stop_data$m1))
stopifnot(all(syntopy_predictors$stop_data$k <= syntopy_predictors$stop_data$m2))
stopifnot(all(syntopy_predictors$stop_data$N > 0))

# Join stop_data with predictors by pair_id and RTENO
stop.model_df <- syntopy_predictors$stop_data |>
  dplyr::left_join(age_range_z,     by = "pair_id", relationship = "many-to-one") |>
  dplyr::left_join(res_partition_z, by = "pair_id", relationship = "many-to-one") |>
  dplyr::left_join(pair_hab_z,      by = "pair_id", relationship = "many-to-one") |>
  dplyr::left_join(
    syntopy_predictors$stop_habitat_energy_pred |>
      dplyr::select(pair_id, RTENO, NDVI_loc, canopy_height),
    by = c("pair_id", "RTENO"),
    relationship = "one-to-one"
  ) |>
  dplyr::mutate(
    sqrt_canopy_height_z = z(sqrt(canopy_height)),
    NDVI_loc_z           = z(NDVI_loc)
  )

### + model formulas ----
stop.brm.models <- list(
  # 1. Age-range metrics
  M1_age_range = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + symmetry_z + sqrt_cen_dist_z + (1 | pair_id),

  # 2. Habitat selection
  M2_habitat = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + hab_diff_z + (1 | pair_id),

  # 3. Resource partitioning: sqrt(mass_diff) + diet + foraging strategy
  M3a_res_mass = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_mass_diff_z + diet_z + forag_strat_z + (1 | pair_id),

  # 4. Resource partitioning: sqrt(beak.PCA_dist) + diet + foraging strategy
  M3b_res_beak = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PCA_dist_z + diet_z + forag_strat_z + (1 | pair_id),

  # 5. Ecological specialization (Levins)
  M4_specialization = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + diet_spec_mean_z + forag_spec_mean_z + (1 | pair_id),

  # 6. Energy: sqrt(canopy_height)
  M5a_energy_canopy = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_canopy_height_z + (1 | pair_id),

  # 7. Energy: local NDVI
  M5b_energy_ndvi = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + NDVI_loc_z + (1 | pair_id),

  # 8. Energy: resource demand (mean body mass)
  M6_energy_mass = k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + log_mass_mean_z + (1 | pair_id)
)

### + fit models ----
out_dir_stop <- here::here("output", "brms_fits/stop_level")
dir.create(out_dir_stop, recursive = TRUE, showWarnings = FALSE)

stop.brm.fits <- purrr::imap(stop.brm.models, function(form, m_name) {
  message(sprintf("Fitting stop_%s ...", m_name))
  brm(
    formula    = form,
    data       = stop.model_df,
    family     = fisher_hyper$family,
    stanvars   = fisher_hyper$stanvar,
    prior      = model_priors,
    init       = 0,     # Initializes all parameters at 0 for safe start
    chains     = 4,
    iter       = 3000,
    warmup     = 1500,
    cores      = 4,
    control    = list(adapt_delta = 0.95),
    file       = file.path(out_dir_stop, paste0("stop_", m_name)),
    file_refit = "on_change"
  )
})

summary(stop.brm.fits$M1_age_range)
fixef(stop.brm.fits$M1_age_range)
summary(stop.brm.fits$M3a_res_mass)
fixef(stop.brm.fits$M6_energy_mass)
plot(stop.brm.fits$M3b_res_beak)
#bayesplot::mcmc_pairs(stop.brm.fits$M2_habitat)


# 1. Check convergence (want max_rhat <= 1.01 and n_divergent == 0)
stop_check <- inspect_brms_models(
  fit_list         = stop.brm.fits,
  include_intercept = FALSE,
  focal_only        = FALSE,   # set TRUE to hide repeated pair_age_z / sympatry_z in M2–M6
  show_trace_plots  = FALSE,   # set TRUE to step through plot(fit) in RStudio
  save_trace_pdf    = here::here("output", "figures", "stop_brms_traceplots.pdf")
)
# 2. View full fixef() table across all 8 models
print(stop_check$fixef_table, n = Inf)

# 3. Display the structured forest plot
print(stop_check$forest_plot)

ggplot2::ggsave(
  filename = here::here("output", "figures", "stop_brms_forestplot.pdf"),
  plot     = stop_check$forest_plot +
    ggplot2::labs(title = "Stop-Scale brms Models: Posterior Estimates (95% CrI)"),
  width    = 10,
  height   = 9,
  units    = "in"
)

# 4. Model comparison and check -------------------------------------------------------

# https://ofelipebandeira.medium.com/are-you-sure-your-posterior-makes-sense-97b396ba0ea5
