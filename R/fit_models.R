library(brms)
library(tidyverse)
library(GGally)

# Prepare Fischer's hypergeometric likelihood function
source(here::here("R/functions/fisher_hyper_model.R"))
fisher_hyper <- fisher_hyper_model(here::here("stan/fisher_hyper.stan"))


# To Do
#' find the non-native species - house sparrow, common myna
#' explore the suspicious species with maps
#' EDA with boxplots ggally library
#' decide which models to include
#' find the appropriate predictor transformations
#' When to use the sqrt and log tranform?
#' should I scale beak variables before PCA?
#' make the decision board for the EDA and model selection
#' use red and blue for different scales
#' explore different plot: spider,

# 1. Predictors check --------------------------------------------------

a <- GGally::ggpairs(age.range.pred[,2:5])
b <- GGally::ggpairs(res.partition.pred[,2:10])
c <- GGally::ggpairs(stop_data_environment[,9:11])
d <- GGally::ggpairs(route_data_environment[,3:5])

# Sanity checks for physical bounds
stopifnot(all(route_data$k >= (route_data$m1 + route_data$m2 - route_data$N)))
stopifnot(all(route_data$k <= route_data$m1))
stopifnot(all(route_data$k <= route_data$m2))
stopifnot(all(route_data$N > 0))

# 2. Route-scale models ----------------------------------------------------
route.model_df <- syntopy_predictors$route_data |>
  dplyr::left_join(syntopy_predictors$age.range.pred, by = "pair_id") |>
  dplyr::left_join(syntopy_predictors$res.partition.pred, by = "pair_id") |>
  dplyr::left_join(
    syntopy_predictors$route_data_environment,
    by = c("sp1", "sp2", "pair_id")
  )
z <- function(x) as.numeric(scale(x))

route.model_df <- route.model_df |>
  dplyr::mutate(
    pair_age_z          = z(pair_age),
    sympatry_z          = z(sympatry),
    symmetry_z          = z(symmetry),
    sqrt_cen_dist_z     = z(sqrt(cen_dist)),
    mass_diff_z         = z(mass_diff),
    sqrt_mass_diff_z    = z(sqrt(mass_diff)),
    diet_z              = z(diet),
    sqrt_diet_z         = z(sqrt(diet)),
    forag_strat_z       = z(forag_strat),
    sqrt_beak.PC1_diff_z     = z(sqrt(beak.PC1_diff)),
    sqrt_beak.PC2_diff_z     = z(sqrt(beak.PC2_diff)),
    sqrt_beak.PC3_diff_z     = z(sqrt(beak.PC3_diff)),
    sqrt_beak.PCA_dist_z     = z(sqrt(beak.PCA_dist)),
    canopy_height_z     = z(canopy_height),
    sqrt_canopy_height_z = z(sqrt(canopy_height)),
    NDVI_loc_z          = z(NDVI_loc)
  )
### + model formulas ----
route.brm.models <- list(
  # 1. Age-range metrics
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + symmetry_z + sqrt_cen_dist_z,

  # 2. Resource partitioning: body mass + diet
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + mass_diff_z + diet_z,

  # 3. Resource partitioning: body mass + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + mass_diff_z + forag_strat_z,

  # 4. Resource partitioning: sqrt(mass_diff) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_mass_diff_z + forag_strat_z,

  # 5. Resource partitioning: sqrt(beak.PC1_diff) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PC1_diff_z + forag_strat_z,

  # 6. Resource partitioning: sqrt(beak.PC1_diff) + sqrt(beak.PC2_diff) + sqrt(beak.PC3_diff)
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PC1_diff_z + sqrt_beak.PC2_diff_z + sqrt_beak.PC3_diff_z,

  # 7. Resource partitioning: sqrt(beak.PCA_dist) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PCA_dist_z + forag_strat_z,

  # 8. Energy: canopy height
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + canopy_height_z,

  # 9. Energy: sqrt(canopy_height)
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_canopy_height_z,

  # 10. Energy: local NDVI
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + NDVI_loc_z
)

### + fit models ----
out_dir <- load_rds_folder(here::here("output", "brms_fits/route_level"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

model_priors <- c(
  prior(normal(0, 3), class = "b"),        # Prior for predictors
  prior(normal(0, 3), class = "Intercept") # Prior for the Intercept
)

route.brm.fit.1 <- brm(
  formula  = route.brm.models[[1]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_1")
)

route.brm.fit.2 <- brm(
  formula  = route.brm.models[[2]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_2")
)

route.brm.fit.3 <- brm(
  formula  = route.brm.models[[3]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_3")
)

route.brm.fit.4 <- brm(
  formula  = route.brm.models[[4]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_4")
)

route.brm.fit.5 <- brm(
  formula  = route.brm.models[[5]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_5")
)

route.brm.fit.6 <- brm(
  formula  = route.brm.models[[6]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_6")
)

route.brm.fit.7 <- brm(
  formula  = route.brm.models[[7]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_7")
)

route.brm.fit.8 <- brm(
  formula  = route.brm.models[[8]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_8")
)


route.brm.fit.9 <- brm(
  formula  = route.brm.models[[9]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_9")
)

route.brm.fit.10 <- brm(
  formula  = route.brm.models[[10]],
  data     = route.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "route_brm_fit_10")
)

summary(route.brm.fit.1)
fixef(route.brm.fit.10)
plot(route.brm.fit.2)
#bayesplot::mcmc_pairs(route.brm.fit.2)


# 3. Stop-scale model -----------------------------------------------

# Sanity checks for physical bounds
stopifnot(all(stop_data$k >= (stop_data$m1 + stop_data$m2 - stop_data$N)))
stopifnot(all(stop_data$k <= stop_data$m1))
stopifnot(all(stop_data$k <= stop_data$m2))
stopifnot(all(stop_data$N > 0))

# Join stop_data with range_metrics by species pair (sp1 and sp2)
stop.model_df <- syntopy_predictors$stop_data |>
  dplyr::left_join(syntopy_predictors$age.range.pred, by = "pair_id") |>
  dplyr::left_join(syntopy_predictors$res.partition.pred, by = "pair_id") |>
  dplyr::left_join(
    syntopy_predictors$stop_data_environment |>
      dplyr::select(sp1, sp2, RTENO, NDVI_loc, canopy_height),
    by = c("sp1", "sp2", "RTENO")
  )

stop.model_df <- stop.model_df |>
  dplyr::mutate(
    pair_age_z          = z(pair_age),
    sympatry_z          = z(sympatry),
    symmetry_z          = z(symmetry),
    sqrt_cen_dist_z     = z(sqrt(cen_dist)),
    mass_diff_z         = z(mass_diff),
    sqrt_mass_diff_z    = z(sqrt(mass_diff)),
    diet_z              = z(diet),
    sqrt_diet_z         = z(sqrt(diet)),
    forag_strat_z       = z(forag_strat),
    sqrt_beak.PC1_diff_z     = z(sqrt(beak.PC1_diff)),
    sqrt_beak.PC2_diff_z     = z(sqrt(beak.PC2_diff)),
    sqrt_beak.PC3_diff_z     = z(sqrt(beak.PC3_diff)),
    sqrt_beak.PCA_dist_z     = z(sqrt(beak.PCA_dist)),
    canopy_height_z     = z(canopy_height),
    sqrt_canopy_height_z = z(sqrt(canopy_height)),
    NDVI_loc_z          = z(NDVI_loc)
  )
### + model formulas ----
stop.brm.models <- list(
  # 1. Age-range metrics
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + symmetry_z + sqrt_cen_dist_z + (1 | pair_id),

  # 2. Resource partitioning: body mass + diet
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + mass_diff_z + diet_z + (1 | pair_id),

  # 3. Resource partitioning: body mass + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + mass_diff_z + forag_strat_z + (1 | pair_id),

  # 4. Resource partitioning: sqrt(mass_diff) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_mass_diff_z + forag_strat_z + (1 | pair_id),

  # 5. Resource partitioning: sqrt(beak.PC1_diff) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PC1_diff_z + forag_strat_z + (1 | pair_id),

  # 6. Resource partitioning: sqrt(beak.PC1_diff) + sqrt(beak.PC2_diff) + sqrt(beak.PC3_diff)
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PC1_diff_z + sqrt_beak.PC2_diff_z + sqrt_beak.PC3_diff_z + (1 | pair_id),

  # 7. Resource partitioning: sqrt(beak.PCA_dist) + foraging strategy
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_beak.PCA_dist_z + forag_strat_z + (1 | pair_id),

  # 8. Energy: canopy height
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + canopy_height_z + (1 | pair_id),

  # 9. Energy: sqrt(canopy_height)
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + sqrt_canopy_height_z + (1 | pair_id),

  # 10. Energy: local NDVI
  k | vint(m1, m2, N) ~
    pair_age_z + sympatry_z + NDVI_loc_z + (1 | pair_id)
)

### + fit models ----
out_dir <- here::here("output", "brms_fits/stop_level")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

model_priors <- c(
  prior(normal(0, 3), class = "b"),        # Prior for predictors
  prior(normal(0, 3), class = "Intercept") # Prior for the Intercept
)

stop.brm.fit.1 <- brm(
  formula  = stop.brm.models[[1]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_1")
)

stop.brm.fit.2 <- brm(
  formula  = stop.brm.models[[2]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_2")
)

stop.brm.fit.3 <- brm(
  formula  = stop.brm.models[[3]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_3")
)

stop.brm.fit.4 <- brm(
  formula  = stop.brm.models[[4]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_4")
)

stop.brm.fit.5 <- brm(
  formula  = stop.brm.models[[5]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_5")
)

stop.brm.fit.6 <- brm(
  formula  = stop.brm.models[[6]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_6")
)

stop.brm.fit.7 <- brm(
  formula  = stop.brm.models[[7]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_7")
)

stop.brm.fit.8 <- brm(
  formula  = stop.brm.models[[8]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_8")
)

stop.brm.fit.9 <- brm(
  formula  = stop.brm.models[[9]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_9")
)

stop.brm.fit.10 <- brm(
  formula  = stop.brm.models[[10]],
  data     = stop.model_df,
  family   = fisher_hyper$family,
  stanvars = fisher_hyper$stanvar,
  prior    = model_priors,
  init     = 0,     # Initializes all parameters at 0 for safe start
  chains   = 4,
  iter     = 3000,
  warmup   = 2000,
  cores    = 4,
  file     = file.path(out_dir, "stop_brm_fit_10")
)

summary(stop.brm.fit.4)
fixef(stop.brm.fit.10)
plot(stop.brm.fit.7)
#bayesplot::mcmc_pairs(route.brm.fit.2)

summary(stop_brm_fit_3)
fixef(stop_brm_fit_3)
plot(stop_brm_fit_3)

