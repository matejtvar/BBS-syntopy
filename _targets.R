library(targets)

tar_option_set(
  packages = c(
    "dplyr", "sf", "tidyr", "purrr", "tibble", "here", "readxl",
    "ggplot2", "ebirdst", "clootl", "diverge", "ape", "phytools",
    "cluster", "CooccurrenceAffinity", "gawdis", "FD", "factoextra",
    "gridExtra", "corrplot", "brms", "GGally"
  ),
  format = "rds"
)

tar_source(files = "R/functions")

list(
  # Input data & Stan files
  tar_target(bbs_file, "data/bbs_data/bbs_dataset.RData", format = "file"),
  tar_target(taxonomy_dir, "data/AvesDataLite-main", format = "file"),
  tar_target(ebirdst_dir, ebirdst::ebirdst_data_dir(), format = "file"),
  tar_target(avoniche_file, "data/Avoniche2_eBird2021.csv", format = "file"),
  tar_target(avonet_file, "data/AVONET Supplementary dataset 1.xlsx", format = "file"),
  tar_target(stan_fisher_file, "stan/fisher_hyper.stan", format = "file"),

  # Script files tracked as file targets
  tar_target(import_data_script, "R/import_data.R", format = "file"),
  tar_target(syntopy_script, "R/syntopy_predictors.R", format = "file"),
  tar_target(fit_models_script, "R/fit_models.R", format = "file"),

  # Single analysis year (change and run tar_make() to switch years)
  tar_target(analysis_year, 2019L),

  tar_target(
    import_data,
    {
      file_deps <- c(bbs_file, taxonomy_dir, ebirdst_dir, avoniche_file, avonet_file)
      script_dep <- import_data_script
      fn_deps <- list(
        extract_sister_ages,
        calculate_sympatry
      )
      source(script_dep, local = TRUE)$value
    }
  ),

  tar_target(
    env_pair_results,
    {
      fn_deps <- list(calculate_pair_var, calculate_pair_var_set)
      year <- analysis_year
      list2env(import_data, envir = environment())

      dat_year <- dat |>
        dplyr::filter(Year == year) |>
        sf::st_as_sf(crs = 4326)

      data_environment_yr <- data_environment |>
        dplyr::select(RTENO, Year, NDVI_loc, NDVI_reg, canopy_height) |>
        dplyr::filter(Year == year)

      variable_names <- c("NDVI_loc", "NDVI_reg", "canopy_height")

      calculate_pair_var_set(
        variable_df    = data_environment_yr,
        variable_names = variable_names,
        pairs_df       = sympatric_pairs,
        range_list     = ranges,
        bbs_dat        = dat_year,
        route_subset   = "all_overlap",
        level          = "route"
      )
    }
  ),

  tar_target(
    syntopy_predictors,
    {
      script_dep <- syntopy_script
      fn_deps <- list(
        calculate_route_counts,
        calculate_stop_counts,
        calculate_symmetry,
        calculate_centroid_distance,
        calculate_pair_var,
        calculate_pair_var_set,
        Levins,
        Pianka
      )
      year <- analysis_year
      results <- env_pair_results
      list2env(import_data, envir = environment())
      out <- source(script_dep, local = TRUE)$value
      out$year <- year
      out
    }
  ),

  tar_target(
    fit_models,
    {
      script_dep <- fit_models_script
      stan_dep <- stan_fisher_file
      fn_deps <- list(fisher_hyper_model)
      list2env(syntopy_predictors, envir = environment())
      source(script_dep, local = TRUE)$value
    }
  )
)
