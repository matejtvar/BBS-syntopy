# ---- BBS Syntopy Analysis ----
# Author: Matěj Tvarůžka
# Description: Data analysis of syntopy predictors with BBS dataset
# GitHub repository: https://github.com/matejtvar/BBS-syntopy

here::i_am("R/syntopy_predictors.R")
library(here)
here() # project path

# Libraries
library(dplyr)
library(sf)
library(purrr)
library(assertthat)
library(testthat)
library(usethis)
library(tidyr)
library(ggplot2)
library(targets)
library(cluster)
library(tibble)
library(readxl)
library(CooccurrenceAffinity)
library(gawdis)
library(FD)
library(factoextra)
library(gridExtra)
library(corrplot)
library(vegan)

# 1. Syntopy at route scale ----------------------------------------

# Selecting year
year <- 2019

dat_year <- dat |>
  dplyr::filter(Year == year) |>
  sf::st_as_sf(crs = 4326)

source(here::here("R/functions/calculate_route_counts.R"))

# Map calculate_route_counts across all sympatric sister pairs
route_counts <- map2_dfr(
  sympatric_pairs$sp1,
  sympatric_pairs$sp2,
  \(s1, s2) {
    calculate_route_counts(
      sp1 = s1,
      sp2 = s2,
      range_list = ranges,
      bbs_dat = dat_year,
      season_filter = c("breeding", "resident")
    )
  }
)

route_data <- bind_cols(sympatric_pairs, route_counts)

# Filter out pairs with no routes sampled (N == 0) for modeling
route_data <- route_data |>
  filter(N > 0)
# Note: for 2019 and 2017 there is just 1 pair with N=0, while for 2018 there are 2 pairs

# Calculate co-occurrence indicies for route counts
calc_log_OR <- function(N, m1, m2, k){
  a <- k
  b <- m1 - k
  c <- m2 - k
  d <- N - m1 - m2 + k
  # Haldane-Anscombe 0.5 continuity correction for empirical log-odds ratio
  empirical_log_or <- log(((a + 0.5) * (d + 0.5)) / ((b + 0.5) * (c + 0.5)))
  return(empirical_log_or)
}

route_data_indicies <- route_data |>
  dplyr::mutate(log_OR = purrr::pmap_dbl(list(N, m1, m2, k), calc_log_OR))

# Calculate affinity using CooccurrenceAffinity package
aff <- purrr::pmap(route_data[c("N", "m1", "m2", "k")], \(N, m1, m2, k) CooccurrenceAffinity::affinity2by2(x = k, marg = c(m1, m2, N)))
# Unlist into a matrix
aff_mat <- do.call(rbind, lapply(aff, \(x) unlist(x[c("est", "jaccard", "sorensen", "simpson")])))
route_data_indicies <- cbind(route_data_indicies, as.data.frame(aff_mat))
route_data_indicies <- route_data_indicies |>
  dplyr::rename(alpha_mle = est)

# 2. Syntopy at stop scale ------------------------------------------------
syntopic_routes <- route_data |>
  dplyr::filter(k > 0) |> # only pairs co-occurring at some routes can be used
  dplyr::select(sp1, sp2)

# Source the function
source(here::here("R/functions/calculate_stop_counts.R"))

# Map across sympatric pairs
stop_counts <- map2_dfr(
  syntopic_routes$sp1,
  syntopic_routes$sp2,
  \(s1, s2) {
    calculate_stop_counts(
      sp1 = s1,
      sp2 = s2,
      bbs_dat = dat_year
    )
  }
)
# Calculate co-occurrence indicies for stop counts
stop_data_indicies <- stop_counts |>
  dplyr::filter(m1 > 0 & m2 > 0) |>
  dplyr::mutate(log_OR = purrr::pmap_dbl(list(N, m1, m2, k), calc_log_OR))

# Calculate affinity using CooccurrenceAffinity package
aff <- purrr::pmap(stop_data_indicies[c("N", "m1", "m2", "k")], \(N, m1, m2, k) CooccurrenceAffinity::affinity2by2(x = k, marg = c(m1, m2, N)))
# Unlist into a matrix
aff_mat <- do.call(rbind, lapply(aff, \(x) unlist(x[c("est", "jaccard", "sorensen", "simpson")])))
stop_data_indicies <- cbind(stop_data_indicies, as.data.frame(aff_mat))
stop_data_indicies <- stop_data_indicies |>
  dplyr::rename(alpha_mle = est)

# 3. Range symmetry and other range metrics -------------------------------

# Source function
source(here::here("R/functions/calculate_symmetry.R"))

# Calculate range symmetry

range_metrics <- sympatric_pairs |>
  dplyr::mutate(
    symmetry = map2_dbl(sp1, sp2, \(sp1, sp2) {
      calculate_symmetry(
        sp1 = sp1, sp2 = sp2,
        range_list = ranges, season_filter = c("breeding", "resident"))
    })
  )

# Source function
source(here::here("R/functions/calculate_cen_dist.R"))

# Calculate centroid distance of the ranges for every pair in sister_pairs

range_metrics <- range_metrics |>
  mutate(
    centroid_dist_km = map2_dbl(sp1, sp2, \(s1, s2) {
      calculate_centroid_distance(
        sp1 = s1,
        sp2 = s2,
        range_list = ranges,
        season_filter = c("breeding", "resident"),
        unit = "km"
      )
    })
  )

# 4. Environmental predictors ---------------------------------------------
# list2env(c(data_import, syntopy_predictors), envir = environment())
data_environment_yr <- data_environment |>
  dplyr::select(RTENO, Year, NDVI_loc, NDVI_reg, canopy_height) |>
  dplyr::filter(Year == year)

# Map calculate_route_counts across all sympatric sister pairs
source(here::here("R/functions/calculate_pair_var.R"))

calculate_pair_var_set <- function(
    variable_df,
    variable_names,
    pairs_df,
    range_list,
    bbs_dat,
    season_filter = c("breeding", "resident"),
    route_subset = "all_overlap",
    level = "route"
) {
  # Check all requested variables exist upfront
  missing_vars <- setdiff(variable_names, names(variable_df))
  if (length(missing_vars) > 0) {
    stop("Missing variables in variable_df: ", paste(missing_vars, collapse = ", "))
  }

  # Compute long table across all pairs x variables
  long_res <- purrr::pmap_dfr(
    list(sp1 = pairs_df$sp1, sp2 = pairs_df$sp2),
    function(sp1, sp2) {
      purrr::map_dfr(variable_names, function(vname) {
        calculate_pair_var(
          variable_df   = variable_df,
          variable_name = vname,
          sp1           = sp1,
          sp2           = sp2,
          range_list    = range_list,
          bbs_dat       = bbs_dat,
          season_filter = season_filter,
          route_subset  = route_subset,
          level         = level
        )
      })
    }
  )

  # Pivot mean_val to wide format (one column per variable)
  wide_means <- long_res |>
    tidyr::pivot_wider(
      id_cols     = c(sp1, sp2, n_routes_overlap, n_routes_used),
      names_from  = variable_name,
      values_from = mean_val
    )

  list(long = long_res, wide = wide_means)
}

variable_names <- c(
  "NDVI_loc",
  "NDVI_reg",
  "canopy_height"
)


results <- calculate_pair_var_set(
  variable_df   = data_environment_yr,
  pairs_df = sympatric_pairs,
  variable_names = variable_names,
  range_list    = ranges,
  bbs_dat       = dat_year,
  route_subset  = "all_overlap",
  level         = "route"
)

route_data_environment <- results$wide |>
  dplyr::filter(n_routes_overlap != 0)

stop_data_environment <- stop_counts |>
  dplyr::left_join(data_environment_yr, by = c("RTENO"))

# 5. Traits and niche similarity --------------------------------

# Calculate Gower distance for traits from Avoniche
avoniche_names <- avoniche$Species2

# Diet dissimilarity
dietary_categories <- avoniche |>
  dplyr::select(-Family2, -Inferred, -MainDiet, -MainNiche) |>
  dplyr::select(Species2, Pa, Pt, Ne, Se, Fr, In, Ap, Vt, Ca) |>
  tibble::column_to_rownames(var = "Species2")

gd_diet <- FD::gowdis(dietary_categories)

diet_matrix <- as.matrix(gd_diet)
colnames(diet_matrix)[1:192] <- paste(avoniche_names)
rownames(diet_matrix)[1:192] <- paste(avoniche_names)

# Extract pairwise distance for each sister pair in diet (rowwise)
pair_niche_dissimilarity <- sympatric_pairs |>
  dplyr::rowwise() |>
  dplyr::mutate(
    gd_diet = dplyr::case_when(
      !(sp1 %in% rownames(diet_matrix)) | !(sp2 %in% colnames(diet_matrix)) ~ NA_real_,
      sp1 == sp2 ~ 0,
      TRUE ~ diet_matrix[sp1, sp2]
    )
  ) |>
  dplyr::ungroup()

# Foraging strategy dissimilarity
foraging_strategy <- avoniche |>
  dplyr::select(-Family2, -Inferred, -MainDiet, -MainNiche, -Pa, -Pt, -Ne, -Se, -Fr, -In, -Ap, -Vt, -Ca) |>
  tibble::column_to_rownames(var = "Species2")

gd_fs <-  FD::gowdis(foraging_strategy)

fs_matrix <- as.matrix(gd_fs)
colnames(fs_matrix)[1:192] <- paste(avoniche_names)
rownames(fs_matrix)[1:192] <- paste(avoniche_names)

# Extract pairwise distance for each sister pair in diet (rowwise)
pair_niche_dissimilarity <- pair_niche_dissimilarity |>
  dplyr::rowwise() |>
  dplyr::mutate(
    gd_forag_strat = dplyr::case_when(
      !(sp1 %in% rownames(fs_matrix)) | !(sp2 %in% colnames(fs_matrix)) ~ NA_real_,
      sp1 == sp2 ~ 0,
      TRUE ~ fs_matrix[sp1, sp2]
    )
  ) |>
  dplyr::ungroup() |>
  dplyr::select(-age_myr, -sympatry) |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "__"))


# Calculate trait dissimilarity from Avonet

# Body mass: difference in logs of mass
pair_mass_diff <- avonet |>
  dplyr::select(Species2, Mass, pair_id, role) |>
  dplyr::group_by(pair_id) |>
  dplyr::summarise(
    sp1 = dplyr::first(Species2),
    sp2 = dplyr::last(Species2),
    mass_1 = dplyr::first(Mass),
    mass_2 = dplyr::last(Mass),
    mass_diff = abs(log10(dplyr::first(Mass)) - log10(dplyr::last(Mass))),
    .groups = "drop"
  )
pair_diff_table <- pair_mass_diff |>
  dplyr::left_join(
    niche_dissimilarity |> dplyr::select(pair_id, gd_diet, gd_forag_strat),
    by = "pair_id"
  ) |>
  dplyr::select(-mass_1, -mass_2)

# PCA of beak differences
beak_morph <- c("Beak.Width", "Beak.Length_Culmen", "Beak.Length_Nares", "Beak.Depth")

traits_df <- avonet |>
  dplyr::select(Species2, all_of(beak_morph), pair_id, role)
summary(traits_df)

res.pca <- stats::prcomp(log10(traits_df[, beak_morph]))
print(res.pca)
summary(res.pca)

pair_pca_diff <- cbind(traits_df[, c("pair_id", "Species2")], res.pca$x[, 1:4]) |>
  dplyr::group_by(pair_id) |>
  dplyr::summarise(
    sp1 = dplyr::first(Species2),
    sp2 = dplyr::last(Species2),
    PC1_diff = abs(diff(PC1)),
    PC2_diff = abs(diff(PC2)),
    PC3_diff = abs(diff(PC3)),
    PC4_diff = abs(diff(PC4)),
    # Using stats::dist() on PC1–PC2 (2D space):
    PCA_Euclidean_Dist_12 = as.numeric(vegan::vegdist(cbind(PC1, PC2), method = "euclidean")),
    # Using vegan::vegdist() on all 4 PCs (full 4D space):
    PCA_Euclidean_Dist_all = as.numeric(vegan::vegdist(cbind(PC1, PC2, PC3, PC4), method = "euclidean")),
    .groups = "drop"
  )

# Gower distance for habitats
pair_habitat_diff <- avonet |>
  dplyr::select(Species2, Habitat, pair_id) |>
  dplyr::group_by(pair_id) |>
  dplyr::filter(dplyr::n() == 2) |>
  dplyr::summarise(
    sp1 = dplyr::first(Species2),
    sp2 = dplyr::last(Species2),
    hab_1 = dplyr::first(Habitat),
    hab_2 = dplyr::last(Habitat),
    hab_diff = as.integer(dplyr::first(Habitat) != dplyr::last(Habitat)),
    .groups = "drop"
  )

# 6. Compile the final dataframes ---------------------------------------------


list(
  route_data = route_data,
  stop_data = stop_data,
  range_metrics = range_metrics,
  route_data_indicies = route_data_indicies,
  stop_data_indicies = stop_data_indicies,
  route_data_environment = route_data_environment,
  stop_data_environment = stop_data_environment
)
