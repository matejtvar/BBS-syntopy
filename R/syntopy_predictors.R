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
# year <- 2019

dat_year <- dat |>
  dplyr::filter(Year == year) |>
  sf::st_as_sf(crs = 4326)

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
# Filter out pairs with no routes sampled (N == 0) for modeling
route_data <- route_counts |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_")) |>
  dplyr::left_join(sympatric_pairs, by = join_by(sp1, sp2, pair_id)) |>
  dplyr::select(sp1, sp2, N, m1, m2, k, pair_id) |>
  dplyr::filter(N > 0)
# Note: for 2019 and 2017 there is just 1 pair with N=0, while for 2018 there are 2 pairs


####  Indicies ----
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
# Filter only routes occupied by both sister species + add pair_id
stop_data <- stop_counts |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_")) |>
  dplyr::filter(m1 > 0 & m2 > 0)

####  Indicies ----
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

# Calculate range symmetry
range_metrics <- sympatric_pairs |>
  dplyr::mutate(
    symmetry = map2_dbl(sp1, sp2, \(sp1, sp2) {
      calculate_symmetry(
        sp1 = sp1, sp2 = sp2,
        range_list = ranges, season_filter = c("breeding", "resident"))
    })
  )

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
data_environment_yr <- data_environment |>
  dplyr::select(RTENO, Year, NDVI_loc, NDVI_reg, canopy_height) |>
  dplyr::filter(Year == year)

# Mean for each pair for routes in sympatry taken from results
route_data_environment <- results$wide |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_"))
# Mean for each route
stop_data_environment <- stop_counts |>
  dplyr::left_join(data_environment_yr, by = c("RTENO")) |>
  dplyr::filter(m1 > 0 & m2 > 0)

####  Habitat selection ----
# NDVI difference

# Canopy difference

# Habitat difference
pair_traits <- avonet |>
  dplyr::select(pair_id, role, Species2, Habitat, Mass)

invalid_roles <- pair_traits |>
  dplyr::count(pair_id, role, name = "n") |>
  tidyr::complete(
    pair_id,
    role = c("sp1", "sp2"),
    fill = list(n = 0)
  ) |>
  dplyr::filter(n != 1)

if (nrow(invalid_roles) > 0) {
  stop("Each pair must have exactly one avonet row for role sp1 and sp2")
}

pair_traits_wide <- pair_traits |>
  tidyr::pivot_wider(
    names_from = role,
    values_from = c(Species2, Habitat, Mass),
    names_glue = "{.value}_{role}"
  )

pair_habitat_diff <- pair_traits_wide |>
  dplyr::transmute(
    pair_id,
    sp1 = Species2_sp1,
    sp2 = Species2_sp2,
    hab_1 = Habitat_sp1,
    hab_2 = Habitat_sp2,
    hab_diff = as.integer(Habitat_sp1 != Habitat_sp2)
  )

# 5. Traits and niche similarity --------------------------------

# Calculate Gower distance for traits from Avoniche
avoniche_names <- avoniche$Species2

#### Diet ----
dietary_categories <- avoniche |>
  dplyr::select(-Family2, -Inferred, -MainDiet, -MainNiche) |>
  dplyr::select(Species2, Pa, Pt, Ne, Se, Fr, In, Ap, Vt, Ca) |>
  tibble::column_to_rownames(var = "Species2")

if (anyDuplicated(rownames(dietary_categories))) {
  stop("Dietary trait data has duplicate species names")
}

diet_matrix <- as.matrix(FD::gowdis(dietary_categories))

# Extract pairwise distance for each sister pair in diet (rowwise)
diet_diff <- route_data |>
  dplyr::rowwise() |>
  dplyr::mutate(
    gd_diet = dplyr::case_when(
      !(sp1 %in% rownames(diet_matrix)) | !(sp2 %in% colnames(diet_matrix)) ~ NA_real_,
      sp1 == sp2 ~ 0,
      TRUE ~ diet_matrix[sp1, sp2]
    )
  ) |>
  dplyr::ungroup()

#### Foraging strategy ----
foraging_strategy <- avoniche |>
  dplyr::select(
    -Family2, -Inferred, -MainDiet, -MainNiche,
    -Pa, -Pt, -Ne, -Se, -Fr, -In, -Ap, -Vt, -Ca,
    -pair_id, -role
  ) |>
  tibble::column_to_rownames(var = "Species2")

if (anyDuplicated(rownames(foraging_strategy))) {
  stop("Foraging strategy data has duplicate species names")
}

fs_matrix <- as.matrix(FD::gowdis(foraging_strategy))

# Extract pairwise distance for each sister pair in diet (rowwise)
pair_niche_diff <- diet_diff |>
  dplyr::rowwise() |>
  dplyr::mutate(
    gd_forag_strat = dplyr::case_when(
      !(sp1 %in% rownames(fs_matrix)) | !(sp2 %in% colnames(fs_matrix)) ~ NA_real_,
      sp1 == sp2 ~ 0,
      TRUE ~ fs_matrix[sp1, sp2]
    )
  ) |>
  dplyr::ungroup()

### Specialization indicies ----
# Standardized Levins specialization (0 = generalist, 1 = specialist)
# Pairwise Pianka’s niche overlap (Pianka 1973)

# Extract a named numeric vector of species specialization scores
levins_vec <- function(trait_data) {
  df <- Levins(trait_data)
  stats::setNames(as.numeric(df$Levins), rownames(df))
}

s_diet  <- levins_vec(dietary_categories)
s_forag <- levins_vec(foraging_strategy)

pair_niche_diff <- pair_niche_diff |>
  dplyr::mutate(
    diet_spec_1    = unname(s_diet[sp1]),
    diet_spec_2    = unname(s_diet[sp2]),
    diet_spec_mean = dplyr::if_else(
      sp1 == sp2,
      diet_spec_1,
      (diet_spec_1 + diet_spec_2) / 2
    ),

    forag_spec_1    = unname(s_forag[sp1]),
    forag_spec_2    = unname(s_forag[sp2]),
    forag_spec_mean = dplyr::if_else(
      sp1 == sp2,
      forag_spec_1,
      (forag_spec_1 + forag_spec_2) / 2
    ),

    pianka_diet  = Pianka(sp1, sp2, dietary_categories),
    pianka_forag = Pianka(sp1, sp2, foraging_strategy)
  ) |>
  dplyr::select(-diet_spec_1, -diet_spec_2, -forag_spec_1, -forag_spec_2)

### Body mass ----
#  difference in logs of mass
pair_mass_diff <- pair_traits_wide |>
  dplyr::transmute(
    pair_id,
    sp1 = Species2_sp1,
    sp2 = Species2_sp2,
    mass_1 = Mass_sp1,
    mass_2 = Mass_sp2,
    mass_diff = abs(log10(Mass_sp1) - log10(Mass_sp2))
  )

### PCA of beak differences ----
beak_morph <- c("Beak.Width", "Beak.Length_Culmen", "Beak.Length_Nares", "Beak.Depth")

traits_df <- avonet |>
  dplyr::select(Species2, all_of(beak_morph), pair_id, role)

res.pca <- stats::prcomp(log10(traits_df[, beak_morph]))
print(res.pca)
summary(res.pca)

pair_pca_diff <- cbind(traits_df[, c("pair_id", "Species2")], res.pca$x[, 1:4]) |>
  dplyr::group_by(pair_id) |>
  dplyr::summarise(
    sp1 = dplyr::first(Species2),
    sp2 = dplyr::last(Species2),
    beak.PC1_diff = abs(diff(PC1)),
    beak.PC2_diff = abs(diff(PC2)),
    beak.PC3_diff = abs(diff(PC3)),
    beak.PC4_diff = abs(diff(PC4)),
    # Using stats::dist() on PC1–PC2 (2D space):
    beak.PCA_dist_1.2 = as.numeric(vegan::vegdist(cbind(PC1, PC2), method = "euclidean")),
    # Using vegan::vegdist() on all 4 PCs (full 4D space):
    beak.PCA_dist = as.numeric(vegan::vegdist(cbind(PC1, PC2, PC3, PC4), method = "euclidean")),
    .groups = "drop"
  )

# Compile the final dataframes -------------------------
age.range.pred <- range_metrics |>
  dplyr::rename(cen_dist = centroid_dist_km) |>
  dplyr::rename(pair_age = age_myr) |>
  dplyr::mutate(pair_id = paste(sp1, sp2, sep = "_")) |>
  dplyr::select(pair_id, sympatry, symmetry, cen_dist, pair_age)

res.partition.pred <- pair_niche_diff |>
  dplyr::rename(diet = gd_diet,
                forag_strat = gd_forag_strat) |>
  dplyr::left_join(pair_mass_diff |>
         dplyr::select(-sp1,-sp2, -mass_1, -mass_2), by = "pair_id") |>
  dplyr::left_join(pair_pca_diff |>
         dplyr::select(-sp1, -sp2), by = "pair_id" ) |>
  dplyr::select(-N, -m1, -m2, -k, -sp1, -sp2)

#habitat.pref.pred <-


write.csv(age.range.pred, "output/predictors/AgeRange.csv")
write.csv(res.partition.pred, "output/predictors/ResourcePartition.csv")
write.csv(route_data, "output/predictors/RouteData.csv")
write.csv(stop_data, "output/predictors/StopData.csv")



list(
  route_data = route_data,
  stop_data = stop_data,
  age.range.pred = age.range.pred,
  res.partition.pred = res.partition.pred,
  route_data_indicies = route_data_indicies,
  stop_data_indicies = stop_data_indicies,
  route_data_environment = route_data_environment,
  stop_data_environment = stop_data_environment
)
