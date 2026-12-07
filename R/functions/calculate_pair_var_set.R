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
      id_cols     = c(sp1, sp2),
      names_from  = variable_name,
      values_from = mean_val
    )

  list(long = long_res, wide = wide_means)
}
