Pianka <- function(data, matrix) {
  # Function for computation of Pianka’s niche overlap (Pianka 1973) for assemblages.
  # Computed as a mean niche overlap of species present in an assemblage.
  # Takes into account the abundance of species.
  # Inputs same as in the Levins’ function.
  # LH 19.03.2018
  res <- matrix(nrow = nrow(matrix))
  for (i in 1:nrow(matrix)){
    loc <- matrix[i, ] # one community
    loc <- t(loc[, loc > 0]) # species and their abundances in one community transponed into a column
    dat <- data[rownames(loc), ]
    dat <- dat/rowSums(dat) # proportions
    pairwise <- cbind(t(combn(nrow(dat), 2)), 0, 0) # all combinations of species + 2 empty columns for abundances and Pianka pairs
    for(j in 1:nrow(pairwise)) pairwise[j, 3] <- loc[pairwise[j, 1], ] * loc[pairwise[j, 2], ]
    for (k in 1:nrow(pairwise)) pairwise[k, 4] <- sum(dat[pairwise[k, 1], ] * dat[pairwise[k, 2],
    ])/sqrt(sum(dat[pairwise[k, 1], ]^2) * sum(dat[pairwise[k, 2], ]^2))
    res[i] <- weighted.mean(pairwise[, 4], pairwise[, 3])
  }
  invisible(res)
}
##### Examples:
overlap <- Pianka(d, m)
