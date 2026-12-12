# Pairwise Pianka overlap between sp1 and sp2
Pianka <- function(sp1, sp2, trait_mat) {
  normalize_rows <- function(mat) {
    m <- as.matrix(mat)
    rs <- rowSums(m, na.rm = TRUE)
    keep <- !is.na(rs) & rs > 0
    sweep(m[keep, , drop = FALSE], 1, rs[keep], "/")
  }
  p <- normalize_rows(trait_mat)
  sp_names <- rownames(p)

  vapply(seq_along(sp1), function(i) {
    a <- sp1[i]
    b <- sp2[i]
    if (!(a %in% sp_names) || !(b %in% sp_names)) return(NA_real_)
    va <- p[a, ]
    vb <- p[b, ]
    denom <- sqrt(sum(va^2) * sum(vb^2))
    if (denom == 0) return(NA_real_)
    sum(va * vb) / denom
  }, numeric(1))
}
