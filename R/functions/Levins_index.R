Levins <- function(data, matrix = NULL, community = FALSE, abundance = FALSE) {
  # Function for computation of standardized Levins’ diversity index (Belmaker et al. 2012).
  # A modification for species’ abundance, not only presence/absence data.
  # A modification for specialization of the whole assemblage, not only mean computed from present species. The specialization of the whole assemblage sums trait categories of all present species and takes their proportion.
  # Sum of trait categories should be the same for all species (e.g. 100 in case of percentage).
  # LH 26.02.2018
  # Input:
  # data = data file where rows = species and columns = categories of one (!) trait, rownames = names of species, values = proportion (e.g. in percentage).
  # matrix = community matrix where rows = assemblages and columns = species, values = presence/absence (1/0) or abundance. Matrix might be missing if you sought only specialization of species and not assemblages. Results for abundance matrix with abundance = FALSE are the same as for the presence/absence matrix.
  # community = compute the specialization of the whole assemblage (TRUE), or the mean of specialization of species present in the assemblage (FALSE)? Default is FALSE.
  # abundance = to weight specialization by abundance of species (TRUE), or use presence/absence (FALSE)? Default is FALSE.
  # Outputs:
  # SR = number of species in an assemblage (species richness).
  # Individuals = number of individuals in assemblages (only when abundance = TRUE).
  # Levins = Levins’ specialization index. Values range from 0 (generalists) to 1 (specialists).
  ##### Species
  # check of input data
  if(nrow(data[!complete.cases(data),]) > 0) stop('NAs present in the data file.') # NAs
  if(missing(matrix)) { # Species
    d.prop <- data.frame(matrix(ncol = ncol(data), nrow = nrow(data))) # proportion
    for (i in 1:nrow(d.prop)) {d.prop[i, ] <- data[i, ] / rowSums(data[i, , drop = FALSE])}
    d.sq <- d.prop^2 # square
    d.ba <- data.frame(Levins = matrix(nrow = nrow(d.sq))) # Levins
    for (i in 1:nrow(d.ba)) {d.ba[i, 1] <- 1 - (1 / sum(d.sq[i, ]) - 1) / (ncol(d.sq) - 1)}
    rownames(d.ba) <- rownames(data)
    invisible(d.ba)
  } # Species
  ##### Assemblages
  else { # else Species
    # check of input data
    if(nrow(data[!complete.cases(data),]) > 0) stop('NAs present in the data file.') # NAs
    if(nrow(matrix[!complete.cases(matrix),]) > 0) stop('NAs present in the community matrix.') # NAs
    if(nrow(data) != ncol(matrix)) stop('Number of rows in data file does not match number of columns in
the community matrix.')
    spp <- data.frame(data = rownames(data), matrix = colnames(matrix)) ; spp$F = spp[, 1] == spp[, 2] # species order
if (nrow(spp[spp[, 3] == F, ]) > 0) stop('Order of rownames in data file does not match the order of
colnames in the community matrix, or the names differ.')
    matrix.pa <- data.frame(ifelse(matrix == 0, yes = 0, no = 1)) # p/a matrix
    ### (1) Specialization as a mean of present species
    if(community == F) { # 1
      d.prop <- data.frame(matrix(ncol = ncol(data), nrow = nrow(data))) # proportion
      for (i in 1:nrow(d.prop)) {d.prop[i, ] <- data[i, ] / rowSums(data[i, ])}
      d.sq <- d.prop^2 # square
      d.ba <- data.frame(Levins = matrix(nrow = nrow(d.sq))) # Levins
      for (i in 1:nrow(d.ba)) {d.ba[i, 1] <- 1 - (1 / sum(d.sq[i, ]) - 1) / (ncol(d.sq) - 1)}
      pa.sp <- matrix.pa
      for(i in 1:ncol(pa.sp)) {pa.sp[, i] <- ifelse(pa.sp[, i] == 1, yes = d.ba[i, 1], no = NA)}
      # (1a) without abundance
      if (abundance == F) { # 1a
        loc.sp.pa <- data.frame(SR = rowSums(matrix.pa), Levins = rowMeans(pa.sp, na.rm = T)) #
        Levins
        invisible(loc.sp.pa)
      } # 1a
      # (1b) with abundance
      else { # 1b
        loc.sp.ab <- data.frame(SR = rowSums(matrix.pa), Individuals = rowSums(matrix), Levins = NA)
        # empty data frame
        for (i in 1:nrow(loc.sp.ab)) {loc.sp.ab[i, 3] <- weighted.mean(pa.sp[i, ], matrix[i, ], na.rm
                                                                       = T)} # Levins
        invisible(loc.sp.ab)
      } # 1b
    } # 1
    ### (2) Specialization of the whole assemblage
    else { # 2
      # (2a) without abundance
      if (abundance == F) { # 2a
        locs.pa <- lapply(1:nrow(matrix.pa), function(x) list()) # empty list
        for (i in 1:nrow(matrix.pa)) {
          locs.pa[[i]] <- data[colnames(matrix.pa[i, matrix.pa[i, ] == 1]), ]
          # for each assemblage take data of only the present species
          locs.pa[[i]] <- colSums(locs.pa[[i]])}
        # sum of categories of all species present in an assemblage
        loc <- data.frame(matrix(unlist(locs.pa), nrow = nrow(matrix.pa), byrow = T))
        colnames(loc) <- colnames(data) ; rownames(loc) <- rownames(matrix.pa)
        loc.prop <- loc # proporce
        for (i in 1:nrow(loc.prop)) {loc.prop[i, ] <- loc[i, ] / rowSums(loc[i, ])}
        loc.sq <- loc.prop^2 # square
        loc.com.pa <- data.frame(SR = rowSums(matrix.pa), Levins = NA) # empty data frame
        for (i in 1:nrow(loc.com.pa)) {loc.com.pa[i, 2] <- 1 - (1 / sum(loc.sq[i, ]) - 1) /
          (ncol(loc.sq) - 1)} # Levins
        invisible(loc.com.pa)
        4} # 2a
      # (2b) with abundance
      else { # 2b
        locs.ab <- lapply(1:nrow(matrix), function(x) list()) # list
        for (i in 1:nrow(matrix)) {
          locs.ab[[i]] <- data[colnames(matrix[i, matrix[i, ] > 0]), ] # for each assemblage take data of only the present species
          ab <- matrix[i, colnames(matrix[i, matrix[i, ] > 0])] # species abundance for each assemblage
          for (j in 1:nrow(locs.ab[[i]])) {locs.ab[[i]][j, ] <- locs.ab[[i]][j, ] * ab[, j]} # multiply kategories with abundance
          locs.ab[[i]] <- colSums(locs.ab[[i]]) # sum of all species in every category for each
          locality
        }
        loc <- data.frame(matrix(unlist(locs.ab), nrow = nrow(matrix), byrow = T))
        colnames(loc) <- colnames(data) ; rownames(loc) <- rownames(matrix)
        loc.prop <- loc # proportion
        for (i in 1:nrow(loc.prop)) {loc.prop[i, ] <- loc[i, ] / rowSums(loc[i, ])}
        loc.sq <- loc.prop^2 # square
        loc.com.ab <- data.frame(SR = rowSums(matrix.pa), Individuals = rowSums(matrix), Levins = NA)
        # prazdny data frame
        for (i in 1:nrow(loc.com.ab)) {loc.com.ab[i, 3] <- 1 - (1 / sum(loc.sq[i, ]) - 1) /
          (ncol(loc.sq) - 1)} # Levins
        invisible(loc.com.ab)
      } # 2b
    } # 2
  } # else Species
} # Levins
##### Examples:
# d <- data.frame(A1 = c(20,20,20,30, 90,100,90,90, 10,100,0,0), A2 = c(20,30,30,30, 10,0,10,5, 0,0,90,5),
#                 A3 = c(30,20,30,20, 0,0,0,5, 0,0,10,90), A4 = c(30,30,20,20, 0,0,0,0, 90,0,0,5), B1 = c(30,30,40,40,
#                                                                                                         60,10,30,30, 10,50,40,50), B2 = c(30,40,30,20, 10,50,10,20, 70,20,0,0), B3 = c(40,30,30,40, 30,40,60,50,
#                                                                                                                                                                                        20,30,60,50)) ; rownames(d) <- c('Sp01','Sp02','Sp03','Sp04', 'Sp05','Sp06','Sp07','Sp08',
#                                                                                                                                                                                                                         'Sp09','Sp10','Sp11','Sp12') # data
# rowSums(d[, 1:4]) ; rowSums(d[, 5:7])
# m <- data.frame(Sp01 = c(6,0,0), Sp02 = c(10,0,0), Sp03 = c(1,0,0), Sp04 = c(2,0,0), Sp05 = c(0,2,0), Sp06
#                 = c(0,4,0), Sp07 = c(0,12,0), Sp08 = c(0,3,0), Sp09 = c(0,0,1), Sp10 = c(0,0,5), Sp11 = c(0,0,10), Sp12 =
#                   c(0,0,15)) ; rownames(m) <- c('Loc1', 'Loc2', 'Loc3') # community matrix with number of individuals
# spp <- Levins(d[, 1:4]) # specialization of species
# comm <- data.frame(Levins(d[, 1:4], m)) # assemblage mean (original from Belmaker et al. 2012)
# Levins.abund <- Levins(d[, 1:4], m, abundance = T)[, 3] # assemblage mean with abundance
# Levins.community <- Levins(d[, 1:4], m, community = T)[, 2] # specialization of assemblages
# Levins.community.abund <- Levins(d[, 1:4], m, community = T, abundance = T)[, 3] # specialization of assemblages with abundance
# Levins.B <- Levins(d[, 5:7], m)[, 2] # trait B
