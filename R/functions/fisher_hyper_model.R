library(brms)

fisher_hyper_model <- function(stan_file = "stan/fisher_hyper.stan") {
  if (!file.exists(stan_file)) {
    stop("Stan file not found: ", stan_file, call. = FALSE)
  }

  raw_lines <- readLines(stan_file, warn = FALSE)
  stan_code <- paste(raw_lines, collapse = "\n")

  # Strip outer `functions { ... }` wrapper if present so brms::stanvar()
  # places it cleanly inside Stan's functions block
  stan_code <- sub("^\\s*functions\\s*\\{", "", stan_code)
  stan_code <- sub("\\}\\s*$", "", stan_code)

  fisher_stanvar <- brms::stanvar(
    scode = stan_code,
    block = "functions",
    name  = "fisher_hyper_lpmf"
  )

  fisher_family <- brms::custom_family(
    "fisher_hyper",
    dpars = "mu",
    links = "log",
    type  = "int",
    vars  = c("vint1[n]", "vint2[n]", "vint3[n]")
  )

  list(
    stanvar = fisher_stanvar,
    family  = fisher_family
  )
}
