# Parse both installed models during ordinary package checks so that Stan
# syntax errors are caught even when the long-running examples are skipped.
for (model in c("BSET_no_X.stan", "BSET_X.stan")) {
  model_file <- system.file("stan", model, package = "BSET", mustWork = TRUE)
  parsed <- rstan::stanc(file = model_file)
  stopifnot(isTRUE(parsed$status))
}
