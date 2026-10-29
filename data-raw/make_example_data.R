# Regenerates the simulated example datasets in inst/extdata.
# Run from the package root with the package installed:
#   Rscript data-raw/make_example_data.R
library(sparcmetabolomics)
for (fmt in c("webidq", "generic")) {
  d <- file.path("inst", "extdata", paste0("example_", fmt))
  unlink(d, recursive = TRUE)
  simulate_dataset(d, format = fmt, seed = 2026)
}
