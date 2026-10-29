withr_tempdir <- function() {
  d <- tempfile("sm_test")
  dir.create(d)
  d
}

# Fraction of planted changes recovered and false discovery proportion
recovery <- function(tab, truth_path) {
  truth <- utils::read.csv(truth_path)
  tp <- truth$feature[truth$type == "changed"]
  sig <- tab$feature[tab$significant]
  c(power = mean(tp %in% sig), fdp = if (length(sig)) mean(!sig %in% tp) else 0)
}

run_sim <- function(edit = identity, sim = list()) {
  d <- withr_tempdir()
  cp <- do.call(simulate_dataset, c(list(dir = d), sim))
  cfg <- edit(read_config(cp))
  res <- run_pipeline(cfg, verbose = FALSE)
  list(res = res, rec = recovery(res$de$tables[[1]], file.path(d, "truth.csv")), dir = d,
       truth = utils::read.csv(file.path(d, "truth.csv")))
}
