skip_if_not_installed("openxlsx")
skip_if_not_installed("readxl")

sim_cfg <- function(format = "webidq") {
  d <- withr_tempdir()
  cfg <- read_config(simulate_dataset(d, format = format))
  list(cfg = cfg, dir = d, ss = file.path(d, "samples.csv"))
}
edit_sheet <- function(path, f) {
  ss <- utils::read.csv(path, colClasses = "character")
  utils::write.csv(f(ss), path, row.names = FALSE)
}

test_that("merged export classes are split by name prefix", {
  expect_equal(refine_classes(c("LPC 16:0", "PC aa C34:1", "Hex2Cer d18:1/16:0", "SPBP 18:1"),
                              c("Phosphatidylcholines", "Phosphatidylcholines",
                                "Glycosylceramides", "Sphingoid Bases")),
               c("Lysophosphatidylcholines", "Phosphatidylcholines", "Dihexosylceramides",
                 "Sphingoid Base Phosphates"))
  s <- sim_cfg()
  x <- suppressMessages(read_webidq(s$cfg$input$data))
  lpc <- startsWith(x$features$feature, "LPC ")
  expect_true(all(x$features$class[lpc] == "Lysophosphatidylcholines"))
  expect_true(all(x$features$class_export[lpc] == "Phosphatidylcholines"))
  x2 <- suppressMessages(read_webidq(s$cfg$input$data, opts = list(split_merged_classes = FALSE)))
  expect_true(all(x2$features$class[lpc] == "Phosphatidylcholines"))
})

test_that("a group confounded with batch is refused, not silently unadjusted", {
  s <- sim_cfg("generic")
  edit_sheet(s$ss, function(ss) { ss$batch[ss$group != ""] <- ss$group[ss$group != ""]; ss })
  s$cfg$design$pair_column <- NULL; s$cfg$detection$test <- "fisher"
  expect_error(run_pipeline(s$cfg, verbose = FALSE), "No comparison could be tested")
  s$cfg$design$adjust_batch <- FALSE
  r <- run_pipeline(s$cfg, verbose = FALSE)
  expect_match(r$de$summary$design, "~ group")
})

test_that("constant covariates are dropped, and names with spaces work", {
  s <- sim_cfg()
  edit_sheet(s$ss, function(ss) { ss$site <- "A"; ss[["Age at dx"]] <- seq_len(nrow(ss)); ss })
  s$cfg$design$covariates <- list("site", "Age at dx")
  r <- run_pipeline(s$cfg, verbose = FALSE)
  expect_true(any(grepl("dropped.*site", get_run_log())))
  s$cfg$design$pair_column <- NULL; s$cfg$detection$test <- "fisher"
  r2 <- run_pipeline(s$cfg, verbose = FALSE)
  expect_match(r2$de$summary$design, "Age at dx")
})

test_that("blocking on the sample-ID column works for kept replicate injections", {
  s <- sim_cfg()
  s$cfg$design$pair_column <- NULL; s$cfg$design$block <- "sample_id"
  s$cfg$detection$test <- "fisher"
  r <- run_pipeline(s$cfg, verbose = FALSE)
  expect_equal(sum(r$se$block == "S01-N"), 2)
})

test_that("group labels with path characters still produce output files", {
  s <- sim_cfg()
  edit_sheet(s$ss, function(ss) { ss$group[ss$group == "Tumour"] <- "Lesion/Core"; ss })
  r <- run_pipeline(s$cfg, verbose = FALSE)
  f <- list.files(s$cfg$output$dir)
  expect_true("DE_Lesion_Core_vs_Normal.csv" %in% f)
  expect_true("results.rds" %in% f)
})

test_that("log2 generic input is back-transformed before detection", {
  s <- sim_cfg("generic")
  p <- s$cfg$input$data
  tab <- utils::read.csv(p, check.names = FALSE)
  num <- vapply(tab, is.numeric, logical(1))
  tab[num] <- log2(tab[num])
  utils::write.csv(tab, p, row.names = FALSE, na = "")
  s$cfg$input$is_log2 <- TRUE
  x <- read_generic_table(p, "columns", "feature", "class", is_log2 = TRUE)
  low <- is.finite(x$values) & x$values < 1
  expect_true(any(low))
  expect_true(all(x$detected[low]))
  r <- run_pipeline(s$cfg, verbose = FALSE)
  expect_gt(recovery(r$de$tables[[1]], file.path(s$dir, "truth.csv"))[["power"]], 0.9)
})

test_that("paired counts include only the subjects that entered the model", {
  s <- sim_cfg("generic")
  edit_sheet(s$ss, function(ss) { ss$subject[ss$sample_id == "S04-N"] <- "S99"; ss })
  r <- run_pipeline(s$cfg, verbose = FALSE)
  expect_equal(r$de$summary$n_denominator, 9)
  expect_equal(max(r$de$tables[[1]]$n_Normal), 9)
})

test_that("sample IDs that look numeric are kept as written", {
  d <- withr_tempdir(); p <- file.path(d, "s.csv")
  writeLines(c("sample_id,group,age", "007,A,41", "1.10,B,52"), p)
  ss <- read_sample_sheet(p, "sample_id")
  expect_equal(ss$sample_id, c("007", "1.10"))
  expect_true(is.numeric(ss$age))
})
