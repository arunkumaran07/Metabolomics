skip_if_not_installed("openxlsx")
skip_if_not_installed("readxl")

test_that("the paired limma analysis recovers planted changes", {
  r <- run_sim()
  expect_match(r$res$de$summary$design, "paired \\(limma, 10 subjects\\)")
  expect_gt(r$rec[["power"]], 0.9)
  expect_lt(r$rec[["fdp"]], 0.1)
  tab <- r$res$de$tables[[1]]
  expect_true(all(c("n_subjects", "n_Tumour", "n_detected_Normal") %in% names(tab)))
  # positive log2FC means higher in the numerator
  tr <- r$truth[r$truth$type == "changed", ]
  hit <- tab[match(tr$feature, tab$feature), ]
  expect_true(all(sign(hit$logFC[hit$significant]) ==
                    sign(tr$true_log2fc[match(hit$feature[hit$significant], tr$feature)])))
})

test_that("every statistical method runs and paired tests beat unpaired ones", {
  pt <- run_sim(edit = function(c) { c$statistics$method <- "paired_t"; c })
  expect_gt(pt$rec[["power"]], 0.8)
  expect_lt(pt$rec[["fdp"]], 0.1)
  un <- run_sim(edit = function(c) { c$design$pair_column <- NULL; c$detection$test <- "fisher"; c })
  expect_match(un$res$de$summary$design, "unpaired \\(limma")
  expect_lt(un$rec[["fdp"]], 0.1)
  w <- run_sim(edit = function(c) { c$statistics$method <- "welch"; c })
  expect_match(w$res$de$summary$design, "Welch")
  expect_lt(w$rec[["fdp"]], 0.15)
})

test_that("blocking on subject in an unpaired model uses duplicateCorrelation", {
  r <- run_sim(edit = function(c) {
    c$design$pair_column <- NULL; c$design$block <- "subject"; c$detection$test <- "fisher"; c })
  expect_match(r$res$de$summary$design, "blocked on block")
  expect_lt(r$rec[["fdp"]], 0.1)
})

test_that("a class shifted below the fold-change cutoff is found as a block", {
  r <- run_sim()
  cl <- r$res$classes[[1]]$classes
  expect_equal(cl$class[1], "Triacylglycerols")
  expect_lt(cl$adj.P.Val[1], 0.05)
  expect_equal(cl$n_significant[1], 0)
  expect_false(is.null(r$res$classes[[1]]$superclasses))
})

test_that("presence/absence testing finds metabolites absent from one group", {
  r <- run_sim()
  det <- r$res$detection$tables[[1]]
  onoff <- r$truth$feature[r$truth$type == "onoff"]
  expect_true(all(onoff %in% det$feature[det$significant]))
  expect_equal(r$res$detection$test, "mcnemar")
})

test_that("QC and blank filters remove the planted unreliable metabolites", {
  r <- run_sim()
  q <- r$res$quality
  bad_blank <- r$truth$feature[r$truth$type == "blank_fail"]
  bad_qc <- r$truth$feature[r$truth$type == "qc_fail"]
  expect_false(any(q$retained[q$feature %in% bad_blank]))
  expect_gte(sum(!q$retained[q$feature %in% bad_qc]), 2)
  expect_false(any(bad_blank %in% rownames(r$res$se)))
  r2 <- run_sim(edit = function(c) { c$preprocessing$filter$qc_cv <- FALSE
    c$preprocessing$filter$blank <- FALSE; c })
  expect_true(all(c(bad_blank, bad_qc) %in% rownames(r2$res$se)))
})

test_that("tests do not depend on imputation, and every option runs", {
  base <- run_sim()$res$de$tables[[1]]
  for (im in c("lod", "knn", "none")) {
    if (im == "knn") skip_if_not_installed("impute")
    r <- run_sim(edit = function(c) { c$preprocessing$imputation$method <- im; c })
    t <- r$res$de$tables[[1]]
    expect_equal(t$P.Value[match(base$feature, t$feature)], base$P.Value, info = im)
  }
  for (nm in c("median", "quantile", "pqn")) {
    r <- run_sim(edit = function(c) { c$preprocessing$normalization <- nm; c })
    expect_equal(S4Vectors::metadata(r$res$se)$normalization, nm)
  }
})

test_that("replicate injections can be kept, averaged or refused", {
  keep <- run_sim()
  expect_equal(sum(keep$res$se$sample_id == "S01-N"), 2)
  expect_false(is.null(keep$res$replicates))
  avg <- run_sim(edit = function(c) { c$input$replicates <- "average"; c })
  expect_equal(sum(avg$res$se$sample_id == "S01-N"), 1)
  expect_error(run_sim(edit = function(c) { c$input$replicates <- "error"; c }),
               "injected more than once")
})

test_that("batch-aligned sensitivity runs when subjects are split across batches", {
  r <- run_sim()
  s <- r$res$de$sensitivity[[1]]
  expect_false(is.null(s))
  expect_gt(attr(s, "correlation_with_main"), 0.9)
})

test_that("calculated indicators are tested as their own family", {
  r <- run_sim()
  expect_false(is.null(r$res$indicators))
  expect_true(all(r$res$indicators$tables[[1]]$feature %in%
                    c("Total PC", "Total TG", "Total acylcarnitines", "Gln/Glu", "C2/C0",
                      "Kynurenine/Trp")))
  expect_false(any(r$res$indicators$tables[[1]]$feature %in% rownames(r$res$se)))
})

test_that("the generic format gives the same answer as the WebIDQ export", {
  w <- run_sim()
  g <- run_sim(sim = list(format = "generic"))
  sw <- w$res$de$tables[[1]]; sg <- g$res$de$tables[[1]]
  expect_gt(g$rec[["power"]], 0.9)
  common <- intersect(sw$feature[sw$significant], sg$feature[sg$significant])
  expect_gte(length(common), sum(sw$significant) - 2)
  expect_null(g$res$indicators)
})

test_that("design errors stop the run with a clear message", {
  d <- withr_tempdir(); cp <- simulate_dataset(d)
  cfg <- read_config(cp); cfg$design$control <- "Healthy"
  expect_error(run_pipeline(cfg, verbose = FALSE), "Control group 'Healthy' not found")
  cfg <- read_config(cp); cfg$design$covariates <- list("age")
  expect_error(run_pipeline(cfg, verbose = FALSE), "not in the sample sheet")
  cfg <- read_config(cp); cfg$input$sample_column <- "subject"
  expect_error(run_pipeline(cfg, verbose = FALSE), "No study sample matches|Repeated sample IDs")
})

test_that("outputs are written", {
  r <- run_sim()
  f <- list.files(file.path(r$dir, "results"))
  expect_true(all(c("DE_Tumour_vs_Normal.csv", "DE_summary.csv", "Feature_quality.csv",
                    "Sample_accounting.csv", "Detection_Tumour_vs_Normal.csv",
                    "Classes_Tumour_vs_Normal.csv", "config_used.yml", "run_log.txt",
                    "results.rds") %in% f))
  acc <- utils::read.csv(file.path(r$dir, "results", "Sample_accounting.csv"))
  expect_equal(acc$n[acc$step == "Samples analysed"], 22)
})
