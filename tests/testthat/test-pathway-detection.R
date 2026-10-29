fake_sets <- function() {
  list(sets = list(path1 = paste0("C", 1:10), path2 = paste0("C", 11:30),
                   path3 = paste0("C", c(1, 31:40))),
       names = c(path1 = "Pathway one", path2 = "Pathway two", path3 = "Pathway three"))
}

test_that("KEGG over-representation finds an enriched set against the measured background", {
  bg <- paste0("C", 1:40)
  r <- kegg_ora(hits = paste0("C", 1:6), background = bg, sets = fake_sets())
  expect_equal(r$kegg_id[1], "path1")
  expect_equal(r$hits[1], 6)
  expect_equal(r$P.Value[1], stats::phyper(5, 10, 30, 6, lower.tail = FALSE))
  expect_equal(r$background[1], 40)
  expect_null(kegg_ora(hits = c("C1", "C2"), background = bg, sets = fake_sets()))
})

test_that("run_pathway uses a kegg annotation column and cached definitions offline", {
  skip_if_not_installed("openxlsx")
  d <- withr_tempdir(); cp <- simulate_dataset(d)
  truth <- utils::read.csv(file.path(d, "truth.csv"))
  polar <- truth$feature[!truth$class %in% default_lipid_classes()]
  ids <- paste0("C9", sprintf("%04d", seq_along(polar)))
  utils::write.csv(data.frame(feature = polar, kegg = ids),
                   file.path(d, "annotation.csv"), row.names = FALSE)
  changed <- ids[polar %in% truth$feature[truth$type == "changed"]]
  sets <- list(sets = list(hsa_test = changed, hsa_other = setdiff(ids, changed)[1:10]),
               names = c(hsa_test = "Planted pathway", hsa_other = "Other pathway"))
  saveRDS(sets, file.path(d, "kegg_pathways_hsa.rds"))
  cfg <- read_config(cp)
  cfg$input$feature_annotation <- file.path(d, "annotation.csv")
  cfg$pathway$enabled <- TRUE; cfg$pathway$id_mapping <- "none"; cfg$pathway$cache_dir <- d
  res <- run_pipeline(cfg, verbose = FALSE)
  pw <- res$pathway$results[[1]]
  expect_equal(pw$kegg_id[1], "hsa_test")
  expect_lt(pw$adj.P.Val[1], 0.05)
  expect_false(any(grepl("^TG |^PC ", unlist(strsplit(pw$hit_compounds, ";")))))
})

test_that("Fisher detection testing works for unpaired designs", {
  se <- SummarizedExperiment::SummarizedExperiment(
    assays = list(detected = rbind(a = c(rep(TRUE, 8), rep(FALSE, 8)),
                                   b = rep(TRUE, 16), c = rep(c(TRUE, FALSE), 8))),
    colData = S4Vectors::DataFrame(group = factor(rep(c("X", "Y"), each = 8))))
  r <- run_detection(se, build_comparisons(c("X", "Y")), test = "fisher")
  t <- r$tables[[1]]
  expect_true(is.na(t$P.Value[t$feature == "b"]))     # detected everywhere: uninformative
  expect_equal(t$P.Value[t$feature == "a"],
               stats::fisher.test(matrix(c(0, 8, 8, 0), 2))$p.value)
  expect_equal(t$direction[t$feature == "a"], "More often in X")
})

test_that("class shifts are tested against all other metabolites", {
  tab <- data.frame(feature = paste0("m", 1:30),
                    class = rep(c("A", "B", "C"), each = 10),
                    logFC = c(rep(1, 10), stats::rnorm(20, 0, 0.1)),
                    P.Value = 0.5, significant = FALSE)
  r <- run_class_shift(tab, min_size = 5, superclasses = list(Super = c("A", "B")))
  expect_equal(r$classes$class[1], "A")
  expect_equal(r$classes$median_logFC[1], 1)
  expect_null(r$superclasses)    # only one super-class qualifies
})
