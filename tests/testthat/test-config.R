base_cfg <- function() {
  cfg <- default_config()
  cfg$input$data <- "x.xlsx"; cfg$input$sample_sheet <- "s.csv"
  cfg
}

test_that("the default configuration validates once input paths are given", {
  expect_error(validate_config(default_config()), "input.data")
  expect_silent(validate_config(base_cfg()))
})

test_that("invalid choices are rejected with the allowed values", {
  cfg <- base_cfg(); cfg$statistics$method <- "anova"
  expect_error(validate_config(cfg), "limma, paired_t, welch")
  cfg <- base_cfg(); cfg$preprocessing$imputation$method <- "zero"
  expect_error(validate_config(cfg), "halfmin")
  cfg <- base_cfg(); cfg$preprocessing$filter$detection_fraction <- 1.5
  expect_error(validate_config(cfg), "between 0 and 1")
})

test_that("paired methods need a pairing column, and pairing excludes blocking", {
  cfg <- base_cfg(); cfg$statistics$method <- "paired_t"
  expect_error(validate_config(cfg), "pair_column")
  cfg <- base_cfg(); cfg$design$pair_column <- "subject"; cfg$design$block <- "subject"
  expect_error(validate_config(cfg), "not both")
})

test_that("YAML overrides merge into defaults, and map options replace them", {
  d <- withr_tempdir()
  yaml::write_yaml(list(input = list(data = "a.xlsx", sample_sheet = "s.csv"),
                        statistics = list(log2fc_cutoff = 0.585),
                        classes = list(superclasses = list(Lipids = c("Ceramides")))),
                   file.path(d, "c.yml"))
  cfg <- read_config(file.path(d, "c.yml"))
  expect_equal(cfg$statistics$log2fc_cutoff, 0.585)
  expect_equal(cfg$statistics$adj_p_cutoff, 0.05)
  expect_equal(names(cfg$classes$superclasses), "Lipids")
  expect_equal(cfg$input$data, file.path(normalizePath(d), "a.xlsx"))
})

test_that("comparisons are parsed from specifications", {
  cp <- build_comparisons(c("Control", "A", "B"), list("B vs A", "A - Control"))
  expect_equal(cp$name, c("B_vs_A", "A_vs_Control"))
  expect_equal(nrow(build_comparisons(c("Control", "A", "B"), "pairwise")), 3)
  expect_error(build_comparisons(c("Control", "A"), list("Z vs A")), "unknown group")
})
