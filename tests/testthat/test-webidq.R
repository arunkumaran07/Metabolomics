skip_if_not_installed("openxlsx")
skip_if_not_installed("readxl")

sim_webidq <- function() {
  d <- withr_tempdir()
  simulate_dataset(d, format = "webidq")
  file.path(d, "webidq_export.xlsx")
}

test_that("the reader pairs value and status columns and separates indicators", {
  x <- read_webidq(sim_webidq())
  expect_equal(sum(x$features$measured), 118)
  expect_equal(sum(!x$features$measured), 6)
  expect_true(all(c("Total PC", "Gln/Glu") %in% x$features$feature[!x$features$measured]))
  expect_equal(x$features$class[x$features$feature == "TG 16:0_34:1"], "Triacylglycerols")
  expect_equal(dim(x$values), dim(x$status))
})

test_that("detection comes from status and non-detections are set missing", {
  x <- read_webidq(sim_webidq())
  meas <- x$features$measured
  st <- x$status[, meas]; v <- x$values[, meas]; dt <- x$detected[, meas]
  expect_true(all(is.na(v[st == "< LOD"])))
  expect_true(all(is.na(v[st == "No intercept"])))
  expect_false(any(dt[st == "< LOD"]))
  expect_true(all(dt[st == "< LLOQ"]))          # count_semi_as_detected = TRUE
  x2 <- read_webidq(sim_webidq(), opts = list(count_semi_as_detected = FALSE,
                                             blank_nondetect_values = FALSE))
  st2 <- x2$status[, meas]
  expect_false(any(x2$detected[, meas][st2 == "< LLOQ"]))
  expect_false(all(is.na(x2$values[, meas][st2 == "< LOD"])))
})

test_that("injection keys are unique although sample identification restarts per plate", {
  p <- sim_webidq()
  raw <- readxl::read_excel(p, sheet = "Conc", col_names = FALSE, col_types = "text",
                            .name_repair = "minimal")
  sid <- raw[[3]][-(1:14)]
  expect_true(anyDuplicated(sid) > 0)
  x <- read_webidq(p)
  expect_false(anyDuplicated(x$injections$key) > 0)
  expect_equal(sum(x$injections$label == "S01-N", na.rm = TRUE), 2)   # the bridge sample
})

test_that("irregular whitespace in a status header does not drop the metabolite", {
  p <- sim_webidq()
  wb <- openxlsx::loadWorkbook(p)
  m <- openxlsx::read.xlsx(wb, "Conc", colNames = FALSE, skipEmptyRows = FALSE,
                           skipEmptyCols = FALSE)
  j <- which(m[1, ] == "Ala Status")
  openxlsx::writeData(wb, "Conc", "Ala  Status", startCol = j, startRow = 1, colNames = FALSE)
  openxlsx::saveWorkbook(wb, p, overwrite = TRUE)
  x <- read_webidq(p)
  expect_true("Ala" %in% x$features$feature)
  expect_equal(sum(x$features$measured), 118)
})

test_that("a sheet without the Class marker is refused", {
  d <- withr_tempdir(); p <- file.path(d, "bad.xlsx")
  openxlsx::write.xlsx(data.frame(a = 1:3, b = 4:6), p, sheetName = "Conc")
  expect_error(read_webidq(p), "Class")
})

test_that("a sample template lists every study label once", {
  p <- sim_webidq()
  tmpl <- write_sample_template(p, file.path(dirname(p), "template.csv"))
  expect_equal(nrow(tmpl), 21)
  expect_equal(tmpl$injections[tmpl$sample_id == "S01-N"], 2)
  expect_true(all(c("group", "subject") %in% names(tmpl)))
})
