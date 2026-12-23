#' Example datasets shipped with the package
#'
#' Copies an example dataset to a writable folder and returns the path to its
#' configuration, ready for [run_pipeline()]. The data are **simulated** with
#' [simulate_dataset()]; no real samples are involved. Metabolite names and
#' chemical classes follow the Biocrates naming style so the class tests behave
#' as on real data.
#'
#' \describe{
#'   \item{`"webidq"`}{A workbook in the WebIDQ concentration-export layout:
#'     value and status columns per metabolite, class row, LOD and OP header
#'     rows, pooled QCs and blanks in two batches, a bridge sample injected in
#'     both batches, and a sample-identification column that restarts on
#'     every plate. 10 subjects, paired Normal/Tumour, one subject with a
#'     second tumour region.}
#'   \item{`"generic"`}{The same design as a plain CSV (one row per
#'     metabolite) with QCs and blanks flagged in the sample sheet.}
#' }
#' Both folders include `truth.csv`, listing every planted effect.
#'
#' @param name `"webidq"` or `"generic"`.
#' @param dir Folder to copy the example into (created if needed).
#' @return Path to the example's `config.yml`.
#' @export
#' @examples
#' cfg <- example_data("generic", tempfile("example"))
#' list.files(dirname(cfg))
#' \donttest{
#' res <- run_pipeline(cfg)
#' res$de$summary
#' }
example_data <- function(name = c("webidq", "generic"), dir = "example_project") {
  name <- match.arg(name)
  src <- system.file("extdata", paste0("example_", name), package = "metabolomicsflow")
  if (!nzchar(src)) stop("Example data not found; reinstall the package.", call. = FALSE)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ok <- file.copy(list.files(src, full.names = TRUE), dir, overwrite = TRUE)
  if (!all(ok)) stop("Could not copy the example into ", dir, call. = FALSE)
  file.path(dir, "config.yml")
}
