#' Run the full analysis
#'
#' Reads the data, estimates feature quality from QCs and blanks, tests
#' presence/absence, filters, normalises, tests every configured comparison,
#' runs chemical-class block-shift tests, tests WebIDQ calculated indicators as
#' a separate family, runs KEGG pathway over-representation (if enabled and
#' reachable) and AI interpretation (if enabled and an API key is set), then
#' writes everything to `output$dir`.
#'
#' Outputs: `Sample_accounting.csv`, `Feature_quality.csv`,
#' `Replicate_agreement.csv`, `DE_<comparison>.csv`, `DE_summary.csv`,
#' `DE_<comparison>_batch_aligned.csv`, `Detection_<comparison>.csv`,
#' `Detection_summary.csv`, `Classes_<comparison>.csv`,
#' `Superclasses_<comparison>.csv`, `Indicators_<comparison>.csv`,
#' `Pathway_KEGG_<comparison>.csv`, `Compound_mapping.csv`, `PCA.png`,
#' `Volcano_<comparison>.png`, `Classes_<comparison>.png`,
#' `AI_interpretation.md`, `config_used.yml`, `run_log.txt`,
#' `session_info.txt` and `results.rds`. Files are written only when the step
#' produced something.
#'
#' @param config Path to a YAML file, or a configuration list.
#' @param verbose Print progress messages.
#' @return A list with `se`, `quality`, `de`, `detection`, `classes`,
#'   `indicators`, `pathway`, `ai` and `config`, invisibly.
#' @export
#' @examples
#' \donttest{
#' cfg_path <- simulate_dataset(tempfile("demo"), format = "generic")
#' res <- run_pipeline(cfg_path)
#' res$de$summary
#' }
run_pipeline <- function(config, verbose = TRUE) {
  .pkg_state$verbose <- verbose
  log_reset()
  cfg <- if (is.character(config)) read_config(config) else validate_config(config)
  out <- cfg$output$dir
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  if (file.access(out, 2) != 0) stop("Output folder is not writable: ", out, call. = FALSE)
  # comparison names come from group labels, which may hold characters not
  # allowed in file names
  fn <- function(x) gsub("[^A-Za-z0-9._-]+", "_", x)
  wcsv <- function(x, name) if (!is.null(x) && NROW(x))
    utils::write.csv(x, file.path(out, fn(name)), row.names = FALSE)
  log_msg("sparcmetabolomics ", utils::packageVersion("sparcmetabolomics"), " | ",
          cfg$study$title)

  se0 <- build_dataset(cfg)
  wcsv(S4Vectors::metadata(se0)$accounting, "Sample_accounting.csv")
  quality <- qc_feature_quality(se0, cfg$quality$qc_min_injections)
  nd <- sum(abs(quality$drift_rho) > cfg$quality$drift_rho_flag, na.rm = TRUE)
  if (nd) log_msg(nd, " metabolite(s) correlate with injection order (|rho| > ",
                  cfg$quality$drift_rho_flag, "); drift is reported, not corrected.")
  reps <- replicate_agreement(se0, cfg$quality$replicate_min_shared)
  wcsv(reps, "Replicate_agreement.csv")

  d <- cfg$design; st <- cfg$statistics
  comps <- build_comparisons(levels(se0$group), d$comparisons, levels(se0$group)[1])
  log_msg("Comparisons: ", paste(comps$name, collapse = ", "))
  pair <- if (!is.null(d$pair_column)) "pair" else NULL
  block <- if (!is.null(d$block)) "block" else NULL

  detection <- NULL
  if (isTRUE(cfg$detection$enabled)) {
    detection <- run_detection(se0, comps, cfg$detection$test, pair, st$p_adjust, st$adj_p_cutoff,
                               st$min_pairs)
    for (nm in names(detection$tables)) wcsv(detection$tables[[nm]], paste0("Detection_", nm, ".csv"))
    wcsv(detection$summary, "Detection_summary.csv")
  }

  fl <- cfg$preprocessing$filter
  f <- pp_filter(se0, quality, fl$detection_fraction, fl$qc_cv, fl$max_qc_cv, fl$blank,
                 fl$min_blank_ratio)
  wcsv(f$table, "Feature_quality.csv")
  se <- pp_normalize(f$se, cfg$preprocessing$normalization)
  im <- cfg$preprocessing$imputation
  se <- pp_impute(se, im$method, im$knn_k)

  de_args <- list(method = st$method, pair = pair, block = block,
                  covariates = setdiff(unlist(d$covariates), "batch"),
                  adjust_batch = d$adjust_batch, min_valid_per_group = st$min_valid_per_group,
                  min_pairs = st$min_pairs, p_adjust = st$p_adjust,
                  adj_p_cutoff = st$adj_p_cutoff, log2fc_cutoff = st$log2fc_cutoff,
                  trend = st$limma_trend, robust = st$limma_robust,
                  use_imputed = im$use_for_de,
                  batch_aligned_sensitivity = st$batch_aligned_sensitivity)
  de <- do.call(run_de, c(list(se = se, comparisons = comps), de_args))
  for (nm in names(de$tables)) wcsv(de$tables[[nm]], paste0("DE_", nm, ".csv"))
  wcsv(de$summary, "DE_summary.csv")
  for (nm in names(de$sensitivity))
    wcsv(de$sensitivity[[nm]], paste0("DE_", nm, "_batch_aligned.csv"))

  classes <- NULL
  if (isTRUE(cfg$classes$enabled)) {
    classes <- lapply(de$tables, run_class_shift, min_size = cfg$classes$min_size,
                      superclasses = cfg$classes$superclasses, p_adjust = st$p_adjust)
    for (nm in names(classes)) {
      wcsv(classes[[nm]]$classes, paste0("Classes_", nm, ".csv"))
      wcsv(classes[[nm]]$superclasses, paste0("Superclasses_", nm, ".csv"))
      cl <- classes[[nm]]$classes
      if (!is.null(cl)) log_msg("[", nm, "] chemical classes: ", nrow(cl), " tested, ",
                                sum(cl$adj.P.Val < 0.05, na.rm = TRUE), " shifted at adj. p < 0.05.")
    }
  }

  indicators <- NULL
  ind <- S4Vectors::metadata(se0)$indicators
  if (!is.null(ind) && nrow(ind) >= 2) {
    indicators <- tryCatch({
      iq <- qc_feature_quality(ind, quiet = TRUE)
      fi <- pp_filter(ind, iq, fl$detection_fraction, qc_cv = FALSE, blank = FALSE)
      ise <- pp_normalize(fi$se, "none")
      a <- de_args; a$use_imputed <- FALSE; a$batch_aligned_sensitivity <- FALSE
      do.call(run_de, c(list(se = ise, comparisons = comps), a))
    }, error = function(e) { log_msg("Calculated indicators not tested: ", conditionMessage(e)); NULL })
    if (!is.null(indicators)) {
      for (nm in names(indicators$tables))
        wcsv(indicators$tables[[nm]], paste0("Indicators_", nm, ".csv"))
      log_msg("Calculated indicators tested as a separate family with their own FDR.")
    }
  }

  pathway <- NULL
  if (isTRUE(cfg$pathway$enabled)) {
    po <- cfg$pathway; po$cache_dir <- po$cache_dir %||% out
    pathway <- tryCatch(run_pathway(de$tables, se, po, st$p_adjust),
                        error = function(e) { log_msg("Pathway analysis failed: ",
                                                      conditionMessage(e)); NULL })
    if (!is.null(pathway)) {
      wcsv(pathway$mapping, "Compound_mapping.csv")
      for (nm in names(pathway$results))
        wcsv(pathway$results[[nm]], paste0("Pathway_KEGG_", nm, ".csv"))
    }
  }

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    pca_assay <- if (im$method == "none") "norm" else "imputed"
    tryCatch(ggplot2::ggsave(file.path(out, "PCA.png"),
                             plot_pca(se, pca_assay, cfg$preprocessing$scaling),
                             width = 6.5, height = 4.8, dpi = 300),
             error = function(e) log_msg("PCA plot skipped: ", conditionMessage(e)))
    for (nm in names(de$tables)) {
      t <- de$tables[[nm]]
      ggplot2::ggsave(file.path(out, fn(paste0("Volcano_", nm, ".png"))),
                      plot_volcano(t, gsub("_", " ", nm), st$adj_p_cutoff, st$log2fc_cutoff,
                                   subtitle = sprintf("%d significant (%s)", sum(t$significant),
                                                      significance_label(de$settings))),
                      width = 6.5, height = 5.2, dpi = 300)
      cl <- classes[[nm]]$classes
      if (!is.null(cl))
        ggplot2::ggsave(file.path(out, fn(paste0("Classes_", nm, ".png"))),
                        plot_class_shift(t, cl, st$log2fc_cutoff, gsub("_", " ", nm)),
                        width = 8, height = max(4, 0.32 * nrow(cl) + 2), dpi = 300)
    }
  }

  res <- list(se = se, quality = f$table, replicates = reps, de = de, detection = detection,
              classes = classes, indicators = indicators, pathway = pathway, config = cfg)
  res$ai <- ai_interpret(res, cfg)
  if (!is.null(res$ai)) writeLines(res$ai, file.path(out, "AI_interpretation.md"))

  write_config(cfg, file.path(out, "config_used.yml"))
  writeLines(utils::capture.output(utils::sessionInfo()), file.path(out, "session_info.txt"))
  saveRDS(res, file.path(out, "results.rds"))
  log_msg("Done. Results in ", normalizePath(out))
  writeLines(get_run_log(), file.path(out, "run_log.txt"))
  invisible(res)
}
