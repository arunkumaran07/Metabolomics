#' Feature quality from QCs, blanks and injection order
#'
#' Estimates, for every measured metabolite, the quantities the filter in
#' [pp_filter()] relies on. Each is reported whether or not it is used.
#' \describe{
#'   \item{Pooled-QC CV}{Coefficient of variation of the pooled QC injections,
#'     computed within each batch and summarised by the median across
#'     batches, so a genuine batch shift is not mistaken for poor
#'     reproducibility. Needs `min_injections` finite QC values in a batch.}
#'   \item{Blank ratio}{Median concentration in study samples divided by the
#'     median in blanks. A metabolite never detected in the blanks gets a very
#'     large ratio.}
#'   \item{Detection}{Fraction of study samples in which the metabolite was
#'     detected, overall and per group.}
#'   \item{Drift}{Spearman correlation of log concentration with injection
#'     order within each batch, combined across batches weighted by the
#'     number of samples. Diagnosed, never corrected.}
#' }
#'
#' @param se The dataset from [build_dataset()].
#' @param min_injections Minimum finite QC values per batch for a CV.
#' @param quiet Suppress log messages.
#' @return A data frame with one row per metabolite.
#' @export
qc_feature_quality <- function(se, min_injections = 3, quiet = FALSE) {
  lg <- function(...) if (!quiet) log_msg(...)
  md <- S4Vectors::metadata(se)
  conc <- SummarizedExperiment::assay(se, "conc")
  det <- SummarizedExperiment::assay(se, "detected")
  feats <- rownames(se)
  out <- data.frame(feature = feats, class = SummarizedExperiment::rowData(se)$class,
                    detect_frac = round(rowMeans(det), 3), stringsAsFactors = FALSE)
  for (g in levels(se$group))
    out[[paste0("detect_frac_", g)]] <- round(rowMeans(det[, se$group == g, drop = FALSE]), 3)

  out$qc_cv <- NA_real_; out$qc_cv_batches <- 0L
  q <- md$qc
  if (!is.null(q) && nrow(q$values)) {
    b <- ifelse(is.na(q$batch), "all", q$batch)
    cv <- sapply(unique(b), function(k) {
      v <- q$values[b == k, feats, drop = FALSE]
      n <- colSums(is.finite(v))
      mu <- matrixStats::colMeans2(v, na.rm = TRUE)
      s <- matrixStats::colSds(v, na.rm = TRUE)
      ifelse(n >= min_injections & is.finite(mu) & mu > 0, 100 * s / mu, NA_real_)
    })
    cv <- matrix(cv, nrow = length(feats))
    out$qc_cv <- round(matrixStats::rowMedians(cv, na.rm = TRUE), 2)
    out$qc_cv_batches <- rowSums(is.finite(cv))
    lg(sprintf("Pooled-QC CV: %d injection(s) in %d batch(es); median CV %.1f%% over %d metabolites with a CV.",
                    nrow(q$values), length(unique(b)), stats::median(out$qc_cv, na.rm = TRUE),
                    sum(is.finite(out$qc_cv))))
  } else lg("No pooled-QC injections: reproducibility cannot be estimated.")

  out$blank_ratio <- NA_real_
  bl <- md$blanks
  if (!is.null(bl) && nrow(bl) >= 2) {
    bmed <- matrixStats::colMedians(bl[, feats, drop = FALSE], na.rm = TRUE)
    smed <- matrixStats::rowMedians(conc, na.rm = TRUE)
    out$blank_ratio <- ifelse(is.finite(bmed) & bmed > 0, smed / bmed,
                              ifelse(is.finite(smed), 1e6, NA_real_))
    out$blank_ratio <- round(out$blank_ratio, 2)
    lg("Blank ratio computed from ", nrow(bl), " blank injection(s).")
  } else lg("Fewer than 2 blank injections: blank carry-over not assessed.")

  out$drift_rho <- NA_real_
  ord <- se$order
  if (!all(is.na(ord))) {
    lv <- log2(conc); lv[!is.finite(lv)] <- NA_real_
    b <- ifelse(is.na(se$batch), "all", se$batch)
    rho <- matrix(NA_real_, length(feats), 0); w <- numeric(0)
    for (k in unique(b)) {
      idx <- which(b == k & !is.na(ord))
      if (length(idx) < 8) next
      r <- apply(lv[, idx, drop = FALSE], 1, function(y) {
        ok <- is.finite(y)
        if (sum(ok) < 8) return(NA_real_)
        suppressWarnings(stats::cor(y[ok], ord[idx][ok], method = "spearman"))
      })
      rho <- cbind(rho, r); w <- c(w, length(idx))
    }
    if (ncol(rho)) {
      out$drift_rho <- round(apply(rho, 1, function(r) {
        ok <- is.finite(r); if (!any(ok)) NA_real_ else stats::weighted.mean(r[ok], w[ok])
      }), 3)
    }
  }
  out
}

#' Agreement between repeat injections of the same sample
#'
#' For sample IDs injected more than once (for example bridge samples run in
#' every batch), compares every pair of injections: Pearson correlation of
#' log2 concentrations, the median absolute log2 difference (typical
#' discrepancy) and the median log2 difference (systematic offset). These are
#' the most direct estimate of batch effect in the study matrix itself.
#'
#' @param se The dataset from [build_dataset()] with replicates kept.
#' @param min_shared Minimum metabolites detected in both injections.
#' @return A data frame, one row per pair of injections, or `NULL`.
#' @export
replicate_agreement <- function(se, min_shared = 30) {
  sets <- S4Vectors::metadata(se)$replicate_sets
  if (!length(sets)) return(NULL)
  lv <- log2(SummarizedExperiment::assay(se, "conc")); lv[!is.finite(lv)] <- NA_real_
  rows <- list()
  for (id in names(sets)) {
    k <- intersect(sets[[id]], colnames(se))
    if (length(k) < 2) next
    for (pr in utils::combn(k, 2, simplify = FALSE)) {
      a <- lv[, pr[1]]; b <- lv[, pr[2]]; ok <- is.finite(a) & is.finite(b)
      if (sum(ok) < min_shared) next
      rows[[length(rows) + 1]] <- data.frame(
        sample_id = id, injection_a = pr[1], injection_b = pr[2],
        batch_a = se$batch[match(pr[1], colnames(se))],
        batch_b = se$batch[match(pr[2], colnames(se))], n_shared = sum(ok),
        pearson_r = round(stats::cor(a[ok], b[ok]), 4),
        median_abs_log2diff = round(stats::median(abs(a[ok] - b[ok])), 4),
        median_log2diff = round(stats::median(a[ok] - b[ok]), 4), stringsAsFactors = FALSE)
    }
  }
  if (!length(rows)) return(NULL)
  r <- do.call(rbind, rows)
  log_msg(sprintf("Replicate agreement over %d pair(s): median r %.3f, typical absolute difference %.3f log2.",
                  nrow(r), stats::median(r$pearson_r), stats::median(r$median_abs_log2diff)))
  r
}
