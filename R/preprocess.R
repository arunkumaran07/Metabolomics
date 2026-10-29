#' Filter metabolites
#'
#' Keeps a metabolite if it passes every enabled criterion:
#' \itemize{
#'   \item detected (by status, not by presence of a number) in at least
#'     `detection_fraction` of the samples of at least ONE group, so a
#'     metabolite present in one group and absent in another survives;
#'   \item pooled-QC CV at or below `max_qc_cv` (a metabolite with no
#'     computable CV is kept and flagged, since absence of an estimate is not
#'     evidence of poor reproducibility);
#'   \item study-sample median at least `min_blank_ratio` times the blank
#'     median (when blanks exist);
#'   \item detected in at least one sample.
#' }
#'
#' @param se The dataset from [build_dataset()].
#' @param quality The table from [qc_feature_quality()].
#' @param detection_fraction,qc_cv,max_qc_cv,blank,min_blank_ratio Filter
#'   settings (see [default_config()], `preprocessing$filter`).
#' @return A list: `se` (filtered) and `table` (every metabolite with its
#'   quality values, the pass/fail of each criterion and whether it was
#'   retained).
#' @export
pp_filter <- function(se, quality, detection_fraction = 0.5, qc_cv = TRUE, max_qc_cv = 30,
                      blank = TRUE, min_blank_ratio = 3) {
  q <- quality[match(rownames(se), quality$feature), , drop = FALSE]
  grp_cols <- paste0("detect_frac_", levels(se$group))
  pass_det <- apply(as.matrix(q[, grp_cols, drop = FALSE]), 1,
                    function(z) any(z >= detection_fraction))
  pass_cv <- if (isTRUE(qc_cv)) !is.finite(q$qc_cv) | q$qc_cv <= max_qc_cv else rep(TRUE, nrow(q))
  pass_blank <- if (isTRUE(blank)) !is.finite(q$blank_ratio) | q$blank_ratio >= min_blank_ratio else
    rep(TRUE, nrow(q))
  any_det <- q$detect_frac > 0
  keep <- pass_det & pass_cv & pass_blank & any_det
  tab <- cbind(q, pass_detection = pass_det, pass_qc_cv = pass_cv, pass_blank = pass_blank,
               retained = keep)
  log_msg("Filter: detection >= ", detection_fraction, " in a group keeps ", sum(pass_det),
          if (isTRUE(qc_cv)) paste0("; QC CV <= ", max_qc_cv, "% keeps ", sum(pass_cv)),
          if (isTRUE(blank)) paste0("; blank ratio >= ", min_blank_ratio, " keeps ", sum(pass_blank)),
          ". Retained ", sum(keep), " of ", length(keep), " metabolites.")
  if (sum(keep) < 2)
    stop("Fewer than 2 metabolites survive filtering. Relax preprocessing.filter settings.",
         call. = FALSE)
  list(se = se[keep, ], table = tab)
}

#' Log-transform and normalise
#'
#' Adds a `log2` assay (log2 concentrations, missing where not quantified) and
#' a `norm` assay. Normalisation choices:
#' \describe{
#'   \item{`none`}{(default) No second pass. WebIDQ output is already internal
#'     standard corrected and, for tissue, mass normalised.}
#'   \item{`median`}{Centre each sample on the overall median.}
#'   \item{`quantile`}{`limma::normalizeBetweenArrays()`.}
#'   \item{`pqn`}{Probabilistic quotient normalisation (Dieterle et al. 2006),
#'     on the log scale: each sample is shifted by its median difference from
#'     the reference (feature-wise median) profile. Suited to dilution
#'     differences, for example in urine or CSF.}
#' }
#'
#' @param se A `SummarizedExperiment` with a `conc` assay.
#' @param method One of `"none"`, `"median"`, `"quantile"`, `"pqn"`.
#' @return `se` with `log2` and `norm` assays.
#' @export
pp_normalize <- function(se, method = "none") {
  lm <- log2(SummarizedExperiment::assay(se, "conc"))
  lm[!is.finite(lm)] <- NA_real_
  nm <- switch(method,
    none = lm,
    median = sweep(lm, 2, matrixStats::colMedians(lm, na.rm = TRUE), "-") +
      stats::median(lm, na.rm = TRUE),
    quantile = limma::normalizeBetweenArrays(lm, method = "quantile"),
    pqn = {
      ref <- matrixStats::rowMedians(lm, na.rm = TRUE)
      sweep(lm, 2, matrixStats::colMedians(lm - ref, na.rm = TRUE), "-")
    },
    stop("Unknown normalization: ", method, call. = FALSE))
  dimnames(nm) <- dimnames(lm)
  SummarizedExperiment::assay(se, "log2") <- lm
  SummarizedExperiment::assay(se, "norm") <- nm
  S4Vectors::metadata(se)$normalization <- method
  log_msg("Normalisation: ", method, ". Missing values: ",
          sprintf("%.1f%%", 100 * mean(is.na(nm))), ".")
  se
}

#' Impute missing values (for multivariate views only)
#'
#' Non-detections in a targeted assay are left-censored: the compound was
#' below the detection limit, not missing at random. The default replaces them
#' with half the smallest observed value of that metabolite.
#' \describe{
#'   \item{`halfmin`}{Half the metabolite's minimum observed concentration
#'     (minimum - 1 on the log2 scale).}
#'   \item{`lod`}{Half the metabolite's limit of detection from the WebIDQ
#'     header rows, averaged over the plates that measured it; half-minimum
#'     where no LOD is available.}
#'   \item{`knn`}{k-nearest-neighbour imputation (\pkg{impute}).}
#'   \item{`none`}{No imputation; multivariate views use complete metabolites.}
#' }
#' The result is stored in an `imputed` assay. Tests use the un-imputed
#' `norm` assay unless `preprocessing$imputation$use_for_de` is set.
#'
#' @param se A `SummarizedExperiment` with a `norm` assay.
#' @param method One of `"halfmin"`, `"lod"`, `"knn"`, `"none"`.
#' @param k Neighbours for `knn`.
#' @return `se` with an `imputed` assay.
#' @export
pp_impute <- function(se, method = "halfmin", k = 10) {
  m <- SummarizedExperiment::assay(se, "norm")
  halfmin <- function(m) {
    mn <- suppressWarnings(apply(m, 1, min, na.rm = TRUE))
    mn[!is.finite(mn)] <- 0
    idx <- which(is.na(m), arr.ind = TRUE)
    m[idx] <- mn[idx[, 1]] - 1
    m
  }
  out <- switch(method,
    none = m,
    halfmin = halfmin(m),
    lod = {
      lod <- S4Vectors::metadata(se)$lod
      if (is.null(lod)) { log_msg("No LOD rows available; using half-minimum."); halfmin(m) } else {
        l <- apply(lod[rownames(m), , drop = FALSE], 1,
                   function(z) { z <- z[is.finite(z) & z > 0]; if (length(z)) mean(z) else NA_real_ })
        fill <- ifelse(is.finite(l), log2(l / 2), NA_real_)
        # the LOD is on the raw scale: carry each sample's normalisation shift
        shift <- matrixStats::colMedians(m - SummarizedExperiment::assay(se, "log2"), na.rm = TRUE)
        shift[!is.finite(shift)] <- 0
        hm <- halfmin(m)
        idx <- which(is.na(m), arr.ind = TRUE)
        f <- fill[idx[, 1]] + shift[idx[, 2]]
        m[idx] <- ifelse(is.na(f), hm[idx], f)
        m
      }
    },
    knn = {
      .need("impute", "for kNN imputation")
      ok <- rowSums(is.na(m)) < 0.8 * ncol(m)
      r <- halfmin(m)
      r[ok, ] <- impute::impute.knn(m[ok, , drop = FALSE], k = min(k, sum(ok) - 1))$data
      r
    },
    stop("Unknown imputation: ", method, call. = FALSE))
  dimnames(out) <- dimnames(m)
  SummarizedExperiment::assay(se, "imputed") <- out
  S4Vectors::metadata(se)$imputation <- method
  if (method != "none")
    log_msg("Imputation: ", method, ", ", sum(is.na(m)), " value(s) filled. Used for PCA and ",
            "other views needing a complete matrix only; tests use the un-imputed values.")
  se
}

#' Scale a matrix for multivariate views
#'
#' Pareto scaling (divide each centred metabolite by the square root of its
#' standard deviation) is the metabolomics convention: it damps the dominance
#' of high-concentration features without inflating noise the way unit
#' variance scaling does. Used for PCA only, never for a test.
#'
#' @param m Metabolites x samples matrix (log scale, complete).
#' @param method `"pareto"`, `"auto"` (unit variance) or `"none"` (centring only).
#' @return The scaled matrix.
#' @export
pp_scale <- function(m, method = "pareto") {
  ctr <- m - matrixStats::rowMeans2(m, na.rm = TRUE)
  s <- matrixStats::rowSds(m, na.rm = TRUE); s[!is.finite(s) | s == 0] <- 1
  switch(method, pareto = ctr / sqrt(s), auto = ctr / s, none = ctr,
         stop("Unknown scaling: ", method, call. = FALSE))
}
