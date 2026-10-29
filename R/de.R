#' Build the list of comparisons
#'
#' @param levels Group levels; the first is the control.
#' @param spec `"all_vs_control"`, `"pairwise"`, or a character vector/list of
#'   comparisons written `"A - B"` or `"A vs B"` (A relative to B).
#' @param control Control level (defaults to `levels[1]`).
#' @return A data frame with `name`, `numerator` and `denominator`.
#' @export
#' @examples
#' build_comparisons(c("Normal", "Tumour"), "all_vs_control")
#' build_comparisons(c("Control", "DoseLow", "DoseHigh"), list("DoseHigh vs DoseLow"))
build_comparisons <- function(levels, spec = "all_vs_control", control = levels[1]) {
  spec <- unlist(spec)
  if (length(spec) == 1 && spec == "all_vs_control") {
    num <- setdiff(levels, control); den <- rep(control, length(num))
  } else if (length(spec) == 1 && spec == "pairwise") {
    pr <- utils::combn(levels, 2)
    num <- pr[2, ]; den <- pr[1, ]
  } else {
    parts <- strsplit(spec, "\\s+(vs\\.?|VS|-)\\s+")
    bad <- vapply(parts, length, integer(1)) != 2
    if (any(bad)) stop("Cannot parse comparison(s): ", paste(spec[bad], collapse = "; "),
                       ". Write them as 'A - B' or 'A vs B'.", call. = FALSE)
    num <- trimws(vapply(parts, `[`, "", 1)); den <- trimws(vapply(parts, `[`, "", 2))
    unk <- setdiff(c(num, den), levels)
    if (length(unk)) stop("Comparison names unknown group(s): ", paste(unk, collapse = ", "),
                          ". Groups are: ", paste(levels, collapse = ", "), call. = FALSE)
    if (any(num == den)) stop("A group cannot be compared with itself.", call. = FALSE)
  }
  data.frame(name = paste0(num, "_vs_", den), numerator = num, denominator = den,
             stringsAsFactors = FALSE)
}

#' Differential accumulation testing
#'
#' Tests every comparison on the un-imputed `norm` assay (log2). log2FC is
#' numerator minus denominator. Each comparison is fitted on the samples of its
#' two groups only.
#'
#' \strong{Paired designs} (`pair` given). Only subjects contributing samples
#' to both groups enter a comparison, and each subject is its own control, so
#' anything constant within a subject cancels rather than being adjusted for.
#' \describe{
#'   \item{`limma`}{`~ subject + group` (+ covariates) with the subject as a
#'     fixed blocking factor, moderated statistics. Several samples of one
#'     subject in one group (multi-region sampling) are all used.}
#'   \item{`paired_t`}{Per subject, the mean log2 value in each group; a
#'     one-sample t-test on the within-subject differences.}
#'   \item{`welch`}{Ignores the pairing (logged).}
#' }
#' A metabolite is tested only if at least `min_pairs` subjects have a value
#' in both groups.
#'
#' \strong{Unpaired designs}. `limma` fits `~ group` (+ covariates, + batch
#' when `adjust_batch` and estimable); with `block` given, the correlation
#' between samples of one block is estimated with
#' `limma::duplicateCorrelation()` and used in the fit (dropped, with a log
#' message, if it is not positive). `welch` is a two-sample Welch t-test. A
#' metabolite is tested only if both groups have at least
#' `min_valid_per_group` values.
#'
#' Moderation borrows information across metabolites, so metabolites without
#' an estimable variance are set aside before [limma::eBayes()]; if robust
#' trended moderation fails, it falls back to trended and then to standard
#' moderation rather than stopping.
#'
#' Significant = adjusted p < `adj_p_cutoff` and |log2FC| >= `log2fc_cutoff`.
#' The default cutoff of 1 is a two-fold change; the same rule colours every
#' plot.
#'
#' @param se A `SummarizedExperiment` after [pp_normalize()].
#' @param comparisons Data frame from [build_comparisons()].
#' @param method `"limma"`, `"paired_t"` or `"welch"`.
#' @param pair Column of `colData(se)` naming the subject, for paired
#'   comparisons, or `NULL`.
#' @param block Column for repeated measures in unpaired limma models, or `NULL`.
#' @param covariates Columns to adjust for (limma only).
#' @param adjust_batch Add `batch` as a covariate in unpaired limma models.
#' @param min_valid_per_group,min_pairs Minimum data for a metabolite to be
#'   tested (unpaired / paired).
#' @param p_adjust Method for [stats::p.adjust()], within each comparison.
#' @param adj_p_cutoff,log2fc_cutoff Significance thresholds.
#' @param trend,robust Passed to [limma::eBayes()].
#' @param use_imputed Test the imputed assay instead (not recommended).
#' @param batch_aligned_sensitivity Paired designs: when some subjects have
#'   their two groups measured in different batches, repeat the comparison on
#'   the subjects whose samples share a batch (where the contrast is free of
#'   batch effect) and report the agreement.
#' @return A list with `tables` (one data frame per comparison), `summary`,
#'   `sensitivity` (batch-aligned tables, if run), `method` and `settings`.
#' @export
run_de <- function(se, comparisons, method = "limma", pair = NULL, block = NULL,
                   covariates = NULL, adjust_batch = TRUE, min_valid_per_group = 2,
                   min_pairs = 3, p_adjust = "BH", adj_p_cutoff = 0.05, log2fc_cutoff = 1,
                   trend = TRUE, robust = TRUE, use_imputed = FALSE,
                   batch_aligned_sensitivity = TRUE) {
  assay_name <- if (isTRUE(use_imputed)) "imputed" else "norm"
  m <- SummarizedExperiment::assay(se, assay_name)
  det <- SummarizedExperiment::assay(se, "detected")
  cd <- .coldata(se)
  covariates <- unlist(covariates)
  if (!is.null(pair) && method == "welch")
    log_msg("WARNING: Welch t-tests ignore the pairing in '", pair, "'. Use limma or paired_t ",
            "for a paired analysis.")
  settings <- list(method = method, pair = pair, block = block, covariates = covariates,
                   adjust_batch = adjust_batch, assay = assay_name, p_adjust = p_adjust,
                   adj_p_cutoff = adj_p_cutoff, log2fc_cutoff = log2fc_cutoff,
                   min_valid_per_group = min_valid_per_group, min_pairs = min_pairs)
  tables <- list(); summ <- list(); sens <- list()
  for (i in seq_len(nrow(comparisons))) {
    cp <- comparisons[i, ]
    idx <- which(cd$group %in% c(cp$numerator, cp$denominator))
    sub <- cd[idx, , drop = FALSE]
    sub$grp <- factor(ifelse(sub$group == cp$numerator, "num", "den"), levels = c("den", "num"))
    paired <- !is.null(pair) && method != "welch"
    res <- if (paired) .de_paired(m[, idx, drop = FALSE], sub, pair, method, covariates,
                                  min_pairs, trend, robust, cp$name)
           else .de_unpaired(m[, idx, drop = FALSE], sub, method, block, covariates,
                             adjust_batch, min_valid_per_group, trend, robust, cp$name)
    if (is.null(res)) next
    used <- match(res$sub$sample, colnames(m))
    tab <- .finish_table(res$stats, se, det[, used, drop = FALSE], m[, used, drop = FALSE],
                         res$sub, cp, p_adjust, adj_p_cutoff, log2fc_cutoff)
    sub <- res$sub
    tables[[cp$name]] <- tab
    summ[[cp$name]] <- data.frame(
      comparison = cp$name, design = res$design,
      n_numerator = sum(sub$grp == "num"), n_denominator = sum(sub$grp == "den"),
      n_subjects = res$n_subjects %||% NA_integer_, tested = sum(!is.na(tab$P.Value)),
      significant = sum(tab$significant), higher = sum(tab$significant & tab$logFC > 0),
      lower = sum(tab$significant & tab$logFC < 0),
      min_adj_p = if (any(!is.na(tab$adj.P.Val))) signif(min(tab$adj.P.Val, na.rm = TRUE), 3)
                  else NA_real_, stringsAsFactors = FALSE)
    log_msg("[", cp$name, "] ", res$design, ": ", summ[[cp$name]]$tested, " tested, ",
            summ[[cp$name]]$significant, " significant (", summ[[cp$name]]$higher, " higher, ",
            summ[[cp$name]]$lower, " lower in ", cp$numerator, ").")

    if (paired && isTRUE(batch_aligned_sensitivity) && "batch" %in% names(sub) &&
        length(unique(stats::na.omit(sub$batch))) > 1) {
      s <- .batch_aligned(m[, used, drop = FALSE], sub, pair, method, covariates, min_pairs,
                          trend, robust, cp, se, det[, used, drop = FALSE], p_adjust,
                          adj_p_cutoff, log2fc_cutoff, tab)
      if (!is.null(s)) sens[[cp$name]] <- s
    }
  }
  if (!length(tables)) stop("No comparison could be tested. Check the group sizes and pairing.",
                            call. = FALSE)
  list(tables = tables, summary = do.call(rbind, unname(summ)), sensitivity = sens,
       method = method, settings = settings)
}

.de_paired <- function(m, sub, pair, method, covariates, min_pairs, trend, robust, label) {
  sub$subj <- as.character(sub[[pair]])
  both <- intersect(sub$subj[sub$grp == "num"], sub$subj[sub$grp == "den"])
  if (length(both) < min_pairs) {
    log_msg("[", label, "] skipped: ", length(both), " subject(s) with samples in both groups (",
            min_pairs, " needed).")
    return(NULL)
  }
  keep <- sub$subj %in% both
  sub <- sub[keep, , drop = FALSE]; m <- m[, keep, drop = FALSE]
  sub$subj <- factor(sub$subj)
  covariates <- .usable_terms(covariates, sub, label)
  # per-metabolite: subjects with a value in both groups
  okn <- vapply(seq_len(nrow(m)), function(r) {
    f <- is.finite(m[r, ])
    length(intersect(sub$subj[f & sub$grp == "num"], sub$subj[f & sub$grp == "den"]))
  }, integer(1))
  if (method == "paired_t") {
    mean_by <- function(g) vapply(levels(sub$subj), function(s) {
      w <- sub$subj == s & sub$grp == g
      matrixStats::rowMeans2(m[, w, drop = FALSE], na.rm = TRUE)
    }, numeric(nrow(m)))
    a <- mean_by("num"); b <- mean_by("den")
    a <- matrix(a, nrow(m)); b <- matrix(b, nrow(m))
    dif <- a - b; dif[!is.finite(dif)] <- NA_real_
    st <- t(apply(dif, 1, function(d) {
      d <- d[is.finite(d)]
      if (length(d) < min_pairs || stats::sd(d) == 0) return(c(NA, NA, NA))
      tt <- stats::t.test(d)
      c(mean(d), unname(tt$statistic), tt$p.value)
    }))
    stats <- data.frame(logFC = st[, 1], t = st[, 2], P.Value = st[, 3])
  } else {
    f <- stats::as.formula(paste("~", paste(c("subj", .bt(covariates), "grp"), collapse = " + ")))
    X <- stats::model.matrix(f, data = sub)
    X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
    if (!"grpnum" %in% colnames(X)) {
      log_msg("[", label, "] skipped: the group effect is not estimable within subjects.")
      return(NULL)
    }
    rdf <- nrow(X) - ncol(X)
    if (rdf < 6) log_msg("[", label, "] WARNING: only ", rdf, " residual degrees of freedom; ",
                         "moderation has little to borrow from.")
    fit <- .fit_moderated(.lmfit(m, X, label), trend, robust, label)
    tt <- limma::topTable(fit, coef = "grpnum", number = Inf, sort.by = "none")
    stats <- data.frame(logFC = rep(NA_real_, nrow(m)), t = NA_real_, P.Value = NA_real_)
    hit <- match(rownames(tt), rownames(m))
    stats$logFC[hit] <- tt$logFC; stats$t[hit] <- tt$t; stats$P.Value[hit] <- tt$P.Value
  }
  stats[okn < min_pairs, ] <- NA_real_
  stats$n_subjects <- okn
  list(stats = stats, design = paste0("paired (", method, ", ", length(both), " subjects)"),
       n_subjects = length(both), sub = sub)
}

.de_unpaired <- function(m, sub, method, block, covariates, adjust_batch, min_valid,
                         trend, robust, label) {
  nv <- function(g) rowSums(is.finite(m[, sub$grp == g, drop = FALSE]))
  ok <- nv("num") >= min_valid & nv("den") >= min_valid
  design <- method
  if (method == "welch") {
    st <- t(apply(m, 1, function(y) {
      a <- y[sub$grp == "num"]; b <- y[sub$grp == "den"]
      a <- a[is.finite(a)]; b <- b[is.finite(b)]
      if (length(a) < min_valid || length(b) < min_valid) return(c(NA, NA, NA))
      tt <- tryCatch(stats::t.test(a, b), error = function(e) NULL)
      if (is.null(tt)) return(c(NA, NA, NA))
      c(mean(a) - mean(b), unname(tt$statistic), tt$p.value)
    }))
    stats <- data.frame(logFC = st[, 1], t = st[, 2], P.Value = st[, 3])
    design <- "unpaired (Welch)"
  } else {
    terms <- covariates
    if (isTRUE(adjust_batch) && "batch" %in% names(sub) &&
        length(unique(stats::na.omit(sub$batch))) > 1) {
      if (anyNA(sub$batch))
        log_msg("[", label, "] WARNING: ", sum(is.na(sub$batch)), " sample(s) have no batch; ",
                "batch adjustment is skipped for this comparison.")
      else terms <- c(terms, "batch")
    }
    terms <- c(.usable_terms(terms, sub, label), "grp")
    # grp goes last so that, if it is confounded with batch or a covariate, it is
    # the column dropped as rank-deficient and the comparison is refused
    X <- stats::model.matrix(stats::as.formula(paste("~", paste(.bt(terms), collapse = " + "))),
                             data = sub)
    X <- X[, qr(X)$pivot[seq_len(qr(X)$rank)], drop = FALSE]
    if (!"grpnum" %in% colnames(X)) {
      log_msg("[", label, "] skipped: the group effect is not estimable (confounded with a ",
              "covariate or batch).")
      return(NULL)
    }
    cor <- NULL
    if (!is.null(block)) {
      blk <- factor(sub[[block]])
      if (nlevels(blk) > 1 && nlevels(blk) < nrow(sub)) {
        dc <- tryCatch(limma::duplicateCorrelation(m, X, block = blk), error = function(e) NULL)
        if (!is.null(dc) && is.finite(dc$consensus) && dc$consensus > 0) {
          cor <- dc$consensus
          log_msg("[", label, "] duplicateCorrelation on '", block, "': ", sprintf("%.3f", cor))
        } else log_msg("[", label, "] WARNING: within-block correlation not positive; blocking ",
                       "dropped, so samples of one block are treated as independent.")
      }
    }
    f0 <- if (is.null(cor)) .lmfit(m, X, label) else
      .lmfit(m, X, label, block = factor(sub[[block]]), correlation = cor)
    fit <- .fit_moderated(f0, trend, robust, label)
    tt <- limma::topTable(fit, coef = "grpnum", number = Inf, sort.by = "none")
    stats <- data.frame(logFC = rep(NA_real_, nrow(m)), t = NA_real_, P.Value = NA_real_)
    hit <- match(rownames(tt), rownames(m))
    stats$logFC[hit] <- tt$logFC; stats$t[hit] <- tt$t; stats$P.Value[hit] <- tt$P.Value
    kept <- setdiff(terms, "grp")
    kept <- kept[vapply(kept, function(k) any(grepl(k, colnames(X), fixed = TRUE)), logical(1))]
    design <- paste0("unpaired (limma, ~ ", paste(kept, collapse = " + "),
                     if (length(kept)) " + " else "", "group",
                     if (!is.null(cor)) paste0(", blocked on ", block) else "", ")")
  }
  stats[!ok, ] <- NA_real_
  list(stats = stats, design = design, n_subjects = NULL, sub = sub)
}

# colData as a data frame without mangling column names
.coldata <- function(se) as.data.frame(SummarizedExperiment::colData(se), optional = TRUE)

# backtick names for formulas (sample-sheet columns may contain spaces)
.bt <- function(x) if (length(x)) paste0("`", x, "`") else character(0)

# covariates that vary within the samples of this comparison and have no NA
.usable_terms <- function(terms, sub, label) {
  keep <- vapply(terms, function(k) !is.null(sub[[k]]) && !anyNA(sub[[k]]) &&
                   length(unique(sub[[k]])) > 1, logical(1))
  if (any(!keep))
    log_msg("[", label, "] term(s) dropped (missing, constant or incomplete in this comparison): ",
            paste(terms[!keep], collapse = ", "), ".")
  terms[keep]
}

# limma warns about metabolites whose sparse values leave some coefficients
# inestimable; those are handled in .fit_moderated(), so the warning is logged.
.lmfit <- function(m, X, label, ...) withCallingHandlers(limma::lmFit(m, X, ...),
  warning = function(w) {
    if (grepl("Partial NA coefficients", conditionMessage(w))) {
      log_msg("[", label, "] ", conditionMessage(w), ": some coefficients are not estimable ",
              "for metabolites with sparse values.")
      invokeRestart("muffleWarning")
    }
  })

# Moderation borrows across metabolites, so those without an estimable variance
# are set aside first; then robust+trend -> trend -> standard.
.fit_moderated <- function(fit, trend, robust, label) {
  ok <- is.finite(fit$sigma) & !is.na(fit$Amean) & !is.na(fit$df.residual) &
    fit$df.residual > 0
  if (any(!ok)) {
    if (sum(ok) < 2) stop("[", label, "] fewer than 2 metabolites have an estimable variance.",
                          call. = FALSE)
    fit <- fit[ok, ]
  }
  tryCatch(limma::eBayes(fit, trend = trend, robust = robust), error = function(e) {
    log_msg("[", label, "] eBayes(robust = ", robust, ") failed (", conditionMessage(e),
            "); retrying without robust.")
    tryCatch(limma::eBayes(fit, trend = trend, robust = FALSE), error = function(e2) {
      log_msg("[", label, "] trended eBayes failed; using standard moderation.")
      limma::eBayes(fit)
    })
  })
}

.finish_table <- function(stats, se, det, m, sub, cp, p_adjust, adj_p_cutoff, log2fc_cutoff) {
  rd <- SummarizedExperiment::rowData(se)
  num <- cp$numerator; den <- cp$denominator
  tab <- data.frame(feature = rownames(se), class = rd$class, logFC = stats$logFC,
                    AveExpr = matrixStats::rowMeans2(m, na.rm = TRUE), t = stats$t,
                    P.Value = stats$P.Value, stringsAsFactors = FALSE)
  tab$AveExpr[!is.finite(tab$AveExpr)] <- NA_real_
  tab$adj.P.Val <- stats::p.adjust(tab$P.Value, method = p_adjust)
  if (!is.null(stats$n_subjects)) tab$n_subjects <- stats$n_subjects
  isn <- colnames(m) %in% sub$sample[sub$grp == "num"]
  tab[[paste0("n_", num)]] <- rowSums(is.finite(m[, isn, drop = FALSE]))
  tab[[paste0("n_", den)]] <- rowSums(is.finite(m[, !isn, drop = FALSE]))
  tab[[paste0("n_detected_", num)]] <- rowSums(det[, isn, drop = FALSE])
  tab[[paste0("n_detected_", den)]] <- rowSums(det[, !isn, drop = FALSE])
  tab$direction <- ifelse(is.na(tab$logFC), NA_character_,
                          ifelse(tab$logFC > 0, paste("Higher in", num), paste("Higher in", den)))
  tab$significant <- !is.na(tab$adj.P.Val) & tab$adj.P.Val < adj_p_cutoff &
    !is.na(tab$logFC) & abs(tab$logFC) >= log2fc_cutoff
  tab <- tab[order(is.na(tab$P.Value), tab$P.Value), , drop = FALSE]
  rownames(tab) <- NULL
  tab
}

.batch_aligned <- function(m, sub, pair, method, covariates, min_pairs, trend, robust, cp, se,
                           det, p_adjust, adj_p_cutoff, log2fc_cutoff, main) {
  subj <- as.character(sub[[pair]])
  shared <- vapply(unique(subj), function(s) {
    length(intersect(stats::na.omit(sub$batch[subj == s & sub$grp == "num"]),
                     stats::na.omit(sub$batch[subj == s & sub$grp == "den"]))) > 0
  }, logical(1))
  both <- intersect(subj[sub$grp == "num"], subj[sub$grp == "den"])
  shared <- shared[names(shared) %in% both]
  if (all(shared)) {
    log_msg("[", cp$name, "] all ", length(shared), " subjects have both groups in a shared ",
            "batch: the paired contrast is free of batch effect.")
    return(NULL)
  }
  log_msg("[", cp$name, "] ", sum(!shared), " of ", length(shared), " subject(s) have their ",
          "groups in different batches; repeating on the ", sum(shared), " aligned subject(s).")
  if (sum(shared) < min_pairs) {
    log_msg("[", cp$name, "] too few batch-aligned subjects for the sensitivity analysis.")
    return(NULL)
  }
  k <- subj %in% names(shared)[shared]
  r <- .de_paired(m[, k, drop = FALSE], sub[k, , drop = FALSE], pair, method, covariates,
                  min_pairs, trend, robust, paste0(cp$name, " batch-aligned"))
  if (is.null(r)) return(NULL)
  used <- match(r$sub$sample, colnames(m))
  tab <- .finish_table(r$stats, se, det[, used, drop = FALSE], m[, used, drop = FALSE],
                       r$sub, cp, p_adjust, adj_p_cutoff, log2fc_cutoff)
  sh <- intersect(main$feature[!is.na(main$logFC)], tab$feature[!is.na(tab$logFC)])
  rr <- if (length(sh) > 2) stats::cor(main$logFC[match(sh, main$feature)],
                                       tab$logFC[match(sh, tab$feature)]) else NA_real_
  log_msg(sprintf("[%s] batch-aligned sensitivity: effect sizes correlate r = %.3f with the full paired analysis; %d significant against %d.",
                  cp$name, rr, sum(tab$significant), sum(main$significant)))
  attr(tab, "correlation_with_main") <- rr
  tab
}

#' Describe the significance rule
#'
#' @param settings The `settings` element of a [run_de()] result.
#' @return A short character string.
#' @export
significance_label <- function(settings) {
  sprintf("%s adj. p < %s and |log2FC| >= %s (%s-fold)", settings$p_adjust,
          format(settings$adj_p_cutoff), format(settings$log2fc_cutoff),
          format(round(2^settings$log2fc_cutoff, 2)))
}
