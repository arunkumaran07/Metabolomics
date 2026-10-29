#' Presence/absence (differential detection) testing
#'
#' A metabolite quantified in most samples of one group and few of the other
#' has little or no fold change to estimate, so concentration-based tests miss
#' it. This test uses only the detection status.
#' \describe{
#'   \item{`fisher`}{Fisher's exact test on the 2 x 2 table of detected /
#'     not detected by group.}
#'   \item{`mcnemar`}{Paired designs: an exact McNemar test (a two-sided
#'     binomial test on the discordant subjects). A subject counts as
#'     detected in a group if any of its samples in that group was.}
#'   \item{`auto`}{McNemar when a pairing column is given, Fisher otherwise.}
#' }
#' Metabolites detected in every sample or in none of the two groups carry no
#' presence/absence information and are left out of the multiple-testing
#' family.
#'
#' Run it on the dataset before filtering, so metabolites the detection filter
#' would remove can still be found.
#'
#' @param se The dataset from [build_dataset()].
#' @param comparisons Data frame from [build_comparisons()].
#' @param test `"auto"`, `"fisher"` or `"mcnemar"`.
#' @param pair Column naming the subject, or `NULL`.
#' @param p_adjust,adj_p_cutoff Multiple-testing method and threshold.
#' @param min_pairs Paired designs: minimum subjects with both groups.
#' @return A list with `tables` (one per comparison) and `summary`.
#' @export
run_detection <- function(se, comparisons, test = "auto", pair = NULL, p_adjust = "BH",
                          adj_p_cutoff = 0.05, min_pairs = 3) {
  det <- SummarizedExperiment::assay(se, "detected")
  cd <- .coldata(se)
  if (test == "auto") test <- if (is.null(pair)) "fisher" else "mcnemar"
  if (test == "mcnemar" && is.null(pair))
    stop("The McNemar test needs a pairing column.", call. = FALSE)
  tables <- list(); summ <- list()
  for (i in seq_len(nrow(comparisons))) {
    cp <- comparisons[i, ]
    a <- cd$group == cp$numerator; b <- cd$group == cp$denominator
    if (test == "fisher") {
      da <- rowSums(det[, a, drop = FALSE]); db <- rowSums(det[, b, drop = FALSE])
      na <- sum(a); nb <- sum(b)
      p <- vapply(seq_along(da), function(r) stats::fisher.test(
        matrix(c(da[r], na - da[r], db[r], nb - db[r]), 2))$p.value, numeric(1))
      tab <- data.frame(feature = rownames(se), detected_num = da, n_num = na,
                        detected_den = db, n_den = nb, P.Value = p, stringsAsFactors = FALSE)
      tab$delta <- da / na - db / nb
      informative <- (da + db) > 0 & (da + db) < (na + nb)
    } else {
      subj <- as.character(cd[[pair]])
      both <- intersect(subj[a], subj[b])
      if (length(both) < min_pairs) { log_msg("[", cp$name, "] detection test skipped: fewer ",
                                              "than ", min_pairs, " paired subjects."); next }
      by_subj <- function(w) vapply(both, function(s)
        rowSums(det[, w & subj == s, drop = FALSE]) > 0, logical(nrow(det)))
      A <- matrix(by_subj(a), nrow(det)); B <- matrix(by_subj(b), nrow(det))
      only_a <- rowSums(A & !B); only_b <- rowSums(!A & B)
      p <- vapply(seq_along(only_a), function(r) {
        n <- only_a[r] + only_b[r]
        if (n == 0) 1 else stats::binom.test(only_a[r], n, 0.5)$p.value
      }, numeric(1))
      tab <- data.frame(feature = rownames(se), detected_num = rowSums(A), detected_den = rowSums(B),
                        n_subjects = length(both), only_num = only_a, only_den = only_b,
                        P.Value = p, stringsAsFactors = FALSE)
      tab$delta <- (rowSums(A) - rowSums(B)) / length(both)
      informative <- (only_a + only_b) > 0
    }
    names(tab) <- sub("_num$", paste0("_", cp$numerator), names(tab))
    names(tab) <- sub("_den$", paste0("_", cp$denominator), names(tab))
    tab$P.Value[!informative] <- NA_real_
    tab$adj.P.Val <- stats::p.adjust(tab$P.Value, method = p_adjust)
    tab$direction <- ifelse(tab$delta > 0, paste("More often in", cp$numerator),
                            ifelse(tab$delta < 0, paste("More often in", cp$denominator), "Equal"))
    tab$significant <- !is.na(tab$adj.P.Val) & tab$adj.P.Val < adj_p_cutoff
    tab <- tab[order(is.na(tab$P.Value), tab$P.Value), , drop = FALSE]
    rownames(tab) <- NULL
    tables[[cp$name]] <- tab
    summ[[cp$name]] <- data.frame(comparison = cp$name, test = test, informative = sum(informative),
                                  significant = sum(tab$significant), stringsAsFactors = FALSE)
    log_msg("[", cp$name, "] detection (", test, "): ", sum(informative), " informative, ",
            sum(tab$significant), " significant.")
  }
  list(tables = tables, summary = if (length(summ)) do.call(rbind, unname(summ)) else NULL,
       test = test)
}
