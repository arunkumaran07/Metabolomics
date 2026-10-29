#' Chemical-class block-shift tests
#'
#' Metabolites of one chemical class often move together because they share a
#' synthetic route. Twenty triacylglycerols each changing by 25% is strong
#' collective evidence that no per-metabolite test, corrected over hundreds of
#' features, will report. For every class with at least `min_size` tested
#' members, a Wilcoxon rank-sum test compares the class's log2 fold changes
#' with those of every other tested metabolite: does the class move as a
#' block? No member needs to be individually significant. The same test is
#' repeated at super-class level using an explicit mapping.
#'
#' @param tab A table from [run_de()] (needs `feature`, `class`, `logFC`,
#'   `P.Value`, `significant`).
#' @param min_size Minimum tested members for a class to be tested.
#' @param superclasses Named list mapping super-classes to classes (see
#'   [default_superclasses()]), or `NULL` to skip the super-class test.
#' @param p_adjust Multiple-testing method.
#' @return A list with `classes` and `superclasses` data frames (either may be
#'   `NULL` when fewer than two groups qualify).
#' @export
run_class_shift <- function(tab, min_size = 5, superclasses = default_superclasses(),
                            p_adjust = "BH") {
  d <- tab[!is.na(tab$logFC) & !is.na(tab$class) & nzchar(tab$class), , drop = FALSE]
  shift <- function(key, skip = character(0)) {
    n <- table(key)
    use <- setdiff(names(n)[n >= min_size], skip)
    if (length(use) < 2) return(NULL)
    rows <- lapply(use, function(cl) {
      ins <- key == cl
      p <- tryCatch(suppressWarnings(stats::wilcox.test(d$logFC[ins], d$logFC[!ins]))$p.value,
                    error = function(e) NA_real_)
      data.frame(group = cl, n_tested = sum(ins),
                 median_logFC = round(stats::median(d$logFC[ins]), 3),
                 median_logFC_rest = round(stats::median(d$logFC[!ins]), 3),
                 n_raw_p_lt_0.05 = sum(d$P.Value[ins] < 0.05, na.rm = TRUE),
                 n_significant = sum(d$significant[ins]), P.Value = p,
                 stringsAsFactors = FALSE, check.names = FALSE)
    })
    r <- do.call(rbind, rows)
    r$adj.P.Val <- stats::p.adjust(r$P.Value, method = p_adjust)
    r <- r[order(r$P.Value), , drop = FALSE]
    rownames(r) <- NULL
    r
  }
  cls <- shift(d$class)
  if (!is.null(cls)) names(cls)[1] <- "class"
  sup <- NULL
  if (length(superclasses)) {
    map <- unlist(lapply(names(superclasses), function(s)
      stats::setNames(rep(s, length(superclasses[[s]])), unlist(superclasses[[s]]))))
    sk <- unname(map[d$class]); sk[is.na(sk)] <- "Unassigned"
    sup <- shift(sk, skip = "Unassigned")
    if (!is.null(sup)) names(sup)[1] <- "superclass"
  }
  list(classes = cls, superclasses = sup)
}
