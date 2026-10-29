#' PCA plot
#'
#' Principal components of the complete-matrix assay after Pareto (or other)
#' scaling, coloured by group and shaped by batch when there is more than one.
#'
#' @param se A `SummarizedExperiment` after [pp_impute()].
#' @param assay Assay to use (`"imputed"` by default).
#' @param scaling Passed to [pp_scale()].
#' @return A `ggplot` object.
#' @export
plot_pca <- function(se, assay = "imputed", scaling = "pareto") {
  .need("ggplot2", "for plots")
  m <- SummarizedExperiment::assay(se, assay)
  m <- m[stats::complete.cases(m), , drop = FALSE]
  if (nrow(m) < 3) stop("Fewer than 3 complete metabolites for PCA.", call. = FALSE)
  pc <- stats::prcomp(t(pp_scale(m, scaling)), center = FALSE)
  ve <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
  d <- data.frame(PC1 = pc$x[, 1], PC2 = pc$x[, 2], group = se$group,
                  batch = ifelse(is.na(se$batch), "n/a", se$batch))
  aes_shape <- if (length(unique(d$batch)) > 1) ggplot2::aes(shape = .data$batch) else NULL
  ggplot2::ggplot(d, ggplot2::aes(.data$PC1, .data$PC2, colour = .data$group)) +
    ggplot2::geom_point(size = 2.4, alpha = 0.85) + aes_shape +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
                  colour = "Group", shape = "Batch",
                  title = sprintf("PCA, %d metabolites, %s scaling", nrow(m), scaling))
}

#' Volcano plot
#'
#' log2 fold change against -log10 adjusted p-value, so the horizontal line
#' sits at the significance threshold and a highlighted point is exactly a
#' significant one.
#'
#' @param tab A table from [run_de()].
#' @param title Plot title.
#' @param adj_p_cutoff,log2fc_cutoff Thresholds drawn as lines.
#' @param label_n Number of top significant metabolites to label.
#' @param subtitle Optional subtitle.
#' @return A `ggplot` object.
#' @export
plot_volcano <- function(tab, title = "", adj_p_cutoff = 0.05, log2fc_cutoff = 1,
                         label_n = 15, subtitle = NULL) {
  .need("ggplot2", "for plots")
  d <- tab[!is.na(tab$adj.P.Val) & !is.na(tab$logFC), , drop = FALSE]
  d$y <- -log10(pmax(d$adj.P.Val, 1e-300))
  d$call <- ifelse(d$significant, ifelse(d$logFC > 0, "Higher", "Lower"), "n.s.")
  p <- ggplot2::ggplot(d, ggplot2::aes(.data$logFC, .data$y, colour = .data$call)) +
    ggplot2::geom_point(size = 1.4, alpha = 0.8) +
    ggplot2::geom_hline(yintercept = -log10(adj_p_cutoff), linetype = 2, colour = "grey50") +
    ggplot2::geom_vline(xintercept = c(-1, 1) * log2fc_cutoff, linetype = 2, colour = "grey50") +
    ggplot2::scale_colour_manual(values = c(Higher = "#D7263D", Lower = "#2C7FB8",
                                            n.s. = "grey70"), name = NULL) +
    ggplot2::theme_bw(base_size = 11) +
    ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted p", title = title,
                  subtitle = subtitle)
  lab <- utils::head(d[d$significant, , drop = FALSE], label_n)
  if (nrow(lab) && requireNamespace("ggrepel", quietly = TRUE))
    p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = .data$feature),
                                      size = 2.6, max.overlaps = Inf, show.legend = FALSE)
  p
}

#' Chemical-class fold-change plot
#'
#' Every tested member of each class plotted by log2 fold change, classes
#' ordered by the block-shift p-value from [run_class_shift()].
#'
#' @param tab A table from [run_de()].
#' @param classes The `classes` element of a [run_class_shift()] result.
#' @param log2fc_cutoff Threshold drawn as dashed lines.
#' @param title Plot title.
#' @return A `ggplot` object.
#' @export
plot_class_shift <- function(tab, classes, log2fc_cutoff = 1, title = "") {
  .need("ggplot2", "for plots")
  d <- tab[!is.na(tab$logFC) & tab$class %in% classes$class, , drop = FALSE]
  d$class <- factor(d$class, levels = rev(classes$class))
  ggplot2::ggplot(d, ggplot2::aes(.data$class, .data$logFC)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60") +
    ggplot2::geom_hline(yintercept = c(-1, 1) * log2fc_cutoff, linetype = 2, colour = "grey70") +
    ggplot2::geom_boxplot(outlier.shape = NA, fill = "grey93", width = 0.6) +
    ggplot2::geom_jitter(ggplot2::aes(colour = .data$P.Value < 0.05), width = 0.15, size = 1,
                         alpha = 0.8) +
    ggplot2::scale_colour_manual(values = c(`TRUE` = "#D7263D", `FALSE` = "grey55"),
                                 name = "unadjusted p < 0.05") +
    ggplot2::coord_flip() + ggplot2::theme_bw(base_size = 11) +
    ggplot2::theme(legend.position = "bottom") +
    ggplot2::labs(x = NULL, y = "log2 fold change", title = title)
}

utils::globalVariables(".data")
