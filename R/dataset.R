#' Build the analysis dataset
#'
#' Reads the data and the sample sheet named in the configuration, matches
#' study samples to the sample sheet, and returns a `SummarizedExperiment` with
#' metabolites in rows and study samples in columns.
#'
#' Pooled QCs and blanks are kept aside in the metadata for the quality
#' estimates in [qc_feature_quality()]. For a WebIDQ export they are recognised
#' by sample type; for a generic table by optional sample-sheet columns.
#' Calculated indicators (WebIDQ) are kept as a separate `SummarizedExperiment`
#' in `metadata(se)$indicators`, because they are functions of the measured
#' metabolites and pooling them would double-count the same evidence.
#'
#' @param cfg A validated configuration list.
#' @return A `SummarizedExperiment` with assays `conc` (linear
#'   concentrations, non-detections `NA`), `detected` (logical) and, for
#'   WebIDQ input, `status`.
#' @export
build_dataset <- function(cfg) {
  inp <- cfg$input
  x <- if (inp$format == "webidq")
    read_webidq(inp$data, inp$sheet %||% "Conc", inp$webidq, inp$zero_is_missing) else
    read_generic_table(inp$data, inp$generic$samples_in, inp$generic$id_column,
                       inp$generic$class_column, inp$sheet, inp$zero_is_missing, inp$is_log2)
  if (isTRUE(inp$is_log2) && inp$format == "webidq") {
    x$values <- 2^x$values
    log_msg("Input declared as log2; values back-transformed to the linear scale.")
  }
  x$features <- .apply_feature_annotation(x$features, inp$feature_annotation)

  sc <- inp$sample_column
  d <- cfg$design
  covs <- unlist(d$covariates)
  if ("batch" %in% covs) {
    log_msg("'batch' in design.covariates is handled by design.adjust_batch; removed from the ",
            "covariate list.")
    covs <- setdiff(covs, "batch")
  }
  reserved <- intersect(covs, c("sample", "sample_id", "order", "well", "group", "pair", "block"))
  if (length(reserved))
    stop("Covariate name(s) reserved by the package: ", paste(reserved, collapse = ", "),
         ". Rename the sample-sheet column(s).", call. = FALSE)
  ss <- read_sample_sheet(inp$sample_sheet, c(sc, d$group_column, d$pair_column, d$block,
                                              inp$generic$batch_column))
  need <- unique(c(sc, d$group_column, d$pair_column, d$block, covs))
  miss <- setdiff(need, names(ss))
  if (length(miss))
    stop("Column(s) not in the sample sheet: ", paste(miss, collapse = ", "),
         ". Columns present: ", paste(names(ss), collapse = ", "), call. = FALSE)
  ss[[sc]] <- as.character(ss[[sc]])
  if (anyDuplicated(ss[[sc]]))
    stop("Repeated sample IDs in the sample sheet: ",
         paste(utils::head(unique(ss[[sc]][duplicated(ss[[sc]])]), 5), collapse = ", "),
         call. = FALSE)

  inj <- x$injections
  if (inp$format == "generic") {
    g <- inp$generic
    flag <- function(col) {
      if (is.null(col)) return(rep(FALSE, nrow(inj)))
      if (!col %in% names(ss)) stop("Sample-sheet column '", col, "' not found.", call. = FALSE)
      v <- tolower(as.character(ss[[col]][match(inj$label, ss[[sc]])]))
      !is.na(v) & v %in% c("true", "yes", "y", "1", "qc", "blank")
    }
    is_qc <- flag(g$qc_column); is_blank <- flag(g$blank_column)
    inj$sample_type[is_qc] <- "QC"; inj$sample_type[is_blank] <- "Blank"
    if (!is.null(g$batch_column)) {
      if (!g$batch_column %in% names(ss))
        stop("Sample-sheet column '", g$batch_column, "' not found.", call. = FALSE)
      inj$batch <- as.character(ss[[g$batch_column]][match(inj$label, ss[[sc]])])
    }
    study_types <- "Sample"; qc_types <- "QC"; blank_types <- "Blank"
  } else {
    study_types <- unlist(inp$webidq$study_types)
    qc_types <- unlist(inp$webidq$qc_types); blank_types <- unlist(inp$webidq$blank_types)
  }

  acct <- list(c("Injections in the input", nrow(inj)))
  is_study <- inj$sample_type %in% study_types
  acct <- c(acct, list(c("  pooled QC injections", sum(inj$sample_type %in% qc_types)),
                       c("  blank injections", sum(inj$sample_type %in% blank_types)),
                       c("  other non-study injections",
                         sum(!is_study & !inj$sample_type %in% c(qc_types, blank_types))),
                       c("Study-sample injections", sum(is_study))))
  st <- inj[is_study, , drop = FALSE]
  in_sheet <- st$label %in% ss[[sc]]
  if (!any(in_sheet))
    stop("No study sample matches the sample sheet column '", sc, "'. Example labels in the ",
         "data: ", paste(utils::head(unique(st$label), 5), collapse = ", "), call. = FALSE)
  if (any(!in_sheet)) {
    ex <- unique(st$label[!in_sheet])
    log_msg(sum(!in_sheet), " study injection(s) with ", length(ex), " label(s) not in the sample ",
            "sheet were excluded (e.g. ", paste(utils::head(ex, 5), collapse = ", "), ").")
    acct <- c(acct, list(c("  excluded: label not in sample sheet", -sum(!in_sheet))))
  }
  st <- st[in_sheet, , drop = FALSE]
  absent <- setdiff(ss[[sc]], st$label)
  if (length(absent))
    log_msg("WARNING: ", length(absent), " sample-sheet ID(s) have no matching study injection: ",
            paste(utils::head(absent, 5), collapse = ", "), if (length(absent) > 5) ", ...")

  # annotation and completeness
  ann <- ss[match(st$label, ss[[sc]]), , drop = FALSE]
  grp <- as.character(ann[[d$group_column]])
  incomplete <- is.na(grp) | !nzchar(grp)
  for (k in c(d$pair_column, d$block, covs))
    incomplete <- incomplete | is.na(ann[[k]]) | !nzchar(as.character(ann[[k]]))
  if (any(incomplete)) {
    if (d$incomplete_annotation == "error")
      stop(sum(incomplete), " sample(s) have blank group/design annotations: ",
           paste(utils::head(unique(st$label[incomplete]), 5), collapse = ", "), call. = FALSE)
    log_msg(sum(incomplete), " injection(s) with blank group/design annotation dropped.")
    acct <- c(acct, list(c("  excluded: blank annotation", -sum(incomplete))))
    st <- st[!incomplete, , drop = FALSE]; ann <- ann[!incomplete, , drop = FALSE]
  }

  vals <- x$values[st$key, , drop = FALSE]
  det <- x$detected[st$key, , drop = FALSE]
  sta <- if (!is.null(x$status)) x$status[st$key, , drop = FALSE] else NULL

  # replicate injections of one sample-sheet ID
  dup_ids <- unique(st$label[duplicated(st$label)])
  replicate_sets <- NULL
  if (length(dup_ids)) {
    pol <- inp$replicates
    log_msg(length(dup_ids), " sample ID(s) were injected more than once (e.g. ",
            paste(utils::head(dup_ids, 3), collapse = ", "), "); replicates = '", pol, "'.")
    replicate_sets <- split(st$key[st$label %in% dup_ids], st$label[st$label %in% dup_ids])
    if (pol == "error")
      stop("Sample IDs injected more than once: ", paste(utils::head(dup_ids, 5), collapse = ", "),
           ". Set input.replicates to keep, average or first.", call. = FALSE)
    if (pol %in% c("first", "average")) {
      first <- !duplicated(st$label)
      if (pol == "average") {
        lv <- log2(vals); lv[!is.finite(lv)] <- NA_real_
        for (id in dup_ids) {
          r <- which(st$label == id)
          m <- colMeans(lv[r, , drop = FALSE], na.rm = TRUE)
          m[is.nan(m)] <- NA_real_
          vals[r[1], ] <- 2^m
          det[r[1], ] <- colSums(det[r, , drop = FALSE]) > 0
          if (!is.null(sta)) sta[r[1], ] <- ""
        }
      }
      acct <- c(acct, list(c(paste0("  replicate injections merged (", pol, ")"), -sum(!first))))
      st <- st[first, , drop = FALSE]; ann <- ann[first, , drop = FALSE]
      vals <- vals[first, , drop = FALSE]; det <- det[first, , drop = FALSE]
      if (!is.null(sta)) sta <- sta[first, , drop = FALSE]
    } else if (is.null(d$pair_column) && is.null(d$block))
      log_msg("WARNING: replicate injections are kept as separate samples but neither ",
              "design.pair_column nor design.block is set, so they are treated as independent. ",
              "Consider design.block: ", sc, ".")
  }
  acct <- c(acct, list(c("Samples analysed", nrow(st))))

  cd <- data.frame(sample = st$key, sample_id = st$label, batch = st$batch, order = st$order,
                   well = st$well, stringsAsFactors = FALSE)
  extra <- setdiff(names(ann), c(sc, names(cd), "group", "pair", "block"))
  for (k in extra) cd[[k]] <- ann[[k]]
  if (!is.null(inp$generic$batch_column) && inp$format == "generic")
    cd$batch <- as.character(ann[[inp$generic$batch_column]])
  grp_raw <- as.character(ann[[d$group_column]])
  lv <- unique(grp_raw)
  ctrl <- d$control %||% sort(lv)[1]
  if (!ctrl %in% lv)
    stop("Control group '", ctrl, "' not found in column '", d$group_column, "'. Groups present: ",
         paste(sort(lv), collapse = ", "), call. = FALSE)
  cd$group <- factor(grp_raw, levels = c(ctrl, setdiff(sort(lv), ctrl)))
  small <- table(cd$group) < d$min_group_size
  if (any(small))
    stop("Group(s) with fewer than ", d$min_group_size, " samples: ",
         paste(names(small)[small], collapse = ", "), call. = FALSE)
  if (!is.null(d$pair_column)) cd$pair <- as.character(ann[[d$pair_column]])
  if (!is.null(d$block)) cd$block <- as.character(ann[[d$block]])
  rownames(cd) <- cd$sample
  log_msg("Samples: ", nrow(cd), " (", paste(sprintf("%s %d", levels(cd$group),
                                                     as.integer(table(cd$group))), collapse = ", "),
          "); control = ", ctrl,
          if (!is.null(d$pair_column)) paste0("; ", length(unique(cd$pair)), " subjects"),
          if (length(unique(stats::na.omit(cd$batch))) > 1)
            paste0("; batches: ", .fmt_tab(cd$batch)), ".")

  fa <- x$features
  meas <- fa$measured
  mk <- function(cols) {
    a <- list(conc = t(vals[, cols, drop = FALSE]), detected = t(det[, cols, drop = FALSE]))
    if (!is.null(sta)) a$status <- t(sta[, cols, drop = FALSE])
    rd <- fa[cols, , drop = FALSE]; rownames(rd) <- rd$feature
    SummarizedExperiment::SummarizedExperiment(assays = a,
                                               colData = S4Vectors::DataFrame(cd, check.names = FALSE),
                                               rowData = S4Vectors::DataFrame(rd))
  }
  se <- mk(which(meas))
  qc_inj <- inj[inj$sample_type %in% qc_types, , drop = FALSE]
  bl_inj <- inj[inj$sample_type %in% blank_types, , drop = FALSE]
  md <- list(
    format = inp$format,
    qc = list(values = x$values[qc_inj$key, fa$feature[meas], drop = FALSE],
              batch = qc_inj$batch, order = qc_inj$order),
    blanks = x$values[bl_inj$key, fa$feature[meas], drop = FALSE],
    lod = if (!is.null(x$lod)) x$lod[fa$feature[meas], , drop = FALSE] else NULL,
    replicate_sets = replicate_sets,
    accounting = data.frame(step = vapply(acct, `[`, "", 1),
                            n = as.integer(vapply(acct, `[`, "", 2)), stringsAsFactors = FALSE),
    indicators = NULL)
  if (any(!meas) && isTRUE(inp$webidq$include_indicators) && inp$format == "webidq")
    md$indicators <- mk(which(!meas))
  S4Vectors::metadata(se) <- md
  se
}

.apply_feature_annotation <- function(fa, path) {
  fa$kegg <- NA_character_; fa$hmdb <- NA_character_
  if (is.null(path)) return(fa)
  a <- .read_table(path)
  names(a) <- tolower(names(a))
  if (!"feature" %in% names(a))
    stop("The feature annotation file needs a 'feature' column.", call. = FALSE)
  m <- match(fa$feature, trimws(a$feature))
  for (k in intersect(c("class", "kegg", "hmdb"), names(a))) {
    v <- trimws(as.character(a[[k]][m]))
    v[!is.na(v) & !nzchar(v)] <- NA_character_
    fa[[k]] <- ifelse(is.na(v), fa[[k]], v)
  }
  log_msg("Feature annotation: ", sum(!is.na(m)), " of ", nrow(fa), " features matched in ",
          basename(path), ".")
  fa
}
