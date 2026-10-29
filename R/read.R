#' Read a Biocrates WebIDQ concentration export
#'
#' Reads the wide "Conc" sheet exported by WebIDQ. The layout is detected
#' rather than assumed:
#' \itemize{
#'   \item row 1 holds the sample-annotation headers, then metabolite names in
#'     value/status pairs (every value column is followed by
#'     `"<name> Status"`). Pairing tolerates irregular whitespace in the
#'     headers, which real exports contain.
#'   \item row 2 holds the chemical class of each metabolite. The annotation
#'     column whose row-2 entry reads `"Class"` marks the end of the sample
#'     annotation block and labels the header rows below it.
#'   \item the header block lists `LOD (calc.)`, `LOD (from OP)` and `OP` rows
#'     per plate. A metabolite populated on an OP row was measured by that
#'     assay; a feature populated on no OP row is a calculated indicator
#'     (a ratio or sum of measured metabolites).
#'   \item every remaining row with a sample type is one injection.
#' }
#'
#' Detection is defined from the status column, not from the presence of a
#' number: WebIDQ reports a value even below the limit of detection. Values
#' with an analytical-failure status are always set to `NA`; values with a
#' non-detection status are set to `NA` when `blank_nondetect_values` is
#' `TRUE` (the default), because those numbers are extrapolations.
#'
#' The WebIDQ "Sample identification" column is a per-plate position index
#' that restarts on every plate, so it is not used as a key. Each injection is
#' keyed by its label, batch and well (`label__batch_wWell`), and uniqueness
#' is checked.
#'
#' @param path Path to the `.xlsx` export.
#' @param sheet Sheet name (default `"Conc"`).
#' @param opts The `input$webidq` section of the configuration (see
#'   [default_config()]); the defaults are used when `NULL`.
#' @param zero_is_missing Treat an exact zero as a non-detection.
#' @return A list with `values` and `status` (injections x features),
#'   `detected` (logical), `features` (data frame: feature, class, assay,
#'   measured), `injections` (data frame of injection annotations, one row per
#'   injection, `key` unique) and `lod` (features x plates, or `NULL`).
#' @export
read_webidq <- function(path, sheet = "Conc", opts = NULL, zero_is_missing = TRUE) {
  .need("readxl", "to read WebIDQ .xlsx exports")
  o <- utils::modifyList(default_config()$input$webidq, opts %||% list())
  if (!file.exists(path)) stop("WebIDQ export not found: ", path, call. = FALSE)
  log_msg("Reading WebIDQ export ", basename(path), " (sheet '", sheet, "') ...")
  raw <- suppressMessages(readxl::read_excel(path, sheet = sheet, col_names = FALSE,
                                             col_types = "text", .name_repair = "minimal"))
  raw <- as.data.frame(raw, stringsAsFactors = FALSE)
  if (nrow(raw) < 4) stop("The sheet has fewer than 4 rows; not a WebIDQ export.", call. = FALSE)
  hdr <- as.character(unlist(raw[1, ], use.names = FALSE)); hdr[is.na(hdr)] <- ""
  cls <- as.character(unlist(raw[2, ], use.names = FALSE)); cls[is.na(cls)] <- ""

  label_col <- which(trimws(cls) == "Class")
  if (length(label_col) != 1)
    stop("Could not find exactly one row-2 cell reading 'Class', which marks the end of the ",
         "sample-annotation block in a WebIDQ export (found ", length(label_col), ").",
         call. = FALSE)

  # value / status pairing on whitespace-normalised names
  nws <- function(x) gsub("\\s+", " ", trimws(x))
  val_cols <- integer(0); sta_cols <- integer(0); feat <- character(0)
  loose <- character(0); skipped <- 0L
  i <- label_col + 1L
  while (i <= ncol(raw)) {
    h <- nws(hdr[i])
    if (!nzchar(h)) { i <- i + 1L; next }
    nxt <- if (i < ncol(raw)) hdr[i + 1L] else ""
    if (grepl("\\bStatus$", nws(nxt)) && identical(nws(sub("\\s*Status$", "", nws(nxt))), h)) {
      if (!identical(trimws(nxt), paste0(trimws(hdr[i]), " Status"))) loose <- c(loose, h)
      val_cols <- c(val_cols, i); sta_cols <- c(sta_cols, i + 1L); feat <- c(feat, h)
      i <- i + 2L
    } else { skipped <- skipped + 1L; i <- i + 1L }
  }
  if (length(feat) < 2)
    stop("Fewer than 2 value/status column pairs were found. Expected every metabolite column ",
         "to be followed by a column headed '<metabolite> Status'.", call. = FALSE)
  if (anyDuplicated(feat))
    stop("Duplicated metabolite names in the export: ",
         paste(utils::head(unique(feat[duplicated(feat)]), 5), collapse = ", "), call. = FALSE)
  log_msg("Paired ", length(feat), " value/status columns",
          if (length(loose)) paste0(" (", length(loose), " after normalising header whitespace)"),
          if (skipped) paste0("; ", skipped, " unpaired column(s) skipped"), ".")

  lbl <- trimws(as.character(raw[[label_col]])); lbl[is.na(lbl)] <- ""
  lod_rows <- which(startsWith(lbl, "LOD (calc.)"))
  lodop_rows <- which(startsWith(lbl, "LOD (from OP)"))
  op_rows <- which(startsWith(lbl, "OP "))
  assay <- vapply(val_cols, function(j) {
    v <- trimws(as.character(raw[op_rows, j])); v <- v[!is.na(v) & nzchar(v)]
    if (length(v)) v[1] else NA_character_
  }, character(1))
  measured <- !is.na(assay)
  if (!length(op_rows)) {
    log_msg("No OP rows in the header block: every feature is treated as measured.")
    measured[] <- TRUE
  }
  features <- data.frame(feature = feat, class = trimws(cls[val_cols]), assay = assay,
                         measured = measured, stringsAsFactors = FALSE)
  features$class[!nzchar(features$class)] <- NA_character_
  features$class_export <- features$class
  if (isTRUE(o$split_merged_classes)) {
    features$class <- refine_classes(features$feature, features$class)
    moved <- sum(features$class != features$class_export, na.rm = TRUE)
    if (moved)
      log_msg("Chemical classes refined by name prefix: ", moved, " metabolite(s) moved from ",
              "merged export labels (e.g. lyso species out of the diacyl classes); ",
              length(unique(stats::na.omit(features$class))), " classes in place of ",
              length(unique(stats::na.omit(features$class_export))), ".")
  }
  log_msg("Measured metabolites: ", sum(measured), "; calculated indicators: ", sum(!measured), ".")

  lod <- NULL
  if (length(lod_rows)) {
    lod <- suppressWarnings(vapply(lod_rows, function(r)
      as.numeric(unlist(raw[r, val_cols], use.names = FALSE)), numeric(length(feat))))
    lod <- matrix(lod, nrow = length(feat))
    dimnames(lod) <- list(feat, trimws(sub("\\s*\\[.*\\]$", "", sub("^LOD \\(calc\\.\\)", "",
                                                                     lbl[lod_rows]))))
  }

  find_col <- function(nm, required = TRUE) {
    j <- which(tolower(trimws(hdr[seq_len(label_col)])) == tolower(nm))
    if (!length(j)) {
      if (required) stop("Annotation column '", nm, "' not found in the WebIDQ header. Set ",
                         "input.webidq.*_column to the header used in your export.", call. = FALSE)
      return(NA_integer_)
    }
    j[1]
  }
  c_type <- find_col(o$type_column); c_lab <- find_col(o$label_column)
  c_bat <- find_col(o$batch_column, FALSE); c_well <- find_col(o$well_column, FALSE)
  c_ord <- find_col(o$order_column, FALSE)
  hdr_end <- max(c(2L, lod_rows, lodop_rows, op_rows))
  rows <- if (hdr_end < nrow(raw)) (hdr_end + 1L):nrow(raw) else integer(0)
  st <- trimws(as.character(raw[rows, c_type]))
  rows <- rows[!is.na(st) & nzchar(st)]
  if (!length(rows)) stop("No injection rows found below the header block.", call. = FALSE)
  getc <- function(j) if (is.na(j)) rep(NA_character_, length(rows)) else
    trimws(as.character(unlist(raw[rows, j], use.names = FALSE)))
  inj <- data.frame(row = rows, sample_type = getc(c_type), label = getc(c_lab),
                    batch = getc(c_bat), well = getc(c_well), measured_at = getc(c_ord),
                    stringsAsFactors = FALSE)
  ren <- unlist(o$batch_rename)
  if (length(ren)) {
    hit <- inj$batch %in% names(ren)
    inj$batch[hit] <- unname(ren[inj$batch[hit]])
  }
  inj$order <- .parse_order(inj$measured_at)
  base <- ifelse(!is.na(inj$label) & nzchar(inj$label), inj$label,
                 paste0(gsub("[^A-Za-z0-9]", "", inj$sample_type), "-", seq_along(rows)))
  key <- paste0(base, "__", gsub("[^A-Za-z0-9]", "", ifelse(is.na(inj$batch), "", inj$batch)),
                ifelse(!is.na(inj$well) & nzchar(inj$well), paste0("_w", inj$well), ""))
  key <- gsub("\\s+", "", key)
  if (anyDuplicated(key)) {
    log_msg("WARNING: ", sum(duplicated(key)), " injection(s) share a label, batch and well; ",
            "suffixes added. Check the export for duplicated rows.")
    key <- make.unique(key, sep = "_r")
  }
  inj$key <- key
  log_msg("Injections: ", nrow(inj), " (", .fmt_tab(inj$sample_type), ").")

  values <- suppressWarnings(matrix(as.numeric(as.matrix(raw[rows, val_cols])),
                                    nrow = length(rows)))
  status <- as.matrix(raw[rows, sta_cols]); storage.mode(status) <- "character"
  status[is.na(status)] <- ""; status <- trimws(status)
  dimnames(values) <- dimnames(status) <- list(key, feat)

  known <- unlist(c(o$status_valid, o$status_semi, o$status_nondetect, o$status_failed))
  unknown <- setdiff(unique(status[nzchar(status)]), known)
  if (length(unknown))
    log_msg("WARNING: status value(s) not classified in the configuration, treated as ",
            "non-detections: ", paste(shQuote(unknown), collapse = ", "), ".")
  detected <- status %in% unlist(o$status_valid)
  if (isTRUE(o$count_semi_as_detected)) detected <- detected | status %in% unlist(o$status_semi)
  detected <- matrix(detected, nrow(status), dimnames = dimnames(status))
  failed <- status %in% unlist(o$status_failed)
  nd <- status %in% unlist(o$status_nondetect)
  values[failed] <- NA_real_
  if (isTRUE(o$blank_nondetect_values)) values[nd] <- NA_real_
  # calculated indicators are arithmetic on measured values; their own status
  # cells are not a detection record, so a finite positive value counts
  ind <- !features$measured
  if (any(ind)) detected[, ind] <- is.finite(values[, ind]) & values[, ind] > 0
  if (isTRUE(zero_is_missing)) {
    z <- !is.na(values) & values == 0
    values[z] <- NA_real_; detected[z] <- FALSE
  }
  log_msg("Set to NA: ", sum(failed), " analytical failure(s)",
          if (isTRUE(o$blank_nondetect_values)) paste0(", ", sum(nd), " non-detection(s)"), ".")
  list(values = values, status = status, detected = detected, features = features,
       injections = inj, lod = lod)
}

#' Split merged chemical classes by metabolite name
#'
#' WebIDQ exports can label lysophospholipids with their diacyl parent class
#' and pool hexosylceramide and sphingoid-base-phosphate species under one
#' label. Lysophospholipids are phospholipase A2 products that can move
#' opposite to their diacyl parents, so merged classes can cancel in a
#' block-shift test. The metabolite names carry the distinction, so classes are
#' reassigned by name prefix: `LPC`, `LPE`, `LPA`, `LPG`, `LPI`, `LPS`, `Hex`,
#' `Hex2Cer`, `Hex3Cer` and `SPBP`. Other names keep their class.
#'
#' @param names Metabolite names.
#' @param classes Classes as exported.
#' @return The refined classes.
#' @export
#' @examples
#' refine_classes(c("LPC 16:0", "PC 34:1", "Hex2Cer 18:1;O2/16:0"),
#'                c("Phosphatidylcholines", "Phosphatidylcholines", "Glycosylceramides"))
refine_classes <- function(names, classes) {
  p <- sub("^([A-Za-z0-9]+).*$", "\\1", trimws(names))
  map <- c(LPC = "Lysophosphatidylcholines", LPE = "Lysophosphatidylethanolamines",
           LPA = "Lysophosphatidic Acids", LPG = "Lysophosphatidylglycerols",
           LPI = "Lysophosphatidylinositols", LPS = "Lysophosphatidylserines",
           Hex = "Hexosylceramides", Hex2Cer = "Dihexosylceramides",
           Hex3Cer = "Trihexosylceramides", SPBP = "Sphingoid Base Phosphates")
  out <- classes
  hit <- p %in% names(map)
  out[hit] <- unname(map[p[hit]])
  out
}

# Measurement times as numbers for ordering; NA when unparseable.
.parse_order <- function(x) {
  if (all(is.na(x))) return(rep(NA_real_, length(x)))
  num <- suppressWarnings(as.numeric(x))
  if (sum(!is.na(num)) >= 0.8 * sum(!is.na(x))) return(num)
  fmts <- c("%Y-%m-%d %H:%M:%S", "%Y-%m-%d %H:%M", "%d.%m.%Y %H:%M:%S", "%d.%m.%Y %H:%M",
            "%m/%d/%Y %H:%M:%S", "%m/%d/%Y %H:%M", "%d/%m/%Y %H:%M")
  for (f in fmts) {
    t <- as.numeric(as.POSIXct(x, format = f, tz = "UTC"))
    if (sum(!is.na(t)) >= 0.8 * sum(!is.na(x))) return(t)
  }
  rep(NA_real_, length(x))
}

#' Read a generic concentration table
#'
#' A CSV, TSV or Excel table of concentrations, either one row per metabolite
#' (`samples_in = "columns"`, sample IDs as column headers) or one row per
#' sample (`samples_in = "rows"`, metabolite names as column headers). Every
#' finite, positive value counts as a detection.
#'
#' @param path Path to the table.
#' @param samples_in `"columns"` or `"rows"`.
#' @param id_column Column holding metabolite names (`samples_in = "columns"`)
#'   or sample IDs (`"rows"`); the first column when `NULL`.
#' @param class_column Optional column holding the chemical class
#'   (`samples_in = "columns"` only).
#' @param sheet Excel sheet, if an Excel file.
#' @param zero_is_missing Treat an exact zero as a non-detection.
#' @param is_log2 Values are log2; they are back-transformed before zeros and
#'   detection are evaluated.
#' @return A list in the same shape as [read_webidq()], with every injection
#'   of sample type `"Sample"` and `status`/`lod` empty.
#' @export
read_generic_table <- function(path, samples_in = "columns", id_column = NULL,
                               class_column = NULL, sheet = NULL, zero_is_missing = TRUE,
                               is_log2 = FALSE) {
  d <- .read_table(path, sheet)
  idc <- id_column %||% names(d)[1]
  if (!idc %in% names(d)) stop("Column '", idc, "' not found in ", basename(path), call. = FALSE)
  ids <- trimws(as.character(d[[idc]]))
  if (anyDuplicated(ids))
    stop("Duplicated IDs in column '", idc, "': ",
         paste(utils::head(unique(ids[duplicated(ids)]), 5), collapse = ", "), call. = FALSE)
  num_cols <- setdiff(names(d), c(idc, class_column))
  m <- suppressWarnings(sapply(d[num_cols], function(v) as.numeric(as.character(v))))
  m <- matrix(m, nrow = nrow(d), dimnames = list(ids, num_cols))
  if (samples_in == "columns") {
    cls <- if (!is.null(class_column)) trimws(as.character(d[[class_column]])) else
      rep(NA_character_, nrow(d))
    m <- t(m)
  } else {
    if (!is.null(class_column))
      log_msg("input.generic.class_column is ignored when samples are in rows; supply classes ",
              "through input.feature_annotation.")
    cls <- rep(NA_character_, ncol(m))
  }
  if (isTRUE(is_log2)) {
    m <- 2^m
    log_msg("Input declared as log2; values back-transformed to the linear scale.")
  }
  if (isTRUE(zero_is_missing)) m[!is.na(m) & m == 0] <- NA_real_
  detected <- is.finite(m) & m > 0
  log_msg("Read ", nrow(m), " samples x ", ncol(m), " metabolites from ", basename(path), ".")
  feats <- colnames(m)
  list(values = m, status = NULL, detected = detected,
       features = data.frame(feature = feats, class = cls, assay = NA_character_,
                             measured = TRUE, class_export = cls, stringsAsFactors = FALSE),
       injections = data.frame(row = seq_len(nrow(m)), sample_type = "Sample",
                               label = rownames(m), batch = NA_character_, well = NA_character_,
                               measured_at = NA_character_, order = NA_real_,
                               key = rownames(m), stringsAsFactors = FALSE),
       lod = NULL)
}

.read_table <- function(path, sheet = NULL, text = FALSE) {
  if (!file.exists(path)) stop("File not found: ", path, call. = FALSE)
  ext <- tolower(tools::file_ext(path))
  d <- if (ext %in% c("xlsx", "xls")) {
    .need("readxl", "to read Excel files")
    as.data.frame(readxl::read_excel(path, sheet = sheet %||% 1, .name_repair = "minimal",
                                     col_types = if (text) "text" else NULL),
                  stringsAsFactors = FALSE)
  } else utils::read.delim(path, sep = if (ext == "csv") "," else "\t", check.names = FALSE,
                           stringsAsFactors = FALSE, na.strings = c("", "NA", "NaN"),
                           strip.white = TRUE, colClasses = if (text) "character" else NA)
  names(d) <- trimws(names(d))
  d
}

#' Read a sample sheet
#'
#' One row per sample, with a column of sample IDs and any number of design
#' columns (group, subject, batch, covariates). CSV, TSV or Excel.
#'
#' Every column is read as text, so IDs such as `007` or `1.10` are kept as
#' written; columns other than `text_columns` that are entirely numeric are
#' then converted to numbers (for numeric covariates).
#'
#' @param path Path to the sample sheet.
#' @param text_columns Columns always kept as text (IDs, groups, subjects).
#' @return A data frame.
#' @export
read_sample_sheet <- function(path, text_columns = character(0)) {
  d <- .read_table(path, text = TRUE)
  for (k in names(d)) {
    v <- trimws(as.character(d[[k]])); v[!is.na(v) & !nzchar(v)] <- NA_character_
    d[[k]] <- if (k %in% text_columns) v else utils::type.convert(v, as.is = TRUE)
  }
  d
}

#' Write a sample-sheet template from a WebIDQ export
#'
#' Lists every study-sample label in the export, with the batch(es) it was
#' measured in and how many injections carry it, and empty `group` and
#' `subject` columns to fill in. Use it as the starting point for
#' `input$sample_sheet`.
#'
#' @param data Path to the WebIDQ export.
#' @param path Where to write the CSV.
#' @param sheet Sheet name.
#' @param opts The `input$webidq` configuration section, or `NULL` for defaults.
#' @return The template data frame, invisibly.
#' @export
write_sample_template <- function(data, path = "samples.csv", sheet = "Conc", opts = NULL) {
  o <- utils::modifyList(default_config()$input$webidq, opts %||% list())
  x <- read_webidq(data, sheet, o)
  inj <- x$injections[x$injections$sample_type %in% unlist(o$study_types), ]
  if (!nrow(inj)) stop("No injections of the study sample type(s) ",
                       paste(unlist(o$study_types), collapse = ", "), ".", call. = FALSE)
  agg <- lapply(split(inj, inj$label), function(d)
    data.frame(sample_id = d$label[1], batches = paste(sort(unique(d$batch)), collapse = "|"),
               injections = nrow(d), group = "", subject = "", stringsAsFactors = FALSE))
  tmpl <- do.call(rbind, agg)
  rownames(tmpl) <- NULL
  utils::write.csv(tmpl, path, row.names = FALSE)
  log_msg("Sample template with ", nrow(tmpl), " labels written to ", path,
          ". Fill in group (and subject for paired designs); delete rows to exclude samples.")
  invisible(tmpl)
}
