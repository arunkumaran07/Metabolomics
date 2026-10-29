#' Simulate a targeted metabolomics dataset
#'
#' Writes a simulated dataset with known answers: a WebIDQ-layout workbook
#' (`format = "webidq"`, needs \pkg{openxlsx}) or a generic CSV, plus a sample
#' sheet, a `truth.csv` listing every planted effect and a `config.yml` ready
#' for [run_pipeline()]. No real samples are involved.
#'
#' The design is paired: each subject gives one sample per group, one subject
#' gives a second sample of the second group (multi-region sampling), and the
#' subjects are spread over batches with two subjects split across batches.
#' Planted effects:
#' \itemize{
#'   \item `changed`: a fraction of metabolites shifted by 1.3 to 2.5 log2
#'     units (either direction) in the second group;
#'   \item `class_shift`: every triacylglycerol shifted by 0.6 log2 units,
#'     below the two-fold cutoff individually but detectable as a class;
#'   \item `onoff`: three metabolites below the limit of detection in the
#'     first group;
#'   \item `qc_fail`: three metabolites with poor pooled-QC reproducibility;
#'   \item `blank_fail`: two metabolites present in the blanks.
#' }
#' In the WebIDQ format, one sample is injected again in a second batch
#' (a bridge sample), the "Sample identification" column restarts on every
#' plate, and the lysophosphatidylcholines carry the export label
#' "Phosphatidylcholines" so that [refine_classes()] is exercised.
#'
#' @param dir Output folder (created).
#' @param format `"webidq"` or `"generic"`.
#' @param n_subjects Number of subjects (at least 4).
#' @param groups Two group names; the first is the control.
#' @param n_batches Number of batches.
#' @param n_qc,n_blanks Pooled QC and blank injections per batch.
#' @param frac_changed Fraction of eligible metabolites with a planted change.
#' @param seed Random seed.
#' @return Path to the written `config.yml`, invisibly.
#' @export
#' @examples
#' cfg <- simulate_dataset(tempfile("sim"), format = "generic")
#' readLines(cfg)
simulate_dataset <- function(dir, format = "webidq", n_subjects = 10,
                             groups = c("Normal", "Tumour"), n_batches = 2, n_qc = 4,
                             n_blanks = 2, frac_changed = 0.15, seed = 42) {
  format <- match.arg(format, c("webidq", "generic"))
  if (n_subjects < 4) stop("n_subjects must be at least 4.", call. = FALSE)
  if (format == "webidq") .need("openxlsx", "to write the simulated WebIDQ workbook")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  withr_seed <- function(code) {
    old <- if (exists(".Random.seed", envir = globalenv())) get(".Random.seed", envir = globalenv())
    on.exit(if (is.null(old)) rm(".Random.seed", envir = globalenv()) else
      assign(".Random.seed", old, envir = globalenv()))
    set.seed(seed); force(code)
  }
  withr_seed(.simulate(dir, format, n_subjects, groups, n_batches, n_qc, n_blanks, frac_changed))
}

.sim_features <- function() {
  polar <- list(
    Aminoacids = c("Ala", "Arg", "Asn", "Asp", "Cit", "Gln", "Glu", "Gly", "His", "Ile", "Leu",
                   "Lys", "Met", "Orn", "Phe", "Pro", "Ser", "Thr", "Trp", "Tyr", "Val"),
    `Biogenic Amines` = c("Taurine", "Putrescine", "Spermidine", "Serotonin", "Kynurenine",
                          "GABA", "Creatinine", "Sarcosine"),
    Acylcarnitines = c("C0", "C2", "C3", "C4", "C5", "C8", "C10", "C12", "C14", "C16", "C18"),
    `Carboxylic Acids` = c("Lac", "Suc", "Citric acid", "Fumaric acid", "Malic acid",
                           "a-Ketoglutaric acid", "Pyruvic acid"),
    Nucleobases = c("Hypoxanthine", "Xanthine", "Uracil"))
  lip <- list(
    Phosphatidylcholines = paste0("PC aa C", c("32:0", "32:1", "34:1", "34:2", "34:3", "34:4",
                                               "36:1", "36:2", "36:3", "36:4", "36:5", "36:6",
                                               "38:3", "38:4", "38:5", "38:6", "40:4", "40:5",
                                               "40:6", "42:6")),
    Lysophosphatidylcholines = paste0("LPC ", c("16:0", "16:1", "18:0", "18:1", "18:2",
                                                "20:4")),
    Sphingomyelins = paste0("SM C", c("16:0", "16:1", "18:0", "18:1", "20:2", "22:3", "24:0",
                                      "24:1")),
    Triacylglycerols = paste0("TG ", c("16:0_32:1", "16:0_34:1", "16:0_34:2", "16:0_36:2",
                                       "16:1_34:1", "16:1_34:2", "17:0_34:1", "18:0_32:1",
                                       "18:0_34:1", "18:0_34:2", "18:1_32:1", "18:1_34:1",
                                       "18:1_34:2", "18:1_36:2", "18:2_32:1", "18:2_34:1",
                                       "18:2_34:2", "20:4_34:1", "20:4_36:2", "22:6_34:1")),
    Ceramides = paste0("Cer d18:1/", c("16:0", "18:0", "20:0", "22:0", "24:0", "24:1",
                                       "26:0", "26:1")),
    `Cholesterol Esters` = paste0("CE ", c("16:0", "16:1", "18:1", "18:2", "20:4", "22:6")))
  mk <- function(l, assay) data.frame(feature = unlist(l), class = rep(names(l), lengths(l)),
                                      assay = assay, stringsAsFactors = FALSE)
  rbind(mk(polar, "LC"), mk(lip, "FIA"))
}

.simulate <- function(dir, format, n_subjects, groups, n_batches, n_qc, n_blanks, frac_changed) {
  fa <- .sim_features(); p <- nrow(fa)
  subj <- sprintf("S%02d", seq_len(n_subjects))
  # samples: one per group per subject, plus a second region for subject 3
  smp <- data.frame(subject = rep(subj, each = 2), group = rep(groups, n_subjects),
                    stringsAsFactors = FALSE)
  smp$sample_id <- paste0(smp$subject, "-", substr(smp$group, 1, 1))
  extra <- data.frame(subject = subj[3], group = groups[2],
                      sample_id = paste0(subj[3], "-", substr(groups[2], 1, 1), "2"))
  smp <- rbind(smp, extra)
  bat <- paste0("Batch", seq_len(n_batches))
  sb <- stats::setNames(rep_len(bat, n_subjects), subj)
  smp$batch <- sb[smp$subject]
  # two subjects with their groups in different batches
  if (n_batches > 1) for (s in subj[c(2, 5)]) {
    w <- which(smp$subject == s & smp$group == groups[2])
    smp$batch[w] <- bat[(match(sb[s], bat) %% n_batches) + 1]
  }
  smp$sex <- rep(c("F", "M"), length.out = nrow(smp))[match(smp$subject, subj)]

  base <- stats::rnorm(p, 2, 1.8)
  subj_eff <- matrix(stats::rnorm(p * n_subjects, 0, 0.5), p, dimnames = list(NULL, subj))
  bat_eff <- matrix(stats::rnorm(p * n_batches, 0, 0.15), p, dimnames = list(NULL, bat))
  truth <- data.frame(feature = fa$feature, class = fa$class, type = "none", true_log2fc = 0,
                      stringsAsFactors = FALSE)
  polar_i <- which(fa$assay == "LC")
  onoff <- sample(polar_i, 3)
  qcfail <- sample(setdiff(polar_i, onoff), 3)
  blankfail <- sample(setdiff(polar_i, c(onoff, qcfail)), 2)
  tg <- which(fa$class == "Triacylglycerols")
  elig <- setdiff(seq_len(p), c(onoff, qcfail, blankfail, tg))
  ch <- sample(elig, round(frac_changed * length(elig)))
  eff <- numeric(p)
  eff[ch] <- stats::runif(length(ch), 1.3, 2.5) * sample(c(-1, 1), length(ch), replace = TRUE)
  eff[tg] <- 0.6
  truth$type[ch] <- "changed"; truth$type[tg] <- "class_shift"; truth$type[onoff] <- "onoff"
  truth$type[qcfail] <- "qc_fail"; truth$type[blankfail] <- "blank_fail"
  truth$true_log2fc <- eff
  truth$true_log2fc[onoff] <- NA_real_
  noise_sd <- rep(0.25, p); noise_sd[qcfail] <- 0.6

  lv <- sapply(seq_len(nrow(smp)), function(j) {
    x <- base + subj_eff[, smp$subject[j]] + bat_eff[, smp$batch[j]] +
      stats::rnorm(p, 0, noise_sd)
    if (smp$group[j] == groups[2]) x <- x + eff
    if (smp$group[j] == groups[1]) x[onoff] <- base[onoff] - 5
    x
  })
  lod <- 2^(base - 2.3)
  qc_lv <- lapply(bat, function(b) sapply(seq_len(n_qc), function(k)
    base + bat_eff[, b] + 0.5 * eff + stats::rnorm(p, 0, ifelse(seq_len(p) %in% qcfail, 1.0, 0.06))))
  bl_lv <- lapply(bat, function(b) sapply(seq_len(n_blanks), function(k) {
    x <- base - 6 + stats::rnorm(p, 0, 0.2)
    x[blankfail] <- base[blankfail] - 0.6 + stats::rnorm(length(blankfail), 0, 0.1)
    x
  }))

  # injections in run order per batch: blanks, QC, samples interleaved, QC
  inj <- list()
  for (bi in seq_along(bat)) {
    b <- bat[bi]
    s_idx <- which(smp$batch == b)
    rows <- c(lapply(seq_len(n_blanks), function(k) list(type = "Blank", label = "", lv = bl_lv[[bi]][, k])),
              lapply(seq_len(n_qc), function(k) list(type = "QC Level 2", label = "", lv = qc_lv[[bi]][, k])))
    rows <- c(rows, lapply(s_idx, function(j) list(type = "Sample", label = smp$sample_id[j],
                                                   lv = lv[, j])))
    if (format == "webidq" && bi == 2) {
      # bridge: the first sample of batch 1 injected again here
      j <- which(smp$batch == bat[1])[1]
      rows <- c(rows, list(list(type = "Sample", label = smp$sample_id[j],
                                lv = lv[, j] - bat_eff[, bat[1]] + bat_eff[, b] +
                                  stats::rnorm(p, 0, 0.1))))
    }
    for (k in seq_along(rows)) { rows[[k]]$batch <- b; rows[[k]]$pos <- k }
    inj <- c(inj, rows)
  }

  status_of <- function(v) {
    s <- ifelse(v < lod, "< LOD", ifelse(v < 1.5 * lod, "< LLOQ", "Valid"))
    s[stats::runif(length(v)) < 0.002] <- "No intercept"
    s
  }
  out <- list()
  ss <- smp[, c("sample_id", "group", "subject", "sex", "batch")]
  if (format == "webidq") {
    path <- file.path(dir, "webidq_export.xlsx")
    .write_sim_webidq(path, fa, inj, lod, bat, status_of)
    ss$batch <- NULL
    data_rel <- basename(path)
  } else {
    vals <- sapply(inj, function(r) {
      v <- 2^r$lv; s <- status_of(v); v[s %in% c("< LOD", "No intercept")] <- NA_real_; v })
    ids <- vapply(seq_along(inj), function(k) {
      r <- inj[[k]]
      if (r$type == "Sample") r$label else paste0(if (r$type == "Blank") "Blank" else "QC",
                                                  "_", r$batch, "_", r$pos)
    }, "")
    colnames(vals) <- ids
    tab <- data.frame(feature = fa$feature, class = fa$class, signif(vals, 5),
                      check.names = FALSE, stringsAsFactors = FALSE)
    utils::write.csv(tab, file.path(dir, "concentrations.csv"), row.names = FALSE, na = "")
    nons <- ids[vapply(inj, function(r) r$type != "Sample", logical(1))]
    ss$is_qc <- FALSE; ss$is_blank <- FALSE
    extra_rows <- data.frame(sample_id = nons, group = "", subject = "", sex = "",
                             batch = vapply(inj[match(nons, ids)], function(r) r$batch, ""),
                             is_qc = startsWith(nons, "QC"), is_blank = startsWith(nons, "Blank"),
                             stringsAsFactors = FALSE)
    ss <- rbind(ss, extra_rows)
    data_rel <- "concentrations.csv"
  }
  utils::write.csv(ss, file.path(dir, "samples.csv"), row.names = FALSE)
  utils::write.csv(truth, file.path(dir, "truth.csv"), row.names = FALSE)
  cfg <- list(
    study = list(title = "Simulated targeted metabolomics study",
                 description = "Simulated paired design with planted effects; no real samples.",
                 sample_type = "simulated tissue"),
    input = c(list(data = data_rel, format = format, sample_sheet = "samples.csv",
                   sample_column = "sample_id"),
              if (format == "generic") list(generic = list(samples_in = "columns",
                                                           id_column = "feature",
                                                           class_column = "class",
                                                           batch_column = "batch",
                                                           qc_column = "is_qc",
                                                           blank_column = "is_blank"))),
    output = list(dir = "results"),
    design = list(group_column = "group", control = groups[1], pair_column = "subject"),
    pathway = list(enabled = FALSE),
    ai = list(enabled = FALSE))
  cfg_path <- file.path(dir, "config.yml")
  yaml::write_yaml(cfg, cfg_path)
  invisible(cfg_path)
}

.write_sim_webidq <- function(path, fa, inj, lod, bat, status_of) {
  ann <- c("Plate bar code", "Sample type", "Sample identification", "Submission name",
           "Material", "Well position", "Measurement time", "Sample description",
           "Tissue factor [\u00b5l/mg]", "Info")
  na <- length(ann); p <- nrow(fa)
  # calculated indicators: arithmetic on measured values, populated on no OP row
  ind <- list(
    "Total PC" = function(v) sum(v[startsWith(fa$feature, "PC aa")]),
    "Total TG" = function(v) sum(v[startsWith(fa$feature, "TG ")]),
    "Total acylcarnitines" = function(v) sum(v[fa$class == "Acylcarnitines"]),
    "Gln/Glu" = function(v) v[fa$feature == "Gln"] / v[fa$feature == "Glu"],
    "C2/C0" = function(v) v[fa$feature == "C2"] / v[fa$feature == "C0"],
    "Kynurenine/Trp" = function(v) v[fa$feature == "Kynurenine"] / v[fa$feature == "Trp"])
  ni <- length(ind)
  ncol <- na + 2 * (p + ni)
  plates <- unlist(lapply(bat, function(b) paste0(b, "-", c("LC", "FIA"))))
  nhead <- 2 + 3 * length(plates)
  m <- matrix("", nhead + length(inj), ncol)
  m[1, seq_len(na)] <- ann
  vc <- na + 2 * seq_len(p) - 1
  m[1, vc] <- fa$feature
  m[1, vc + 1] <- paste(fa$feature, "Status")
  m[2, na] <- "Class"
  m[2, vc] <- ifelse(fa$class == "Lysophosphatidylcholines", "Phosphatidylcholines", fa$class)
  ic <- na + 2 * (p + seq_len(ni)) - 1
  m[1, ic] <- names(ind); m[1, ic + 1] <- paste(names(ind), "Status")
  m[2, ic] <- ifelse(grepl("/", names(ind)), "Ratios", "Sums")
  r <- 2
  for (kind in c("LOD (calc.)", "LOD (from OP)", "OP")) for (pl in plates) {
    r <- r + 1
    asy <- sub("^.*-", "", pl)
    m[r, na] <- if (kind == "OP") paste("OP", pl) else paste0(kind, " ", pl, " [uM]")
    on <- fa$assay == asy
    m[r, vc[on]] <- if (kind == "OP") asy else format(signif(lod[on], 4), scientific = FALSE)
  }
  t0 <- as.POSIXct("2026-01-12 09:00:00", tz = "UTC")
  for (k in seq_along(inj)) {
    x <- inj[[k]]; rr <- nhead + k
    v <- 2^x$lv; s <- status_of(v)
    iv <- vapply(ind, function(f) f(ifelse(s == "Valid" | s == "< LLOQ", v, 0)), numeric(1))
    m[rr, ic] <- format(signif(iv, 5), scientific = FALSE, trim = TRUE)
    m[rr, ic + 1] <- "Valid"
    v[s == "< LOD"] <- lod[s == "< LOD"] * stats::runif(sum(s == "< LOD"), 0.2, 0.9)
    bi <- match(x$batch, bat)
    m[rr, seq_len(na)] <- c(paste0("PL", bi), x$type, as.character(x$pos), x$batch,
                            if (x$type == "Sample") "Tissue" else "", as.character(x$pos),
                            format(t0 + 86400 * 30 * (bi - 1) + 900 * x$pos, "%Y-%m-%d %H:%M:%S"),
                            x$label, if (x$type == "Sample") "3" else "", "")
    m[rr, vc] <- format(signif(v, 5), scientific = FALSE, trim = TRUE)
    m[rr, vc + 1] <- s
  }
  wb <- openxlsx::createWorkbook()
  openxlsx::addWorksheet(wb, "Conc")
  openxlsx::writeData(wb, "Conc", as.data.frame(m, stringsAsFactors = FALSE), colNames = FALSE)
  openxlsx::saveWorkbook(wb, path, overwrite = TRUE)
}
