#' Map metabolite names to database identifiers
#'
#' Sends cleaned metabolite names to the MetaboAnalyst compound-mapping web
#' service and returns the HMDB, KEGG, PubChem and ChEBI identifiers it
#' matches. Names are cleaned first: kit shorthand is expanded through
#' `synonyms` (see [default_name_synonyms()]), a trailing parenthetical and a
#' leading "Total" are removed. Requires \pkg{httr2} and network access; on
#' failure it logs the reason and returns `NULL`.
#'
#' Only metabolite names are sent; no sample data.
#'
#' @param names Metabolite names as they appear in the data.
#' @param synonyms Named list of kit name -> name to send.
#' @param url Service URL.
#' @param batch Names per request.
#' @return A data frame (`feature`, `query`, `match`, `hmdb`, `kegg`,
#'   `pubchem`, `chebi`) or `NULL`.
#' @export
map_compounds <- function(names, synonyms = default_name_synonyms(),
                          url = "https://rest.xialab.ca/api/mapcompounds", batch = 200) {
  .need("httr2", "for compound identifier mapping")
  syn <- unlist(synonyms)
  q <- trimws(as.character(names))
  q <- ifelse(q %in% names(syn), unname(syn[q]), q)
  q <- trimws(gsub("^Total\\s+", "", gsub("\\s*\\(.*?\\)\\s*$", "", q)))
  uq <- unique(q)
  chunks <- split(uq, ceiling(seq_along(uq) / batch))
  res <- list()
  for (i in seq_along(chunks)) {
    r <- tryCatch(
      httr2::request(url) |>
        httr2::req_headers("content-type" = "application/json") |>
        httr2::req_body_json(list(queryList = paste(chunks[[i]], collapse = ";"),
                                  inputType = "name"), auto_unbox = TRUE) |>
        httr2::req_timeout(120) |>
        httr2::req_retry(max_tries = 3, backoff = function(k) min(30, 2^k)) |>
        httr2::req_perform() |> httr2::resp_body_json(),
      error = function(e) { log_msg("Compound mapping request failed: ", conditionMessage(e)); NULL })
    if (is.null(r)) next
    flat <- function(f) {
      v <- r[[f]]
      if (is.null(v)) return(rep(NA_character_, length(chunks[[i]])))
      v <- vapply(v, function(z) if (is.null(z) || !nzchar(as.character(z)) ||
                                     toupper(as.character(z)) %in% c("NA", "NULL", "-"))
        NA_character_ else as.character(z), character(1))
      length(v) <- length(chunks[[i]]); v
    }
    res[[i]] <- data.frame(query = chunks[[i]], match = flat("Match"), hmdb = flat("HMDB"),
                           kegg = flat("KEGG"), pubchem = flat("PubChem"), chebi = flat("ChEBI"),
                           stringsAsFactors = FALSE)
  }
  if (!length(res)) return(NULL)
  map <- do.call(rbind, res)
  out <- cbind(feature = names, map[match(q, map$query), , drop = FALSE])
  rownames(out) <- NULL
  log_msg("Compound mapping: ", sum(!is.na(out$kegg)), " of ", length(names),
          " metabolites have a KEGG identifier, ", sum(!is.na(out$hmdb)), " an HMDB identifier.")
  out
}

#' KEGG pathway definitions
#'
#' Downloads the compound-to-pathway links and the pathway names for one
#' organism from the KEGG REST service and keeps only pathways that exist in
#' that organism. The result is cached as an `.rds` file in `cache_dir`.
#' KEGG data are free for academic use; see the KEGG terms of use for other
#' uses.
#'
#' @param organism KEGG organism code (e.g. `"hsa"`, `"mmu"`).
#' @param cache_dir Folder for the cache file, or `NULL` for no cache.
#' @param base_url KEGG REST base URL.
#' @return A list with `sets` (named list: pathway ID -> KEGG compound IDs)
#'   and `names` (pathway ID -> name), or `NULL` if unavailable.
#' @export
kegg_pathway_sets <- function(organism = "hsa", cache_dir = NULL,
                              base_url = "https://rest.kegg.jp") {
  cache <- if (!is.null(cache_dir)) file.path(cache_dir, paste0("kegg_pathways_", organism, ".rds"))
  if (!is.null(cache) && file.exists(cache)) {
    x <- tryCatch(readRDS(cache), error = function(e) NULL)
    if (!is.null(x)) { log_msg("KEGG pathway definitions loaded from cache."); return(x) }
  }
  .need("httr2", "to download KEGG pathway definitions")
  get <- function(u) tryCatch(
    httr2::request(u) |> httr2::req_timeout(60) |>
      httr2::req_retry(max_tries = 3, backoff = function(i) min(20, 2^i)) |>
      httr2::req_perform() |> httr2::resp_body_string(),
    error = function(e) { log_msg("KEGG request failed (", u, "): ", conditionMessage(e)); NULL })
  link <- get(paste0(base_url, "/link/pathway/compound"))
  nm <- get(paste0(base_url, "/list/pathway/", organism))
  if (is.null(link) || is.null(nm)) return(NULL)
  lk <- utils::read.delim(text = link, header = FALSE, stringsAsFactors = FALSE,
                          col.names = c("cpd", "path"))
  lk$cpd <- sub("^cpd:", "", lk$cpd)
  lk$path <- sub("^path:map", organism, lk$path)
  pn <- utils::read.delim(text = nm, header = FALSE, stringsAsFactors = FALSE, quote = "",
                          col.names = c("path", "name"))
  pn$path <- sub("^path:", "", pn$path)
  pn$name <- sub("\\s+-\\s+[A-Z][a-z]+ [a-z]+( \\(.*\\))?$", "", pn$name)
  lk <- lk[lk$path %in% pn$path, , drop = FALSE]
  out <- list(sets = split(lk$cpd, lk$path), names = stats::setNames(pn$name, pn$path),
              organism = organism, retrieved = format(Sys.Date()))
  if (!is.null(cache)) tryCatch(saveRDS(out, cache), error = function(e) NULL)
  log_msg("KEGG: ", length(out$sets), " ", organism, " pathways covering ",
          length(unique(lk$cpd)), " compounds.")
  out
}

#' KEGG pathway over-representation
#'
#' Hypergeometric test of whether a pathway contains more of the hit
#' compounds than expected. The background is the set of measured
#' metabolites that carry a KEGG identifier, not the whole KEGG database:
#' testing against the database would report enrichment for whatever the
#' assay panel happens to cover well.
#'
#' @param hits KEGG compound IDs of the hit metabolites.
#' @param background KEGG compound IDs of all tested metabolites.
#' @param sets Result of [kegg_pathway_sets()].
#' @param min_set_size Minimum background compounds in a pathway.
#' @param min_hits Minimum mapped hits to run the test.
#' @param p_adjust Multiple-testing method.
#' @return A data frame, or `NULL` when there are too few hits.
#' @export
kegg_ora <- function(hits, background, sets, min_set_size = 3, min_hits = 3, p_adjust = "BH") {
  bg <- unique(background[!is.na(background) & nzchar(background)])
  hit <- unique(intersect(hits, bg))
  if (length(hit) < min_hits) return(NULL)
  rows <- lapply(names(sets$sets), function(p) {
    ins <- intersect(sets$sets[[p]], bg)
    if (length(ins) < min_set_size) return(NULL)
    k <- length(intersect(ins, hit))
    data.frame(pathway = unname(sets$names[p]) %||% p, kegg_id = p, hits = k,
               set_size = length(ins),
               expected = round(length(hit) * length(ins) / length(bg), 2),
               P.Value = stats::phyper(k - 1, length(ins), length(bg) - length(ins), length(hit),
                                       lower.tail = FALSE),
               hit_compounds = paste(intersect(ins, hit), collapse = ";"),
               stringsAsFactors = FALSE)
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  d <- do.call(rbind, rows)
  d <- d[d$hits > 0, , drop = FALSE]
  if (!nrow(d)) return(NULL)
  d$adj.P.Val <- stats::p.adjust(d$P.Value, method = p_adjust)
  d$background <- length(bg); d$n_hits <- length(hit)
  d <- d[order(d$P.Value), , drop = FALSE]
  rownames(d) <- NULL
  d
}

#' Pathway analysis for every comparison
#'
#' Resolves KEGG identifiers (from the `kegg` column of the feature
#' annotation, otherwise through [map_compounds()] when `id_mapping =
#' "metaboanalyst"`), excludes lipid-species classes, which do not map to
#' compound databases (see [default_lipid_classes()]), and runs [kegg_ora()]
#' on the significant metabolites of each comparison. Comparisons with fewer
#' than `min_hits` mapped significant metabolites are reported as such
#' rather than tested on a ranked list.
#'
#' @param tables Named list of tables from [run_de()].
#' @param se The analysed `SummarizedExperiment`.
#' @param opts The `pathway` section of the configuration.
#' @param p_adjust Multiple-testing method.
#' @return A list with `mapping`, `results` (named list of data frames) and
#'   `status` (named character vector).
#' @export
run_pathway <- function(tables, se, opts = default_config()$pathway, p_adjust = "BH") {
  rd <- as.data.frame(SummarizedExperiment::rowData(se))
  pool <- rd[!rd$class %in% unlist(opts$exclude_classes), , drop = FALSE]
  log_msg("Pathway-eligible metabolites: ", nrow(pool), " (", nrow(rd) - nrow(pool),
          " lipid-species features excluded; they are covered by the class tests).")
  status <- stats::setNames(rep("not run", length(tables)), names(tables))
  kegg <- stats::setNames(pool$kegg, pool$feature)
  mapping <- NULL
  if (any(is.na(kegg)) && opts$id_mapping == "metaboanalyst") {
    mapping <- map_compounds(pool$feature[is.na(kegg)], opts$name_synonyms, opts$map_url,
                             opts$map_batch)
    if (!is.null(mapping)) kegg[mapping$feature] <- mapping$kegg
  }
  if (sum(!is.na(kegg)) < 10) {
    status[] <- "skipped: fewer than 10 metabolites with a KEGG identifier"
    log_msg("Pathway analysis ", status[1], ".")
    return(list(mapping = mapping, results = list(), status = status))
  }
  sets <- kegg_pathway_sets(opts$organism, opts$cache_dir, opts$kegg_url)
  if (is.null(sets)) {
    status[] <- "skipped: KEGG pathway definitions could not be retrieved"
    return(list(mapping = mapping, results = list(), status = status))
  }
  results <- list()
  for (nm in names(tables)) {
    t <- tables[[nm]]
    t <- t[t$feature %in% names(kegg) & !is.na(t$P.Value), , drop = FALSE]
    bgk <- kegg[t$feature]
    hk <- kegg[t$feature[t$significant]]
    r <- kegg_ora(hk, bgk, sets, opts$min_set_size, opts$min_hits, p_adjust)
    if (is.null(r)) {
      status[nm] <- paste0("skipped: ", sum(!is.na(hk)), " significant metabolite(s) with a KEGG ",
                           "identifier (", opts$min_hits, " needed)")
    } else {
      results[[nm]] <- r
      status[nm] <- sprintf("%d pathway(s) tested, %d at adjusted p < 0.05", nrow(r),
                            sum(r$adj.P.Val < 0.05))
    }
    log_msg("[", nm, "] KEGG ORA: ", status[nm], ".")
  }
  list(mapping = mapping, results = results, status = status)
}
