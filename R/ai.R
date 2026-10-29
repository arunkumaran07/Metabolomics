#' Is AI interpretation available?
#'
#' AI interpretation is optional. With `ai$enabled = "auto"` it runs only when
#' the API key environment variable (default `ANTHROPIC_API_KEY`) is set and
#' \pkg{httr2} is installed. The key is read from the environment and never
#' written to any output.
#'
#' @param cfg Configuration list.
#' @return A list with `use` (logical) and `reason`.
#' @export
ai_status <- function(cfg) {
  en <- tolower(as.character(cfg$ai$enabled))
  if (en == "false") return(list(use = FALSE, reason = "disabled in config"))
  has_key <- nzchar(Sys.getenv(cfg$ai$key_env))
  has_pkg <- requireNamespace("httr2", quietly = TRUE)
  if (has_key && has_pkg) return(list(use = TRUE, reason = "API key found"))
  why <- c(if (!has_key) paste0("no API key in ", cfg$ai$key_env),
           if (!has_pkg) "package httr2 not installed")
  if (en == "true")
    log_msg("WARNING: ai.enabled is TRUE but ", paste(why, collapse = " and "),
            "; skipping AI interpretation.")
  list(use = FALSE, reason = paste(why, collapse = "; "))
}

#' Interpret results with Claude (optional)
#'
#' Sends only summary statistics (group sizes, comparison counts, leading
#' metabolites, class and pathway results), never sample-level data, and asks
#' for a cautious interpretation. Guard statements are added when results are
#' null or underpowered so the text cannot over-claim. Review the output
#' before it goes into any report.
#'
#' @param res A list with elements `se`, `de`, and optionally `detection`,
#'   `classes` and `pathway`, as assembled by [run_pipeline()].
#' @param cfg Configuration list.
#' @param top_n Metabolites listed per comparison.
#' @return Markdown text, or `NULL` if AI is unavailable or the call failed.
#' @export
ai_interpret <- function(res, cfg, top_n = 15) {
  st <- ai_status(cfg)
  if (!st$use) { log_msg("AI interpretation skipped (", st$reason, ")."); return(NULL) }
  pr <- .ai_prompts(res, cfg, top_n)
  txt <- .call_claude(pr$system, pr$user, cfg$ai)
  if (is.null(txt) || !nzchar(txt)) return(NULL)
  paste0("> AI-generated interpretation (", cfg$ai$model, "). Review before use.\n\n", txt)
}

.ai_prompts <- function(res, cfg, top_n) {
  se <- res$se; de <- res$de; g <- se$group; s <- de$summary
  show <- function(x) paste(utils::capture.output(print(x, row.names = FALSE)), collapse = "\n")
  tops <- vapply(names(de$tables), function(nm) {
    t <- de$tables[[nm]]
    t <- utils::head(t[!is.na(t$adj.P.Val), , drop = FALSE], top_n)
    paste0(nm, ":\n", paste(sprintf("  %s [%s]: log2FC %.2f, adj.p %.2g%s", t$feature,
                                    ifelse(is.na(t$class), "class n/a", t$class), t$logFC,
                                    t$adj.P.Val, ifelse(t$significant, " *", "")),
                            collapse = "\n"))
  }, "")
  cls <- if (length(res$classes)) vapply(names(res$classes), function(nm) {
    c <- res$classes[[nm]]$classes
    if (is.null(c)) return(paste0(nm, ": not tested"))
    c <- utils::head(c, 8)
    paste0(nm, ":\n", paste(sprintf("  %s: n %d, median log2FC %.2f, adj.p %.2g", c$class,
                                    c$n_tested, c$median_logFC, c$adj.P.Val), collapse = "\n"))
  }, "") else "Not run."
  pw <- if (!is.null(res$pathway)) vapply(names(res$pathway$status), function(nm) {
    r <- res$pathway$results[[nm]]
    paste0(nm, " (", res$pathway$status[[nm]], ")",
           if (!is.null(r)) paste0(": ", paste(utils::head(r$pathway[r$adj.P.Val < 0.05], 6),
                                               collapse = "; ")) else "")
  }, "") else "Not run."
  guards <- character(0)
  if (sum(s$significant) == 0) guards <- c(guards,
    "No metabolite passed the significance thresholds in any comparison. This is a null result: do not describe any metabolite as increased or decreased, do not build a mechanistic narrative, and discuss power and effect size instead.")
  if (min(table(g)) < 4) guards <- c(guards,
    "At least one group has fewer than 4 samples; emphasise limited power.")
  if (identical(de$settings$assay, "imputed")) guards <- c(guards,
    "Tests were run on imputed values; note that imputation can inflate significance.")
  system <- paste(
    "You are an expert metabolomics and mass spectrometry scientist writing the",
    "interpretation section of an analysis report. Use only the numbers given.",
    "Never invent metabolites, values, pathways or citations. Distinguish clearly",
    "between statistically significant results (marked *) and leading but",
    "non-significant ones. A chemical class can shift as a block with no member",
    "individually significant; say so where it applies. Write plain scientific prose",
    "with three headed sections in Markdown: '## Summary', '## Interpretation',",
    "'## Limitations and next steps'.",
    if (isTRUE(cfg$ai$web_search)) "You may use web search to check metabolite biology; cite sources with DOI or PMID." else
      "Do not cite literature.")
  user <- paste0(
    "Study: ", cfg$study$title, "\n",
    if (nzchar(cfg$study$description)) paste0("Description: ", cfg$study$description, "\n"),
    if (nzchar(cfg$study$sample_type)) paste0("Sample type: ", cfg$study$sample_type, "\n"),
    if (nzchar(cfg$study$platform)) paste0("Platform: ", cfg$study$platform, "\n"),
    "Groups (n): ", paste(sprintf("%s (%d)", levels(g), as.integer(table(g))), collapse = ", "),
    "; control = ", levels(g)[1], "\n",
    if (!is.null(de$settings$pair)) paste0("Design: paired within ", de$settings$pair, "\n"),
    "Metabolites analysed: ", nrow(se), "\n",
    "Test: ", de$method, "; significant = ", significance_label(de$settings), "\n",
    "\nComparison summary:\n", show(s),
    "\n\nLeading metabolites per comparison (* = significant):\n", paste(tops, collapse = "\n\n"),
    "\n\nChemical-class block shifts:\n", paste(cls, collapse = "\n"),
    "\n\nKEGG pathway over-representation (polar metabolites only):\n", paste(pw, collapse = "\n"),
    if (!is.null(res$detection$summary)) paste0("\n\nPresence/absence tests:\n",
                                                show(res$detection$summary)) else "",
    if (length(guards)) paste0("\n\nCONSTRAINTS:\n- ", paste(guards, collapse = "\n- ")) else "")
  list(system = system, user = user)
}

.call_claude <- function(system, user, ai) {
  key <- Sys.getenv(ai$key_env)
  msgs <- list(list(role = "user", content = user))
  tools <- if (isTRUE(ai$web_search))
    list(list(type = ai$search_tool, name = "web_search", max_uses = ai$max_uses)) else NULL
  out <- character(0)
  for (turn in seq_len(ai$max_turns)) {
    body <- list(model = ai$model, max_tokens = ai$max_tokens, system = system, messages = msgs)
    if (!is.null(tools)) body$tools <- tools
    resp <- tryCatch(
      httr2::request(ai$api_url) |>
        httr2::req_headers("x-api-key" = key, "anthropic-version" = ai$api_version,
                           "content-type" = "application/json") |>
        httr2::req_body_json(body, auto_unbox = TRUE) |>
        httr2::req_timeout(900) |>
        httr2::req_retry(max_tries = 4, backoff = function(i) min(60, 2^i)) |>
        httr2::req_perform() |>
        httr2::resp_body_json(),
      error = function(e) { log_msg("AI request failed: ", conditionMessage(e)); NULL })
    if (is.null(resp)) break
    txt <- paste(vapply(resp$content, function(b)
      if (identical(b$type, "text")) b$text else "", character(1)), collapse = "")
    out <- c(out, txt)
    log_msg("AI turn ", turn, ": stop_reason = ", resp$stop_reason)
    if (!identical(resp$stop_reason, "pause_turn")) break
    msgs <- c(msgs, list(list(role = "assistant", content = resp$content)))
  }
  trimws(paste(out, collapse = ""))
}
