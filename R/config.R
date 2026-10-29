#' Default analysis configuration
#'
#' Every option the pipeline understands, with its default. A YAML file read by
#' [read_config()] only needs to contain the values that differ from these.
#'
#' The main choices:
#' \describe{
#'   \item{`input$format`}{`"webidq"` (Biocrates WebIDQ concentration export,
#'     values and status columns) or `"generic"` (a plain concentration
#'     table).}
#'   \item{`design$group_column`, `design$control`}{Which sample-sheet column
#'     defines the groups, and which level is the control (reference).}
#'   \item{`design$pair_column`}{A sample-sheet column naming the subject a
#'     sample came from. When set, each comparison is paired within subject:
#'     only subjects contributing both groups enter it, and each subject is its
#'     own control.}
#'   \item{`design$block`}{A column for repeated measures in an unpaired model
#'     (for example several regions of one tumour); handled with
#'     `limma::duplicateCorrelation()`.}
#'   \item{`statistics$method`}{`"limma"`, `"paired_t"` or `"welch"`; see
#'     [run_de()].}
#'   \item{`preprocessing$imputation$method`}{`"halfmin"`, `"lod"`, `"knn"`
#'     or `"none"`; see [pp_impute()]. Imputed values never feed a test unless
#'     `use_for_de` is set.}
#'   \item{`ai$enabled`}{`"auto"` (use AI only if an API key is set), `TRUE`
#'     or `FALSE`; see [ai_interpret()].}
#' }
#'
#' @return A nested list.
#' @export
#' @examples
#' str(default_config(), max.level = 1)
default_config <- function() {
  list(
    study = list(
      title       = "Metabolomics analysis",
      description = "",        # free text; used in the AI prompt
      sample_type = "",        # free text, e.g. "brain tissue", "plasma"
      platform    = ""         # free text, e.g. "Biocrates MxP Quant 1000, SCIEX QTRAP 6500+"
    ),
    input = list(
      data          = NULL,      # WebIDQ .xlsx export or a generic CSV/TSV/XLSX table
      format        = "webidq",  # webidq | generic
      sheet         = NULL,      # Excel sheet; NULL = "Conc" for webidq, first sheet otherwise
      sample_sheet  = NULL,      # CSV/TSV/XLSX, one row per sample
      sample_column = "sample_id",
      feature_annotation = NULL, # optional CSV: feature, class, kegg, hmdb (overrides the export)
      is_log2       = FALSE,
      zero_is_missing = TRUE,
      replicates    = "keep",    # a sample-sheet ID matching several injections:
                                 # keep | average | first | error
      webidq = list(
        label_column  = "Sample description",   # matched against the sample sheet
        type_column   = "Sample type",
        batch_column  = "Submission name",
        well_column   = "Well position",
        order_column  = "Measurement time",
        study_types   = list("Sample"),
        qc_types      = list("QC Level 2"),
        blank_types   = list("Blank", "Zero Sample"),
        status_valid     = list("Valid", "> ULOQ"),
        status_semi      = list("< LLOQ"),
        status_nondetect = list("< LOD", "< threshold"),
        status_failed    = list("No intercept", "ISTD out of range"),
        count_semi_as_detected = TRUE,
        blank_nondetect_values = TRUE,
        include_indicators     = TRUE,  # test WebIDQ calculated indicators as a separate family
        split_merged_classes   = TRUE,  # LPC/LPE/.../Hex2Cer/SPBP get their own class (refine_classes())
        batch_rename  = list()          # e.g. {"SubmissionName_Plate2": "Batch2"}
      ),
      generic = list(
        samples_in    = "columns",  # columns: one row per metabolite | rows: one row per sample
        id_column     = NULL,       # metabolite names (columns) or sample IDs (rows); NULL = first column
        class_column  = NULL,       # optional, samples_in = columns only
        batch_column  = NULL,       # sample-sheet column holding the batch
        qc_column     = NULL,       # sample-sheet column marking pooled QCs (TRUE/yes/QC)
        blank_column  = NULL        # sample-sheet column marking blanks
      )
    ),
    output = list(dir = "results"),
    design = list(
      group_column          = "group",
      control               = NULL,       # reference level of group_column
      comparisons           = "all_vs_control",
      pair_column           = NULL,       # subject ID for paired comparisons
      block                 = NULL,       # repeated-measures ID for unpaired models
      covariates            = list(),     # sample-sheet columns to adjust for
      adjust_batch          = TRUE,       # add batch as a covariate in unpaired models
      incomplete_annotation = "drop",     # drop | error
      min_group_size        = 2
    ),
    quality = list(
      qc_min_injections     = 3,          # per batch, for a pooled-QC CV
      drift_rho_flag        = 0.4,        # |Spearman rho| vs injection order flagged as drift
      replicate_min_shared  = 30          # shared detections needed to compare two replicates
    ),
    preprocessing = list(
      filter = list(
        detection_fraction = 0.5,         # detected in at least this fraction of ONE group
        qc_cv              = TRUE,
        max_qc_cv          = 30,          # percent
        blank              = TRUE,
        min_blank_ratio    = 3            # study-sample median / blank median
      ),
      normalization = "none",             # none | median | quantile | pqn
      imputation = list(
        method     = "halfmin",           # halfmin | lod | knn | none
        knn_k      = 10,
        use_for_de = FALSE                # TRUE tests the imputed matrix (not recommended)
      ),
      scaling = "pareto"                  # multivariate views only: pareto | auto | none
    ),
    statistics = list(
      method              = "limma",      # limma | paired_t | welch
      limma_trend         = TRUE,
      limma_robust        = TRUE,
      p_adjust            = "BH",         # any method accepted by stats::p.adjust
      adj_p_cutoff        = 0.05,
      log2fc_cutoff       = 1,            # two-fold
      min_valid_per_group = 2,            # unpaired: values needed in each group
      min_pairs           = 3,            # paired: subjects with a value in both groups
      batch_aligned_sensitivity = TRUE    # paired: repeat on pairs that share a batch
    ),
    detection = list(                     # presence/absence (see run_detection())
      enabled = TRUE,
      test    = "auto"                    # auto (McNemar when paired, else Fisher) | fisher | mcnemar
    ),
    classes = list(                       # chemical-class block-shift tests (see run_class_shift())
      enabled     = TRUE,
      min_size    = 5,
      superclasses = default_superclasses()
    ),
    pathway = list(                       # KEGG over-representation (see run_pathway())
      enabled         = TRUE,
      id_mapping      = "metaboanalyst",  # metaboanalyst | none (use a kegg column only)
      organism        = "hsa",
      min_set_size    = 3,
      min_hits        = 3,
      exclude_classes = default_lipid_classes(),
      name_synonyms   = default_name_synonyms(),
      cache_dir       = NULL,             # NULL = the output folder
      map_url         = "https://rest.xialab.ca/api/mapcompounds",
      kegg_url        = "https://rest.kegg.jp",
      map_batch       = 200
    ),
    ai = list(
      enabled     = "auto",               # auto | TRUE | FALSE
      key_env     = "ANTHROPIC_API_KEY",  # environment variable holding the key
      model       = "claude-opus-5-5",
      max_tokens  = 16000,
      web_search  = FALSE,
      search_tool = "web_search_20260318",
      max_uses    = 20,
      max_turns   = 8,
      api_url     = "https://api.anthropic.com/v1/messages",
      api_version = "2023-06-01"
    )
  )
}

#' Default chemical super-class mapping
#'
#' Biocrates chemical classes grouped into coarser super-classes, used by
#' [run_class_shift()] for a second, higher-level block-shift test. The mapping
#' is declared explicitly so the grouping is auditable; override it in the
#' configuration (`classes$superclasses`) for other platforms.
#'
#' @return A named list: super-class -> character vector of classes.
#' @export
default_superclasses <- function() {
  list(
    Glycerophospholipids = c("Phosphatidylcholines", "Phosphatidylethanolamines",
                             "Phosphatidylglycerols", "Phosphatidylinositols",
                             "Phosphatidylserines", "Phosphatidic Acids"),
    Lysophospholipids    = c("Lysophosphatidylcholines", "Lysophosphatidylethanolamines",
                             "Lysophosphatidic Acids", "Lysophosphatidylglycerols",
                             "Lysophosphatidylinositols", "Lysophosphatidylserines"),
    Glycerolipids        = c("Triacylglycerols", "Diacylglycerols", "Monoacylglycerols"),
    Sphingolipids        = c("Ceramides", "Dihydroceramides", "Glycosylceramides",
                             "Hexosylceramides", "Dihexosylceramides", "Trihexosylceramides",
                             "Sphingomyelins", "Sphingoid Bases", "Sphingoid Base Phosphates"),
    SterolLipids         = c("Cholesterol Esters"),
    FattyAcyls           = c("Fatty Acids", "Acylcarnitines", "Dicarboxylic Acids"),
    AminoAcidsRelated    = c("Aminoacids", "Aminoacids Related", "Biogenic Amines",
                             "Polyamines", "Indoles Derivatives"),
    Nucleotides          = c("Nucleobases", "Nucleobases Related", "Nucleotides"),
    OtherPolar           = c("Organic acids", "Carboxylic Acids", "Tricarboxylic Acids",
                             "Sugars", "Phenolic Acids", "Bile Acids", "Catechols",
                             "Cresols", "Hormones", "Vitamins & Cofactors",
                             "Pyridinecarboxylic acids", "Alkaloids", "Amine Oxides",
                             "Phenoxy Compounds")
  )
}

#' Lipid classes excluded from pathway analysis by default
#'
#' Individual lipid species ("PC aa C34:1", "TG 16:0_33:1") do not resolve to
#' compound database identifiers or appear as pathway members, so passing them
#' to a pathway test would silently drop them. They are excluded by class name
#' and analysed at class level instead ([run_class_shift()]).
#'
#' @return A character vector of class names.
#' @export
default_lipid_classes <- function() {
  c("Triacylglycerols", "Diacylglycerols", "Monoacylglycerols",
    "Phosphatidylcholines", "Phosphatidylethanolamines", "Phosphatidylglycerols",
    "Phosphatidylinositols", "Phosphatidylserines", "Phosphatidic Acids",
    "Cholesterol Esters", "Ceramides", "Dihydroceramides", "Glycosylceramides",
    "Sphingomyelins")
}

#' Default metabolite name synonyms for identifier mapping
#'
#' Biocrates uses three-letter amino-acid codes and its own shorthand. These are
#' expanded before names are sent to the compound-mapping service. Extend the
#' list in the configuration (`pathway$name_synonyms`).
#'
#' @return A named list: kit name -> name sent for mapping.
#' @export
default_name_synonyms <- function() {
  list(
    "Ala" = "L-Alanine", "Arg" = "L-Arginine", "Asn" = "L-Asparagine",
    "Asp" = "L-Aspartic acid", "Cit" = "Citrulline", "Gln" = "L-Glutamine",
    "Glu" = "L-Glutamic acid", "Gly" = "Glycine", "His" = "L-Histidine",
    "Ile" = "L-Isoleucine", "Leu" = "L-Leucine", "Lys" = "L-Lysine",
    "Met" = "L-Methionine", "Orn" = "Ornithine", "Phe" = "L-Phenylalanine",
    "Pro" = "L-Proline", "Ser" = "L-Serine", "Thr" = "L-Threonine",
    "Trp" = "L-Tryptophan", "Tyr" = "L-Tyrosine", "Val" = "L-Valine",
    "C0" = "L-Carnitine", "C2" = "Acetylcarnitine", "C3" = "Propionylcarnitine",
    "t4-OH-Pro" = "Hydroxyproline", "c4-OH-Pro" = "Hydroxyproline",
    "Ac-Orn" = "N-Acetylornithine", "Total DMA" = "Dimethylamine",
    "DOPA" = "L-Dopa", "Kynurenine" = "L-Kynurenine",
    "Lac" = "Lactic acid", "Suc" = "Succinic acid", "AconAcid" = "cis-Aconitic acid",
    "AHCys" = "S-Adenosylhomocysteine", "HipAcid" = "Hippuric acid",
    "NeuAc" = "N-Acetylneuraminic acid"
  )
}

.choices <- list(
  format        = c("webidq", "generic"),
  replicates    = c("keep", "average", "first", "error"),
  samples_in    = c("columns", "rows"),
  incomplete    = c("drop", "error"),
  normalization = c("none", "median", "quantile", "pqn"),
  imputation    = c("halfmin", "lod", "knn", "none"),
  scaling       = c("pareto", "auto", "none"),
  stat_method   = c("limma", "paired_t", "welch"),
  detection     = c("auto", "fisher", "mcnemar"),
  id_mapping    = c("metaboanalyst", "none")
)

#' Read a YAML configuration
#'
#' Values in the file override [default_config()]; anything not given keeps its
#' default. Relative file paths are resolved against the YAML file's folder.
#'
#' @param path Path to a YAML file.
#' @return A validated configuration list.
#' @export
read_config <- function(path) {
  if (!file.exists(path)) stop("Config file not found: ", path, call. = FALSE)
  user <- yaml::read_yaml(path)
  cfg <- .merge_config(default_config(), user %||% list())
  base <- dirname(normalizePath(path))
  for (k in c("data", "sample_sheet", "feature_annotation"))
    if (!is.null(cfg$input[[k]])) cfg$input[[k]] <- .resolve_path(cfg$input[[k]], base)
  cfg$output$dir <- .resolve_path(cfg$output$dir, base)
  if (!is.null(cfg$pathway$cache_dir))
    cfg$pathway$cache_dir <- .resolve_path(cfg$pathway$cache_dir, base)
  validate_config(cfg)
}

# modifyList, except that a user-supplied list for a "map" option (super-classes,
# synonyms, batch renaming) REPLACES the default rather than merging into it, so
# a user can remove entries.
.merge_config <- function(def, user) {
  replace_keys <- c("superclasses", "name_synonyms", "batch_rename", "exclude_classes",
                    "comparisons", "covariates")
  for (k in names(user)) {
    if (k %in% replace_keys || !is.list(def[[k]]) || !is.list(user[[k]]) ||
        is.null(names(def[[k]])))
      def[k] <- list(user[[k]])
    else def[[k]] <- .merge_config(def[[k]], user[[k]])
  }
  def
}

#' Write a configuration to YAML
#'
#' @param cfg A configuration list.
#' @param path Output path.
#' @return `path`, invisibly.
#' @export
write_config <- function(cfg, path) {
  yaml::write_yaml(cfg, path)
  invisible(path)
}

#' Check a configuration
#'
#' Checks option values against the allowed choices. Checks that depend on the
#' data (does the control level exist?) happen in [build_dataset()].
#'
#' @param cfg A configuration list.
#' @return `cfg`, invisibly; stops on an invalid value.
#' @export
validate_config <- function(cfg) {
  chk <- function(value, allowed, name) {
    if (length(value) != 1 || !as.character(value) %in% allowed)
      stop("Config '", name, "' is '", paste(value, collapse = ","),
           "'; must be one of: ", paste(allowed, collapse = ", "), call. = FALSE)
  }
  frac <- function(v, name) if (!is.numeric(v) || length(v) != 1 || v < 0 || v > 1)
    stop("Config '", name, "' must be a number between 0 and 1.", call. = FALSE)
  chk(cfg$input$format, .choices$format, "input.format")
  chk(cfg$input$replicates, .choices$replicates, "input.replicates")
  chk(cfg$input$generic$samples_in, .choices$samples_in, "input.generic.samples_in")
  chk(cfg$design$incomplete_annotation, .choices$incomplete, "design.incomplete_annotation")
  chk(cfg$preprocessing$normalization, .choices$normalization, "preprocessing.normalization")
  chk(cfg$preprocessing$imputation$method, .choices$imputation,
      "preprocessing.imputation.method")
  chk(cfg$preprocessing$scaling, .choices$scaling, "preprocessing.scaling")
  chk(cfg$statistics$method, .choices$stat_method, "statistics.method")
  chk(cfg$statistics$p_adjust, stats::p.adjust.methods, "statistics.p_adjust")
  chk(cfg$detection$test, .choices$detection, "detection.test")
  chk(cfg$pathway$id_mapping, .choices$id_mapping, "pathway.id_mapping")
  chk(tolower(as.character(cfg$ai$enabled)), c("auto", "true", "false"), "ai.enabled")
  frac(cfg$preprocessing$filter$detection_fraction, "preprocessing.filter.detection_fraction")
  frac(cfg$statistics$adj_p_cutoff, "statistics.adj_p_cutoff")
  if (!is.numeric(cfg$statistics$log2fc_cutoff) || cfg$statistics$log2fc_cutoff < 0)
    stop("statistics.log2fc_cutoff must be a non-negative log2 fold change.", call. = FALSE)
  if (cfg$statistics$min_valid_per_group < 2)
    stop("statistics.min_valid_per_group must be at least 2.", call. = FALSE)
  if (cfg$statistics$min_pairs < 2)
    stop("statistics.min_pairs must be at least 2.", call. = FALSE)
  if (cfg$statistics$method == "paired_t" && is.null(cfg$design$pair_column))
    stop("statistics.method 'paired_t' needs design.pair_column (the subject ID column).",
         call. = FALSE)
  if (cfg$detection$test == "mcnemar" && is.null(cfg$design$pair_column))
    stop("detection.test 'mcnemar' needs design.pair_column.", call. = FALSE)
  if (!is.null(cfg$design$pair_column) && !is.null(cfg$design$block))
    stop("Set design.pair_column (paired comparisons) or design.block (repeated measures in ",
         "an unpaired model), not both.", call. = FALSE)
  if (is.null(cfg$input$data))
    stop("input.data (path to the WebIDQ export or concentration table) is required.",
         call. = FALSE)
  if (is.null(cfg$input$sample_sheet))
    stop("input.sample_sheet is required. For a WebIDQ export, write_sample_template() ",
         "lists every sample label so you can fill in the groups.", call. = FALSE)
  invisible(cfg)
}
