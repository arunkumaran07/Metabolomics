# sparcmetabolomics

[![R-CMD-check](https://github.com/arunkumaran07/SPARC_Metabolomics/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/arunkumaran07/SPARC_Metabolomics/actions/workflows/R-CMD-check.yaml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache_2.0-blue.svg)](LICENSE.md)

Downstream analysis of targeted quantitative metabolomics in R.
Point it at a Biocrates WebIDQ concentration export (or a plain concentration
table) plus a sample sheet; choose your options in one YAML file; get
quality-filtered differential-accumulation tables, presence/absence tests,
chemical-class shifts, KEGG pathway over-representation, plots and, optionally,
an AI-written interpretation.

Companion to [sparcproteomics](https://github.com/arunkumaran07/SPARC_proteomics),
with the same configuration style and design rules.

> Status: early development (0.1.0). See [NEWS.md](NEWS.md) for changes.

## What you can choose

| Option | Choices |
|---|---|
| Input format | `webidq` (Biocrates WebIDQ export, value + status columns), `generic` (CSV/TSV/XLSX, samples in rows or columns) |
| What counts as detected | WebIDQ status vocabulary is configurable; `< LLOQ` counted as detected or not |
| Design | paired within subject (`pair_column`), unpaired, or unpaired with repeated measures (`block`) |
| Control group | any level of your group column |
| Comparisons | every group vs control, all pairwise, or a list (`"Tumour vs Normal"`) |
| Repeat injections of one sample | keep as separate samples, average, keep first, or stop |
| Feature filter | within-group detection fraction, pooled-QC CV, blank ratio (each on/off) |
| Normalisation | none (default), median, quantile, PQN |
| Imputation (views only) | half-minimum (default), half-LOD from the WebIDQ header, kNN, none |
| Statistics | limma (paired with subject as fixed block, or unpaired with batch covariate / duplicateCorrelation), paired t-test, Welch t-test |
| Significance rule | adjusted p and a fold-change cutoff (default two-fold) |
| Presence/absence | exact McNemar (paired) or Fisher's exact test on detection status |
| Class level | Wilcoxon block-shift test per chemical class and super-class, after splitting merged export classes by name prefix |
| Calculated indicators | WebIDQ ratios and sums tested as a separate family with their own FDR |
| Pathways | KEGG over-representation against the measured background; identifiers from your annotation or the MetaboAnalyst mapping service |
| AI interpretation | auto (only if an API key is set), on, off |

## Install

```r
install.packages("remotes")
remotes::install_github("arunkumaran07/SPARC_Metabolomics")
# needed for WebIDQ .xlsx input and plots; optional extras
install.packages(c("readxl", "openxlsx", "ggplot2", "ggrepel", "httr2"))
BiocManager::install("impute")   # only for kNN imputation
```

## Quick start

```r
library(sparcmetabolomics)

# 1. try the bundled example (copied to ./sparc_example, results in ./sparc_example/results)
cfg <- example_data("webidq", "sparc_example")
res <- run_pipeline(cfg)
res$de$summary

# 2. your own WebIDQ export: list its samples, fill in group (and subject)
write_sample_template("my_export.xlsx", "samples.csv")
file.copy(system.file("extdata", "example_config.yml", package = "sparcmetabolomics"),
          "my_study.yml")
# edit my_study.yml (input, design), then
run_pipeline("my_study.yml")

# 3. or simulate any size of study with known answers
cfg <- simulate_dataset("demo", n_subjects = 20)
```

The sample sheet is a CSV with one row per sample: an ID column matched
against the WebIDQ "Sample description" (or the column/row names of a generic
table), a group column, a subject column for paired designs, and any
covariates. Labels in the export that are not in the sheet are excluded and
counted in `Sample_accounting.csv`.

## Design choices

- **Detection comes from the status, not from the number.** WebIDQ writes a
  value even below the limit of detection. Values flagged as non-detections are
  set missing (they are extrapolations), values flagged as analytical failures
  are always set missing, and every detection fraction is computed from status.
- **The WebIDQ "Sample identification" is not a key.** It is a position index
  that restarts on every plate, so the same number names different samples.
  Injections are keyed by label, batch and well, and uniqueness is checked.
- **Tests never see imputed values** by default. limma fits each metabolite on
  its observed values (Smyth 2004; Ritchie et al. 2015); imputation feeds only
  PCA. Half-minimum is the default because non-detections in a targeted assay
  are left-censored, not missing at random.
- **Paired designs are analysed as paired.** Only subjects with both groups
  enter a comparison and the subject is a fixed blocking factor, so anything
  constant within a subject cancels. When some subjects have their two groups
  in different batches, the comparison is repeated on the batch-aligned
  subjects and the agreement is reported.
- **Repeated measures in unpaired designs** use limma's duplicateCorrelation
  (Smyth et al. 2005); a non-positive correlation is dropped and logged rather
  than silently used.
- **Moderation falls back rather than failing.** Metabolites without an
  estimable variance are set aside before empirical Bayes, and robust
  moderation (Phipson et al. 2016) steps down to trended and then standard
  moderation if it cannot be fitted.
- **Quality comes from the export itself.** Pooled-QC CV is computed within
  batch and summarised across batches, so a batch shift is not mistaken for
  poor reproducibility (on pooled QCs for intra-study reproducibility see
  Broadhurst et al. 2018). A metabolite without a computable CV is kept and
  flagged. Injection-order drift is diagnosed, never corrected: with few QCs a
  fitted correction can do more harm than none.
- **The detection filter is within group**, so a metabolite present in one
  group and absent in the other survives; it is then also tested for
  presence/absence. Metabolites detected everywhere or nowhere are left out of
  that test's multiple-testing family.
- **Classes are tested as blocks.** A class can shift coherently while no
  member passes correction; the Wilcoxon block-shift test asks exactly that.
  Merged export labels are split by name prefix first (`refine_classes()`):
  lysophospholipids can move opposite to their diacyl parents, and pooled in
  one class the two would cancel. The export label is kept as `class_export`.
- **Lipid species are excluded from pathway analysis** by class name, because
  names such as `PC aa C34:1` do not map to compound databases; they are
  covered by the class tests. The pathway background is the measured,
  KEGG-mapped metabolites, not the whole database. Comparisons with fewer than
  three mapped significant metabolites are reported as such rather than tested
  on a ranked list.
- **Calculated indicators are a separate family.** They are arithmetic on the
  measured metabolites; pooling them would double-count the same evidence.
- **Fail loudly**: unknown control group, missing sample-sheet columns,
  repeated IDs and unmatched samples stop the run or are logged, never
  silently mis-modelled.
- **AI is optional** and receives only summary statistics, never sample-level
  data. The key is read from `ANTHROPIC_API_KEY` and is never written out.

## Example data

Two **simulated** datasets ship in `inst/extdata/` (no real samples), made with
`simulate_dataset()` (`data-raw/make_example_data.R` regenerates them). Both
have 10 subjects with paired Normal and Tumour samples, one subject with a
second tumour region, two batches with two subjects split across them, 118
metabolites named in the Biocrates style, and `truth.csv` listing every
planted effect: 14 changed metabolites (1.3 to 2.5 log2 units), every
triacylglycerol shifted by 0.6 log2 units, three metabolites absent from the
Normal group, three with poor QC reproducibility and two present in the blanks.

| `example_data()` | Contents |
|---|---|
| `"webidq"` | Workbook in the WebIDQ export layout: value/status pairs, class row, LOD and OP header rows, 6 calculated indicators, pooled QCs and blanks, a bridge sample injected in both batches, plate-restarting sample identification, lyso species exported under their diacyl class. |
| `"generic"` | The same design as a CSV with one row per metabolite; QCs and blanks flagged in the sample sheet. |

With default settings, on either example: 13 of the 14 changed metabolites are
called significant with no false calls; the triacylglycerol class is the top
class shift (adjusted p ≈ 2e-8) with none of its members individually
significant; the three absent metabolites are found by the presence/absence
test; and all five planted unreliable metabolites are removed by the QC and
blank filters. The planted effects are large, so these numbers show that the
pipeline behaves as designed, not how it performs on real data.

## Outputs (`output$dir`)

`Sample_accounting.csv`, `Feature_quality.csv`, `Replicate_agreement.csv`,
`DE_<comparison>.csv`, `DE_summary.csv`, `DE_<comparison>_batch_aligned.csv`,
`Detection_<comparison>.csv`, `Detection_summary.csv`, `Classes_<comparison>.csv`,
`Superclasses_<comparison>.csv`, `Indicators_<comparison>.csv`,
`Pathway_KEGG_<comparison>.csv`, `Compound_mapping.csv`, `PCA.png`,
`Volcano_<comparison>.png`, `Classes_<comparison>.png`, `AI_interpretation.md`,
`config_used.yml`, `run_log.txt`, `session_info.txt`, `results.rds`
(the `SummarizedExperiment` and all results).

## Roadmap

Real-data benchmark, PDF report, cross-validated classifiers with
subject-grouped folds, co-abundance modules, consensus subtyping, QC-based
drift correction when enough QCs are available, MetaboAnalystR topology and
quantitative enrichment, Shiny app.

## Key references

- Smyth GK (2004) *Stat Appl Genet Mol Biol* 3:Article 3. [doi:10.2202/1544-6115.1027](https://doi.org/10.2202/1544-6115.1027) (moderated t-statistics)
- Smyth GK, Michaud J, Scott HS (2005) *Bioinformatics* 21:2067-2075. [doi:10.1093/bioinformatics/bti270](https://doi.org/10.1093/bioinformatics/bti270) (duplicateCorrelation)
- Ritchie ME et al. (2015) *Nucleic Acids Res* 43:e47. [doi:10.1093/nar/gkv007](https://doi.org/10.1093/nar/gkv007) (limma)
- Phipson B et al. (2016) *Ann Appl Stat* 10:946-963. [doi:10.1214/16-AOAS920](https://doi.org/10.1214/16-AOAS920) (robust empirical Bayes)
- Dieterle F et al. (2006) *Anal Chem* 78:4281-4290. [doi:10.1021/ac051632c](https://doi.org/10.1021/ac051632c) (probabilistic quotient normalisation)
- van den Berg RA et al. (2006) *BMC Genomics* 7:142. [doi:10.1186/1471-2164-7-142](https://doi.org/10.1186/1471-2164-7-142) (centring and scaling, including Pareto)
- Broadhurst D et al. (2018) *Metabolomics* 14:72. [doi:10.1007/s11306-018-1367-3](https://doi.org/10.1007/s11306-018-1367-3) (QC samples in metabolomics)
- Kanehisa M, Goto S (2000) *Nucleic Acids Res* 28:27-30. [doi:10.1093/nar/28.1.27](https://doi.org/10.1093/nar/28.1.27) (KEGG)
- Pang Z et al. (2021) *Nucleic Acids Res* 49:W388-W396. [doi:10.1093/nar/gkab382](https://doi.org/10.1093/nar/gkab382) (MetaboAnalyst 5.0)

## License

Apache License 2.0; see [LICENSE.md](LICENSE.md) and [NOTICE](NOTICE). Copyright
arunkumaran07. The example data are simulated.

## Citation

GitHub's "Cite this repository" button uses [CITATION.cff](CITATION.cff). A
Zenodo DOI will be added with the first public release.
