# metabolomicsflow 0.2.0

* The package has a new name, `metabolomicsflow`. Functions, options and results are unchanged.
  Install it again with `remotes::install_github("arunkumaran07/Metabolomics")` and change
  `library()` calls to `library(metabolomicsflow)`.
* `example_data()` now writes to `example_project` by default.

# metabolomicsflow 0.1.0

* First version.
* Input: Biocrates WebIDQ concentration exports (value/status pairs, class row,
  LOD/OP header rows, calculated indicators) and generic concentration tables.
* Merged export classes (lyso species, hexosylceramides, sphingoid base phosphates)
  are split by name prefix before class-level testing; the export label is kept.
* Detection is taken from the WebIDQ status; non-detections and analytical failures
  are set missing before any statistic. Injections are keyed by label, batch and
  well because the WebIDQ sample identification restarts on every plate.
* Feature quality from the export: pooled-QC CV within batch, blank ratio,
  injection-order drift (diagnosed, not corrected) and agreement between repeat
  injections of the same sample.
* Filtering by within-group detection, QC CV and blank ratio; normalisation
  (none, median, quantile, PQN); imputation for multivariate views only (half-minimum,
  half-LOD, kNN, none); Pareto scaling for PCA.
* Differential accumulation: paired limma with subject as a fixed block, paired
  t-test, unpaired limma with batch covariate and optional duplicateCorrelation
  blocking, or Welch t-test, always on the un-imputed matrix. Batch-aligned
  sensitivity analysis for paired designs.
* Presence/absence testing (exact McNemar when paired, Fisher otherwise),
  chemical-class and super-class block-shift tests, calculated indicators as a
  separate family, KEGG pathway over-representation with a measured-metabolite
  background, and optional AI interpretation.
* Simulated example data in both formats, `simulate_dataset()` and a test suite
  checking recovery of planted effects.
