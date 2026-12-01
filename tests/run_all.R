# ---- Run all pipeline syntax and regression checks ----
# Usage:
#   Rscript tests/run_all.R                  # run all available suites
#   Rscript tests/run_all.R --require-seurat # fail if Seurat is not installed (for CI)

args <- commandArgs(trailingOnly = TRUE)
require_seurat <- '--require-seurat' %in% args

source('R/utils.R')
if (dir.exists(default_config$r_library)) .libPaths(c(default_config$r_library, .libPaths()))

# 1. Parse every R file in the repository to catch syntax errors immediately
r_files <- c(list.files('R', pattern = '\\.R$', full.names = TRUE),
             list.files('steps', pattern = '\\.R$', full.names = TRUE),
             list.files('tests', pattern = '\\.R$', full.names = TRUE))
for (f in r_files) parse(file = f)
cat('Syntax check passed for', length(r_files), 'R files\n')

# 2. Core suites (no Seurat dependency) and Seurat-backed suites
core_suites <- c('tests/config_validation.R', 'tests/qc_reports.R')
seurat_suites <- c('tests/outputs.R', 'tests/regression.R', 'tests/resolutions.R', 'tests/spatial_analytics.R')

run_suite <- function(script) {
  cat('==> Running', script, '\n')
  status <- system2(file.path(R.home('bin'), 'Rscript'), script)
  if (status != 0L) stop('Test suite failed: ', script, call. = FALSE)
}

for (s in core_suites) run_suite(s)

has_seurat <- requireNamespace('Seurat', quietly = TRUE)
if (!has_seurat && require_seurat) stop('Seurat is required (--require-seurat) but not installed', call. = FALSE)
if (has_seurat) {
  for (s in seurat_suites) run_suite(s)
} else {
  cat('Skipping Seurat-dependent suites (Seurat not installed):', paste(seurat_suites, collapse = ', '), '\n')
}
cat('All requested test suites passed\n')
