# ---- Config validation, resolution decoupling, manual CSV and report checks ----
# Nested source() inside local() verifies .pipeline_dir resolves at any call depth.
nested_env <- new.env(parent = globalenv())
local(source('R/utils.R', local = nested_env))
stopifnot(identical(nested_env$.pipeline_dir, normalizePath('.')))

source('R/utils.R')
if (dir.exists(default_config$r_library)) .libPaths(c(default_config$r_library, .libPaths()))
suppressPackageStartupMessages(library(tidyverse))
expect_error <- function(expr) stopifnot(inherits(tryCatch(force(expr), error = identity), 'error'))

# ---- Fixture project directory ----
root <- tempfile('vhd-cfg-'); dir.create(file.path(root, 'sr1', 'binned_outputs'), recursive = TRUE)
sheet_path <- file.path(root, 'sample_sheet.csv')
write_csv(tibble(replicate_id = c('R1', 'R2'), library_id = c('L1', 'L1'),
                 spaceranger_dir = c('sr1', 'sr1'), donor = c('D1', 'D1'),
                 condition = c('Control', 'Treated')), sheet_path)
cfg_path <- file.path(root, 'config.yaml')
yaml::write_yaml(list(sample_sheet = 'sample_sheet.csv',
                      replicates = list(layout = 'left_to_right'),
                      clustering = list(output_resolutions = list(0.2, 1.0), main_resolution = 1.0)), cfg_path)
cfg <- load_config(cfg_path)
stopifnot(identical(active_resolutions(cfg), c(0.2, 1.0)),
          identical(cfg$clustering$resolutions, (1:20) / 10))

# Reject output_resolutions outside clustering$resolutions or omitting main_resolution
bad <- cfg; bad$clustering$output_resolutions <- c(0.2, 9.9)
expect_error(validate_config(bad))
bad <- cfg; bad$clustering$output_resolutions <- c(0.2, 0.5)
expect_error(validate_config(bad))

# ---- Test fraction (-t / VHD_TEST_FRACTION) validation ----
old_tf <- Sys.getenv('VHD_TEST_FRACTION', '')
on.exit(Sys.setenv(VHD_TEST_FRACTION = old_tf), add = TRUE)
Sys.setenv(VHD_TEST_FRACTION = '0.1')
cfg_t <- load_config(cfg_path)
stopifnot(identical(cfg_t$test_fraction, 0.1), grepl('_test$', cfg_t$output_dir))
for (bad_tf in c('10', '0', '-0.2', 'abc')) {
  Sys.setenv(VHD_TEST_FRACTION = bad_tf)
  expect_error(load_config(cfg_path))
}
Sys.setenv(VHD_TEST_FRACTION = '')

# ---- Manual replicate CSV validation ----
man_dir <- file.path(root, 'manual'); dir.create(man_dir)
cfg_man <- cfg; cfg_man$replicates$layout <- 'manual'; cfg_man$replicates$manual_dir <- man_dir
expect_error(validate_config(cfg_man))  # L1.csv not written yet
write_csv(tibble(Barcode = 'b1', Group = 'R1'), file.path(man_dir, 'L1.csv'))
expect_error(validate_config(cfg_man))  # wrong Loupe column names caught early
write_csv(tibble(barcode = c('b1', 'b2', 'b3'), replicate_id = c('R1', '', NA)), file.path(man_dir, 'L1.csv'))
validate_config(cfg_man)

# ---- SpotSweeper parameter validation ----
bad_ss <- cfg; bad_ss$spotsweeper$metrics <- 'invalid'; expect_error(validate_config(bad_ss))
bad_ss <- cfg; bad_ss$spotsweeper$n_neighbors <- 0; expect_error(validate_config(bad_ss))
bad_ss <- cfg; bad_ss$spotsweeper$cutoff <- -1; expect_error(validate_config(bad_ss))

# ---- Step 14 report embeds overview, secondary QC, BANKSY resolutions and failed LSF job badges ----
rep_root <- tempfile('vhd-rep-full-')
for (d in c('008um/03_cluster/figures', '008um/secondary_qc/spotsweeper/figures', '008um/05_banksy/res_0.5/figures', '14_report/tables', '14_report/figures', 'logs'))
  dir.create(file.path(rep_root, d), recursive = TRUE)
tiny_png <- array(1, dim = c(2, 2, 3))
png::writePNG(tiny_png, file.path(rep_root, '008um/03_cluster/figures/clustree.png'))
png::writePNG(tiny_png, file.path(rep_root, '008um/secondary_qc/spotsweeper/figures/spotsweeper_zscores.png'))
png::writePNG(tiny_png, file.path(rep_root, '008um/05_banksy/res_0.5/figures/spatial_banksy_l0.2_k15_res_0.5_L1.png'))
writeLines(c('Job 12345 | 06_pseudobulk_de | res 8', 'Exit code: 137 | Mon Dec 1'), file.path(rep_root, 'logs/06_pseudobulk_de_8.out'))
writeLines('OOM killed', file.path(rep_root, 'logs/06_pseudobulk_de_8.err'))

rcfg <- default_config; rcfg$output_dir <- rep_root; rcfg$bin_sizes <- list(8); rcfg$bin_size <- '8'; rcfg$res_label <- '008um'
rcfg$clustering$output_resolutions <- c(1.0); rcfg$step <- '14_report'; rcfg$step_dir <- step_dir(rcfg, '14_report'); rcfg$start_time <- Sys.time()
env <- new.env(parent = globalenv()); env$step_setup <- function(...) rcfg
env$read_sample_sheet <- function(...) tibble(replicate_id = 'R1', library_id = 'L1', spaceranger_dir = rep_root)
for (expr in as.list(parse('steps/14_report.R'))[-1]) eval(expr, env)
html <- paste(readLines(file.path(rep_root, 'index.html')), collapse = '\n')
stopifnot(grepl('008um/03_cluster/figures/clustree.png', html, fixed = TRUE),
          grepl('Secondary QC &amp; SpotSweeper', html, fixed = TRUE),
          grepl('Clustering resolution 0.5', html, fixed = TRUE),
          grepl('Clustering resolution 1.0', html, fixed = TRUE),
          grepl('failed (exit 137)', html, fixed = TRUE),
          grepl('logs/06_pseudobulk_de_8.err', html, fixed = TRUE),
          grepl('id="vhd-filter"', html, fixed = TRUE))

unlink(c(root, rep_root), recursive = TRUE)
cat('Config validation and report gallery checks passed\n')
