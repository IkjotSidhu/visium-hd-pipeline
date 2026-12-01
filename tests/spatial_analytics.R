# ---- Tests for steps 10-13 + Space Ranger memory auto-scaling ----
source('R/utils.R')
if (dir.exists(default_config$r_library)) .libPaths(c(default_config$r_library, .libPaths()))
suppressPackageStartupMessages({ library(Seurat); library(tidyverse) })

# ---- 1. Auto-scaled LSF memory from Space Ranger metrics_summary.csv ----
sr_root <- tempfile('vhd-scale-')
dir.create(file.path(sr_root, 'L1', 'binned_outputs'), recursive = TRUE)
dir.create(file.path(sr_root, 'L2', 'binned_outputs'), recursive = TRUE)
write_csv(tibble(`Number of Bins Under Tissue 8 µm` = '150,000', `Number of Cells` = '40,000'),
          file.path(sr_root, 'L1', 'metrics_summary.csv'))
write_csv(tibble(`Number of Bins Under Tissue 8 µm` = '100,000', `Number of Cells` = '30,000'),
          file.path(sr_root, 'L2', 'metrics_summary.csv'))
write_csv(tibble(replicate_id = c('R1', 'R2'), library_id = c('L1', 'L2'),
                 spaceranger_dir = c('L1', 'L2'), donor = c('D1', 'D2'),
                 condition = c('Control', 'Treated')), file.path(sr_root, 'samples.csv'))
yaml::write_yaml(list(sample_sheet = 'samples.csv',
                      bin_sizes = list(8, 'cells'),
                      lsf = list(resources = list('02_load_qc' = list(mem_mb = 50000)))),
                 file.path(sr_root, 'config.yaml'))
scfg <- load_config(file.path(sr_root, 'config.yaml'))
stopifnot(identical(as.character(unlist(scfg$bin_sizes)), c('8', 'cells')),
          abs(estimate_memory_scale(scfg, '8') - 2.5) < 1e-9,
          estimate_memory_scale(scfg, 'cells') == 1)
plan_sc <- plan_jobs(scfg, '02', '03', '8')
# User-overridden 02_load_qc stays at 50000; default 03_cluster (32000) scales 2.5x -> 80000
stopifnot(grepl('^02_load_qc 8 1 50000 ', plan_sc[1]),
          grepl('^03_cluster 8 4 80000 ', plan_sc[2]))
unlink(sr_root, recursive = TRUE)
cat('LSF memory auto-scaling checks passed\n')

# ---- 2. Lossless Space Ranger barcode stripping for Loupe Browser (Step 13) ----
cells <- c('Visium_Run_1_s_008um_00010_00020-1', 'Visium_Run_2_cellid_00000042-1')
libs  <- c('Visium_Run_1', 'Visium_Run_2')
stopifnot(identical(strip_library_prefix(cells, libs), c('s_008um_00010_00020-1', 'cellid_00000042-1')))

# ---- 3. Replicate-level differential composition (Step 11) ----
set.seed(42)
# 3 donors x 2 conditions = 6 paired replicates; cluster 0 expands from ~20% to ~80% in Treated
rep_spec <- tibble(replicate_id = c('D1_C', 'D1_T', 'D2_C', 'D2_T', 'D3_C', 'D3_T'),
                   library_id = rep(c('L1', 'L2', 'L3'), each = 2),
                   donor = rep(c('D1', 'D2', 'D3'), each = 2),
                   condition = rep(c('Control', 'Treated'), 3))
unit_rows <- lapply(seq_len(nrow(rep_spec)), function(i) {
  n_c0 <- if (rep_spec$condition[i] == 'Treated') 80L else 20L
  tibble(cell = paste0(rep_spec$library_id[i], '_b', i, '_', seq_len(100)),
         replicate_id = rep_spec$replicate_id[i],
         library_id = rep_spec$library_id[i],
         cluster_res_1 = factor(c(rep('0', n_c0), rep('1', 100L - n_c0))))
}) |> bind_rows() |> left_join(rep_spec |> select(-library_id), by = 'replicate_id')

ccfg <- default_config
ccfg$de$covariates <- list('donor'); ccfg$de$reference <- 'Control'
ccfg$composition$min_total_units <- 50
comp_out <- run_composition_test(unit_rows, 'cluster_res_1', rep_spec |> select(-library_id), ccfg, 'clusters')
stopifnot(comp_out$status$status == 'tested',
          all(comp_out$results$padj < 0.01),
          all(comp_out$results$consistent_across_strata),
          comp_out$results$delta_pct[comp_out$results$category == '0'] > 50)
# Confounded design skipped under strict policy
conf_spec <- rep_spec |> mutate(donor = if_else(condition == 'Control', 'D1', 'D2'))
conf_out <- run_composition_test(unit_rows, 'cluster_res_1', conf_spec |> select(-library_id), ccfg, 'clusters')
stopifnot(conf_out$status$status == 'skipped', conf_out$status$reason == 'confounded design')
cat('Differential composition checks passed\n')

# ---- 4. Spatial k-NN neighbourhood co-localization & tear gating (Step 12) ----
# Segregated left/right domains separated by a 500 um gap when max_dist = 50 um
grid_a <- expand_grid(x_um = seq(0, 80, by = 10), y_um = seq(0, 80, by = 10)) |> mutate(cluster = '0')
grid_b <- expand_grid(x_um = seq(500, 580, by = 10), y_um = seq(0, 80, by = 10)) |> mutate(cluster = '1')
niche_df <- bind_rows(grid_a, grid_b)
niche_res <- compute_niche_enrichment(niche_df, 'cluster', k = 8, max_dist = 25, n_perm = 100, min_units = 20, seed = 7)
z_00 <- niche_res$z_score[niche_res$type_a == '0' & niche_res$type_b == '0']
z_01 <- niche_res$z_score[niche_res$type_a == '0' & niche_res$type_b == '1']
obs_01 <- niche_res$observed_contacts[niche_res$type_a == '0' & niche_res$type_b == '1']
stopifnot(obs_01 == 0, z_00 > 5, z_01 < -5)
cat('Spatial niche permutation checks passed\n')

# ---- 5. End-to-end step execution for steps 10, 11, 12, and 13 ----
e2e_root <- tempfile('vhd-e2e-'); dir.create(e2e_root)
set.seed(11)
mat <- matrix(rpois(60 * 120, lambda = 2), nrow = 60,
              dimnames = list(paste0('G', 1:60), paste0(rep(c('Lib_A', 'Lib_B'), each = 60), '_s_008um_', sprintf('%04d', 1:120), '-1')))
mat[1:5, 1:60] <- mat[1:5, 1:60] + 15
sobj <- CreateSeuratObject(mat, assay = 'Spatial.008um')
sobj <- NormalizeData(sobj, verbose = FALSE)
sobj$library_id <- rep(c('Lib_A', 'Lib_B'), each = 60)
sobj$replicate_id <- rep(c('R1', 'R2', 'R3', 'R4'), each = 30)
sobj$donor <- rep(c('D1', 'D1', 'D2', 'D2'), each = 30)
sobj$condition <- rep(c('Control', 'Treated', 'Control', 'Treated'), each = 30)
sobj$cluster_res_1 <- factor(c(rep('0', 22), rep('1', 8), rep('0', 8), rep('1', 22),
                               rep('0', 24), rep('1', 6), rep('0', 6), rep('1', 24)))
sobj$x_fullres <- rep(seq(10, 300, length.out = 30), 4)
sobj$y_fullres <- rep(c(10, 20, 30), length.out = 120)
sobj$spotsweeper <- 'not flagged'

# Write lightweight unit_metadata.csv.gz as step 03 does
dir.create(file.path(e2e_root, '008um/03_cluster/tables'), recursive = TRUE)
dir.create(file.path(e2e_root, '008um/rds'), recursive = TRUE)
md_out <- sobj[[]] |> rownames_to_column('cell') |> mutate(umap_1 = seq(-2, 2, length.out = 120), umap_2 = seq(2, -2, length.out = 120))
write_csv(md_out, file.path(e2e_root, '008um/03_cluster/tables/unit_metadata.csv.gz'))

sheet_e2e <- tibble(replicate_id = c('R1', 'R2', 'R3', 'R4'),
                    library_id = c('Lib_A', 'Lib_A', 'Lib_B', 'Lib_B'),
                    spaceranger_dir = e2e_root,
                    donor = c('D1', 'D1', 'D2', 'D2'),
                    condition = c('Control', 'Treated', 'Control', 'Treated'))

run_step_fixture <- function(step_name, script_path, extra_cfg = list()) {
  sc <- merge_config(default_config, extra_cfg)
  sc$output_dir <- e2e_root; sc$res_label <- '008um'; sc$bin_size <- '8'
  sc$step <- step_name; sc$step_dir <- step_dir(sc, step_name); sc$start_time <- Sys.time()
  for (d in c('figures', 'tables')) dir.create(file.path(sc$step_dir, d), recursive = TRUE, showWarnings = FALSE)
  env <- new.env(parent = globalenv())
  env$step_setup <- function(...) sc
  env$read_step_rds <- function(cfg_arg, st) if (st == '03_cluster') sobj else readRDS(rds_path(cfg_arg, st))
  env$read_sample_sheet <- function(...) sheet_e2e
  env$save_spatial <- function(...) invisible(NULL)
  for (expr in as.list(parse(script_path))[-1]) eval(expr, env)
  sc
}

# Step 10: Signatures (one valid 4-gene set, one skipped 1-gene set)
sc10 <- run_step_fixture('10_signatures', 'steps/10_signatures.R',
  list(signatures = list(sets = list(ModA = c('G1', 'G2', 'G3', 'G4'), TooSmall = c('G1', 'MISSING')))))
sig_st <- read_csv(tab_path(sc10, 'signature_status.csv'), show_col_types = FALSE)
stopifnot(identical(sig_st$status, c('scored', 'skipped')),
          file.exists(fig_path(sc10, 'signature_cluster_dotplot.png')))

# Step 11: Composition (paired ~donor + condition)
sc11 <- run_step_fixture('11_composition', 'steps/11_composition.R',
  list(de = list(covariates = list('donor'), reference = 'Control'), composition = list(min_total_units = 20)))
comp_st <- read_csv(tab_path(sc11, 'composition_status.csv'), show_col_types = FALSE)
stopifnot(comp_st$status == 'tested', comp_st$design == '~donor + condition',
          file.exists(fig_path(sc11, 'composition_effects_clusters.png')))

# Step 12: Spatial niches
sc12 <- run_step_fixture('12_spatial_niches', 'steps/12_spatial_niches.R',
  list(spatial_niches = list(k_neighbors = 5, max_dist_um = 500, n_perm = 50, min_units_per_type = 5)))
niche_sum <- read_csv(tab_path(sc12, 'niche_enrichment_summary.csv'), show_col_types = FALSE)
stopifnot(nrow(niche_sum) > 0, file.exists(fig_path(sc12, 'niche_heatmap_clusters.png')))

# Step 13: Loupe Browser export
sc13 <- run_step_fixture('13_loupe', 'steps/13_loupe.R')
loupe_a <- read_csv(tab_path(sc13, 'Lib_A_loupe_categories.csv'), show_col_types = FALSE)
umap_a  <- read_csv(tab_path(sc13, 'Lib_A_loupe_umap.csv'), show_col_types = FALSE)
stopifnot(nrow(loupe_a) == 60, startsWith(loupe_a$Barcode[1], 's_008um_'),
          all(c('Barcode', 'UMAP-1', 'UMAP-2') %in% names(umap_a)),
          'cluster_res_1' %in% names(loupe_a),
          all(loupe_a$cluster_res_1 %in% c('C0', 'C1')))

unlink(e2e_root, recursive = TRUE)
cat('Steps 10-13 end-to-end checks passed\n')
