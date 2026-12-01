# ---- 13_loupe.R ----
# Export per-capture-area category and UMAP projection CSVs ready for drag-and-drop
# import into 10x Genomics Loupe Browser. Strips the <library_id>_ prefix added
# during step 02 merging so barcodes match Space Ranger's .cloupe files verbatim.
#
# Usage: Rscript steps/13_loupe.R config.yaml [8|16|cells]

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg   <- step_setup('13_loupe')
sheet <- read_sample_sheet(cfg)
md    <- read_unit_metadata(cfg)

# ---- Collect categorical columns across completed steps ----
res_cols <- if (isTRUE(cfg$loupe$all_resolutions)) {
  vapply(active_resolutions(cfg), cluster_column, character(1))
} else {
  cluster_column(cfg$clustering$main_resolution)
}
res_cols <- intersect(res_cols, colnames(md))

banksy_rds <- rds_path(cfg, '05_banksy')
banksy_cols <- character()
if (file.exists(banksy_rds)) {
  bk <- readRDS(banksy_rds)
  all_bk <- setdiff(names(bk), 'cell')
  banksy_cols <- if (isTRUE(cfg$loupe$all_resolutions)) all_bk else {
    target_suffix <- paste0('_res_', cfg$clustering$main_resolution)
    all_bk[endsWith(all_bk, target_suffix)]
  }
  if (length(banksy_cols)) md <- md |> left_join(bk |> select(cell, all_of(banksy_cols)), by = 'cell')
}

rctd_rds <- rds_path(cfg, '07_rctd')
rctd_cols <- character()
if (file.exists(rctd_rds)) {
  rc <- readRDS(rctd_rds)
  rctd_cols <- intersect(c('rctd_dominant_type', 'rctd_first_type', 'rctd_spot_class'), names(rc))
  if (length(rctd_cols)) md <- md |> left_join(rc |> select(cell, all_of(rctd_cols)), by = 'cell')
}

ann_cfg <- cfg; ann_cfg$cluster_resolution <- cfg$clustering$main_resolution
ann_rds <- rds_path(ann_cfg, '08_annotation')
ann_cols <- character()
if (file.exists(ann_rds)) {
  ann <- readRDS(ann_rds)
  ann_cols <- intersect(c('broad_type', 'cell_state'), names(ann))
  if (length(ann_cols)) md <- md |> left_join(ann |> select(cell, all_of(ann_cols)), by = 'cell')
}

meta_cols <- setdiff(colnames(sheet), c('library_id', 'spaceranger_dir'))
meta_cols <- intersect(meta_cols, colnames(md))
ss_cols   <- intersect('spotsweeper', colnames(md))
cat_cols  <- unique(c(meta_cols, ss_cols, res_cols, banksy_cols, rctd_cols, ann_cols))

# Prefix numeric cluster IDs with "Cluster_" so Loupe treats them unambiguously as categorical labels
format_loupe_cat <- function(df, cols) {
  for (col in cols) {
    vals <- as.character(df[[col]])
    if (grepl('^cluster_res_|^banksy_', col))
      vals <- ifelse(is.na(vals), '', paste0('C', vals))
    else
      vals[is.na(vals)] <- ''
    df[[col]] <- vals
  }
  df
}

# ---- Write one categories CSV + one UMAP projection CSV per capture area ----
md$Barcode <- strip_library_prefix(md$cell, md$library_id)
has_umap <- all(c('umap_1', 'umap_2') %in% colnames(md)) && any(is.finite(md$umap_1))
manifest_rows <- list()

for (lib in unique(md$library_id)) {
  sub_df <- md |> filter(library_id == lib)
  if (anyDuplicated(sub_df$Barcode))
    stop(lib, ': duplicate recovered Space Ranger barcodes during Loupe export')

  cat_df <- sub_df |> select(Barcode, all_of(cat_cols)) |> format_loupe_cat(cat_cols)
  cat_file <- paste0(lib, '_loupe_categories.csv')
  write_csv(cat_df, tab_path(cfg, cat_file))

  umap_file <- NA_character_
  if (has_umap) {
    umap_df <- sub_df |>
      filter(is.finite(umap_1), is.finite(umap_2)) |>
      transmute(Barcode, `UMAP-1` = round(umap_1, 4), `UMAP-2` = round(umap_2, 4))
    umap_file <- paste0(lib, '_loupe_umap.csv')
    write_csv(umap_df, tab_path(cfg, umap_file))
  }

  manifest_rows[[lib]] <- tibble(
    library_id = lib, resolution = cfg$res_label, n_units = nrow(sub_df),
    categories_csv = cat_file, umap_csv = replace_na(umap_file, ''),
    included_columns = paste(cat_cols, collapse = ';'))
  log_msg(cfg, lib, ': exported ', nrow(sub_df), ' units (', length(cat_cols), ' categories)')
}

write_csv(bind_rows(manifest_rows), tab_path(cfg, 'loupe_export_manifest.csv'))
step_finish(cfg)
