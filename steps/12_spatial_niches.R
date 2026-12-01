# ---- 12_spatial_niches.R ----
# Replicate-aware spatial k-NN neighbourhood co-localization and niche enrichment.
# Within each replicate strip (never across strips), builds a physical-distance-gated
# k-NN graph (in micrometres) and compares observed cell-type/cluster neighbour
# contacts against N random label permutations to score co-localization vs avoidance.
#
# Usage: Rscript steps/12_spatial_niches.R config.yaml [8|16|cells]

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg   <- step_setup('12_spatial_niches')
sn    <- cfg$spatial_niches
sheet <- read_sample_sheet(cfg)
md    <- read_unit_metadata(cfg)
unlink(list.files(file.path(cfg$step_dir, 'figures'), pattern = '^niche_.*\\.(png|pdf)$', full.names = TRUE))

# ---- Convert fullres pixel coordinates to micrometres per library ----
mpp_map <- setNames(vapply(unique(sheet$library_id), function(lib) {
  sr <- sheet$spaceranger_dir[sheet$library_id == lib][1]
  sf_path <- file.path(spatial_dir(sr), 'scalefactors_json.json')
  if (file.exists(sf_path)) as.numeric(jsonlite::read_json(sf_path)$microns_per_pixel) else 1
}, numeric(1)), unique(sheet$library_id))

md <- md |>
  mutate(.mpp = unname(mpp_map[as.character(library_id)]), .mpp = replace_na(.mpp, 1),
         x_um = x_fullres * .mpp, y_um = y_fullres * .mpp)

# ---- Schemes to analyse (clusters + optional RCTD + optional reviewed broad_type) ----
main_col <- cluster_column(cfg$clustering$main_resolution)
schemes <- list()
if (main_col %in% colnames(md)) schemes[['clusters']] <- main_col

rctd_rds <- rds_path(cfg, '07_rctd')
if (file.exists(rctd_rds)) {
  rc <- readRDS(rctd_rds)
  if ('rctd_dominant_type' %in% names(rc)) {
    md <- md |> left_join(rc |> select(cell, rctd_dominant_type), by = 'cell')
    schemes[['rctd_dominant']] <- 'rctd_dominant_type'
  }
}

ann_cfg <- cfg; ann_cfg$cluster_resolution <- cfg$clustering$main_resolution
ann_rds <- rds_path(ann_cfg, '08_annotation')
if (file.exists(ann_rds)) {
  ann <- readRDS(ann_rds)
  if ('broad_type' %in% names(ann) && any(ann$broad_type != 'Unannotated')) {
    md <- md |> left_join(ann |> select(cell, .ann_broad = broad_type), by = 'cell')
    schemes[['broad_type']] <- '.ann_broad'
  }
}

# ---- Per-strip spatial permutation z-scores ----
rep_rows <- list()
for (sc_name in names(schemes)) {
  col <- schemes[[sc_name]]
  for (rep_id in unique(md$replicate_id)) {
    sub_df <- md[md$replicate_id == rep_id, , drop = FALSE]
    res <- compute_niche_enrichment(sub_df, col, k = sn$k_neighbors, max_dist = sn$max_dist_um,
                                    n_perm = sn$n_perm, min_units = sn$min_units_per_type, seed = cfg$seed)
    if (nrow(res)) {
      rep_rows[[paste(sc_name, rep_id, sep = ':')]] <- res |>
        mutate(scheme = sc_name, replicate_id = rep_id, .before = 1)
    }
  }
}

per_rep <- bind_rows(c(list(tibble(
  scheme = character(), replicate_id = character(), type_a = character(), type_b = character(),
  n_a = integer(), n_b = integer(), eligible = logical(), observed_contacts = double(),
  expected_contacts = double(), log2_enrichment = double(), z_score = double(),
  pval_empirical = double(), padj = double())), rep_rows)) |>
  left_join(sheet |> select(-spaceranger_dir) |> distinct(replicate_id, .keep_all = TRUE), by = 'replicate_id')

write_csv(per_rep, tab_path(cfg, 'niche_enrichment_per_replicate.csv.gz'))

summary_tbl <- per_rep |>
  filter(eligible, is.finite(z_score)) |>
  group_by(scheme, type_a, type_b) |>
  summarise(n_replicates = n(),
            mean_z = round(mean(z_score), 3),
            median_z = round(median(z_score), 3),
            mean_log2_enrichment = round(mean(log2_enrichment), 3),
            prop_positive_z = round(mean(z_score > 0), 2), .groups = 'drop') |>
  arrange(scheme, desc(abs(mean_z)))
write_csv(summary_tbl, tab_path(cfg, 'niche_enrichment_summary.csv'))

# ---- Differential co-localization across conditions (descriptive + replicate t-test when >=2 per group) ----
cond <- cfg$de$condition_col
cond_diff <- tibble(scheme = character(), contrast = character(), type_a = character(), type_b = character(),
                    n_ref = integer(), n_comp = integer(), mean_z_ref = double(), mean_z_comp = double(),
                    delta_z = double(), pvalue = double(), padj = double())
if (cond %in% names(per_rep) && nrow(per_rep)) {
  ref_level <- cfg$de$reference %||% sort(unique(as.character(sheet[[cond]])))[1]
  others <- setdiff(sort(unique(as.character(sheet[[cond]]))), ref_level)
  diff_rows <- list()
  for (sc_name in unique(per_rep$scheme)) for (lv in others) {
    pair_df <- per_rep |>
      filter(scheme == sc_name, eligible, is.finite(z_score), .data[[cond]] %in% c(ref_level, lv)) |>
      mutate(pair = paste(pmin(type_a, type_b), pmax(type_a, type_b), sep = ' || ')) |>
      filter(type_a <= type_b)
    if (!nrow(pair_df)) next
    grp <- pair_df |>
      group_by(type_a, type_b) |>
      summarise(
        n_ref = sum(.data[[cond]] == ref_level),
        n_comp = sum(.data[[cond]] == lv),
        mean_z_ref = if (n_ref > 0) round(mean(z_score[.data[[cond]] == ref_level]), 3) else NA_real_,
        mean_z_comp = if (n_comp > 0) round(mean(z_score[.data[[cond]] == lv]), 3) else NA_real_,
        delta_z = round(mean_z_comp - mean_z_ref, 3),
        pvalue = if (n_ref >= 2 && n_comp >= 2) tryCatch(
          stats::t.test(z_score[.data[[cond]] == lv], z_score[.data[[cond]] == ref_level])$p.value,
          error = function(e) NA_real_) else NA_real_,
        .groups = 'drop') |>
      mutate(padj = stats::p.adjust(pvalue, method = 'BH'),
             scheme = sc_name, contrast = paste(lv, 'vs', ref_level), .before = 1)
    diff_rows[[paste(sc_name, lv)]] <- grp
  }
  cond_diff <- bind_rows(c(list(cond_diff), diff_rows))
}
write_csv(cond_diff, tab_path(cfg, 'niche_condition_diff.csv'))

# ---- Plots per scheme ----
for (sc_name in unique(summary_tbl$scheme)) {
  sub_s <- summary_tbl |> filter(scheme == sc_name)
  types <- sort_levels(unique(c(sub_s$type_a, sub_s$type_b)))
  p_heat <- ggplot(sub_s |> mutate(type_a = factor(type_a, levels = types),
                                   type_b = factor(type_b, levels = rev(types))),
                   aes(type_a, type_b, fill = mean_z)) +
    geom_tile(colour = 'white', linewidth = 0.2) +
    scale_fill_gradient2(low = '#2166AC', mid = 'white', high = '#B2182B', midpoint = 0,
                         limits = c(-10, 10), oob = scales::squish, name = 'Mean z-score') +
    coord_equal() +
    labs(title = paste('Spatial k-NN neighbourhood enrichment:', sc_name),
         subtitle = paste0('k = ', sn$k_neighbors, ', max ', sn$max_dist_um, ' um, ', sn$n_perm, ' permutations/strip'),
         x = NULL, y = NULL) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
  sz <- max(6, 2.5 + 0.35 * length(types))
  ggsave(fig_path(cfg, paste0('niche_heatmap_', sc_name, '.pdf')), p_heat, width = sz + 1, height = sz)
  ggsave(fig_path(cfg, paste0('niche_heatmap_', sc_name, '.png')), p_heat, width = sz + 1, height = sz, dpi = 120)

  # Top heterotypic (type_a != type_b) co-localized and avoided pairs
  hetero <- sub_s |> filter(type_a < type_b) |> mutate(pair = paste(type_a, '<->', type_b))
  if (nrow(hetero)) {
    top_pairs <- bind_rows(slice_max(hetero, mean_z, n = 10, with_ties = FALSE),
                           slice_min(hetero, mean_z, n = 10, with_ties = FALSE)) |> distinct(pair, .keep_all = TRUE)
    rep_pts <- per_rep |> filter(scheme == sc_name, eligible, type_a < type_b) |>
      mutate(pair = paste(type_a, '<->', type_b)) |> filter(pair %in% top_pairs$pair)
    p_top <- ggplot(top_pairs, aes(mean_z, reorder(pair, mean_z), fill = mean_z > 0)) +
      geom_col(alpha = 0.8) +
      geom_point(data = rep_pts, aes(x = z_score, y = pair), inherit.aes = FALSE, size = 1.6, alpha = 0.75) +
      geom_vline(xintercept = 0, linetype = 2, colour = 'grey50') +
      scale_fill_manual(values = c('TRUE' = '#B2182B', 'FALSE' = '#2166AC'), guide = 'none') +
      labs(title = paste('Strongest heterotypic spatial interactions:', sc_name),
           subtitle = 'Bars: mean permutation z-score across strips; dots: individual strips',
           x = 'Contact enrichment z-score', y = NULL) +
      theme_classic()
    h_top <- max(4.5, 1.8 + 0.28 * nrow(top_pairs))
    ggsave(fig_path(cfg, paste0('niche_top_interactions_', sc_name, '.pdf')), p_top, width = 8.5, height = h_top)
    ggsave(fig_path(cfg, paste0('niche_top_interactions_', sc_name, '.png')), p_top, width = 8.5, height = h_top, dpi = 120)
  }
}

step_finish(cfg)
