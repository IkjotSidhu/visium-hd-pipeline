# ---- 10_signatures.R ----
# Score curated gene signatures / expression modules (Seurat::AddModuleScore on
# full normalized data, matched against expression-binned background genes).
# Writes per-unit scores, cluster and condition summaries, a cluster x signature
# dot/heatmap overview, and hires/strip spatial maps.
#
# Usage: Rscript steps/10_signatures.R config.yaml [8|16|cells]

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg   <- step_setup('10_signatures')
sg    <- cfg$signatures
sheet <- read_sample_sheet(cfg)

unlink(list.files(file.path(cfg$step_dir, 'figures'), pattern = '\\.(png|pdf)$', full.names = TRUE))

if (!has_signatures(cfg)) {
  log_msg(cfg, 'No gene signatures configured in signatures$sets or signatures$gmt_file - skipping')
  write_csv(tibble(signature = character(), n_genes_input = integer(), n_genes_detected = integer(),
                   genes_detected = character(), genes_missing = character(), status = character(), reason = character()),
            tab_path(cfg, 'signature_status.csv'))
  step_finish(cfg)
  quit(save = 'no')
}

obj      <- read_step_rds(cfg, '03_cluster')
assay    <- DefaultAssay(obj)
main_col <- cluster_column(cfg$clustering$main_resolution)
sets     <- collect_signature_sets(cfg)

# ---- Score signatures ----
res <- score_gene_signatures(obj, assay, sets, min_genes = sg$min_genes_present,
                             ctrl = sg$ctrl_genes, seed = cfg$seed)
write_csv(res$status, tab_path(cfg, 'signature_status.csv'))
scored_names <- res$status$signature[res$status$status == 'scored']
log_msg(cfg, length(scored_names), ' of ', nrow(res$status), ' signatures scored')

md <- obj[[]] |> rownames_to_column('cell') |>
  select(cell, replicate_id, library_id, x_fullres, y_fullres,
         any_of(c(main_col, cfg$de$condition_col, 'donor'))) |>
  left_join(res$scores, by = 'cell')
rm(obj); gc()

write_csv(md |> select(cell, replicate_id, library_id, all_of(scored_names)),
          tab_path(cfg, 'signature_scores.csv.gz'))
saveRDS(res$scores, rds_path(cfg, '10_signatures'))

if (!length(scored_names)) {
  log_msg(cfg, 'No signatures met min_genes_present = ', sg$min_genes_present)
  step_finish(cfg)
  quit(save = 'no')
}

# ---- Per-cluster & per-condition summaries ----
long <- md |>
  select(cluster = all_of(main_col), replicate_id, any_of(cfg$de$condition_col), all_of(scored_names)) |>
  pivot_longer(all_of(scored_names), names_to = 'signature', values_to = 'score')

by_cluster <- long |>
  group_by(signature, cluster) |>
  summarise(n_units = n(), mean_score = round(mean(score, na.rm = TRUE), 4),
            median_score = round(median(score, na.rm = TRUE), 4),
            pct_positive = round(100 * mean(score > 0, na.rm = TRUE), 2), .groups = 'drop') |>
  group_by(signature) |>
  mutate(z_mean = as.numeric(scale(mean_score)), z_mean = replace_na(z_mean, 0)) |>
  ungroup()
write_csv(by_cluster, tab_path(cfg, 'signature_by_cluster.csv'))

if (cfg$de$condition_col %in% colnames(md)) {
  cond_col <- cfg$de$condition_col
  by_cond <- long |>
    group_by(signature, cluster, replicate_id, condition = .data[[cond_col]]) |>
    summarise(rep_mean = mean(score, na.rm = TRUE), .groups = 'drop') |>
    group_by(signature, cluster, condition) |>
    summarise(n_replicates = n(), mean_score = round(mean(rep_mean), 4),
              sd_score = round(sd(rep_mean), 4), .groups = 'drop') |>
    rename(!!cond_col := condition)
  write_csv(by_cond, tab_path(cfg, 'signature_by_condition.csv'))
}

# ---- Cluster x signature overview dotplot ----
p_dot <- ggplot(by_cluster, aes(factor(signature, levels = scored_names), cluster,
                                size = pct_positive, colour = z_mean)) +
  geom_point() +
  scale_colour_gradient2(low = '#2166AC', mid = 'grey90', high = '#B2182B', midpoint = 0,
                         limits = c(-2.5, 2.5), oob = scales::squish, name = 'Cluster z-score') +
  scale_size_continuous(range = c(1, 7), name = '% score > 0') +
  labs(title = paste('Gene signature activity by cluster - resolution', resolution_label(cfg$clustering$main_resolution)),
       x = NULL, y = 'Cluster') +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))
w_dot <- max(7, 3.5 + 0.55 * length(scored_names))
h_dot <- max(5, 2.5 + 0.35 * n_distinct(by_cluster$cluster))
ggsave(fig_path(cfg, 'signature_cluster_dotplot.pdf'), p_dot, width = w_dot, height = h_dot)
ggsave(fig_path(cfg, 'signature_cluster_dotplot.png'), p_dot, width = w_dot, height = h_dot, dpi = 120)

# ---- Spatial maps (1st-99th percentile scale so negative module scores stay resolved) ----
for (nm in head(scored_names, sg$max_spatial_plots)) {
  safe_nm <- gsub('[^[:alnum:]_-]', '_', nm)
  lim <- unname(quantile(md[[nm]], c(0.01, 0.99), na.rm = TRUE))
  if (!all(is.finite(lim)) || lim[1] == lim[2]) lim <- range(md[[nm]], na.rm = TRUE)
  save_spatial(md, nm, cfg, sheet, paste0('spatial_sig_', safe_nm),
               continuous = TRUE, limits = lim, title_prefix = paste('Signature:', nm), label = nm)
}

step_finish(cfg)
