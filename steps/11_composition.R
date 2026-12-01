# ---- 11_composition.R ----
# Replicate-level differential abundance / composition testing across conditions
# (propeller empirical-logit or arcsin-sqrt linear models, Phipson et al. 2022).
# Replicates — never individual bins/cells — are the unit of replication, using
# the exact same design safeguard (choose_de_design) and per-stratum consistency
# check (strata_evidence) as step 06.
#
# Automatically tests all available groupings at this resolution:
#   - clusters (step 03 main_resolution)
#   - banksy   (step 05 main_resolution, when present)
#   - rctd     (step 07 dominant cell type, when present)
#   - broad_type (step 08 reviewed annotations at main_resolution, when present)
#
# Usage: Rscript steps/11_composition.R config.yaml [8|16|cells]

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg   <- step_setup('11_composition')
sheet <- read_sample_sheet(cfg)
md    <- read_unit_metadata(cfg)
unlink(list.files(file.path(cfg$step_dir, 'figures'), pattern = '^composition_.*\\.(png|pdf)$', full.names = TRUE))

cond   <- cfg$de$condition_col
covars <- unlist(cfg$de$covariates)
sample_cols <- intersect(unique(c('replicate_id', cond, covars)), colnames(sheet))
sample_tbl <- sheet |> distinct(across(all_of(sample_cols)))
if (anyDuplicated(sample_tbl$replicate_id))
  stop('Each replicate must have one condition/covariate combination')

# ---- Assemble available unit groupings ----
main_col <- cluster_column(cfg$clustering$main_resolution)
groupings <- list()
if (main_col %in% colnames(md)) groupings[['clusters']] <- main_col

banksy_rds <- rds_path(cfg, '05_banksy')
if (file.exists(banksy_rds)) {
  bk <- readRDS(banksy_rds)
  bk_cols <- setdiff(names(bk), 'cell')
  if (length(bk_cols)) {
    target_suffix <- paste0('_res_', cfg$clustering$main_resolution)
    pick <- bk_cols[endsWith(bk_cols, target_suffix)][1] %||% bk_cols[1]
    md <- md |> left_join(bk |> select(cell, .banksy_grp = all_of(pick)), by = 'cell')
    groupings[['banksy']] <- '.banksy_grp'
  }
}

rctd_rds <- rds_path(cfg, '07_rctd')
if (file.exists(rctd_rds)) {
  rc <- readRDS(rctd_rds)
  if ('rctd_dominant_type' %in% names(rc)) {
    md <- md |> left_join(rc |> select(cell, rctd_dominant_type), by = 'cell')
    groupings[['rctd_dominant']] <- 'rctd_dominant_type'
  }
}

ann_cfg <- cfg; ann_cfg$cluster_resolution <- cfg$clustering$main_resolution
ann_rds <- rds_path(ann_cfg, '08_annotation')
if (file.exists(ann_rds)) {
  ann <- readRDS(ann_rds)
  if ('broad_type' %in% names(ann) && any(ann$broad_type != 'Unannotated')) {
    md <- md |> left_join(ann |> select(cell, .ann_broad = broad_type), by = 'cell')
    groupings[['broad_type']] <- '.ann_broad'
  }
}

# ---- Run replicate-level composition tests ----
statuses <- list(); results <- list(); fractions <- list()
for (nm in names(groupings)) {
  out <- run_composition_test(md, groupings[[nm]], sample_tbl, cfg, nm)
  statuses[[nm]]  <- out$status
  results[[nm]]   <- out$results
  fractions[[nm]] <- out$fractions
  log_msg(cfg, nm, ': ', out$status$status,
          if (nzchar(out$status$reason)) paste0(' (', out$status$reason, ')') else paste0(' [', out$status$design, ']'))

  if (nrow(out$results)) {
    unstrat <- all(out$results$strata_support == 'no_stratification')
    df_p <- out$results |>
      mutate(sig_class = if (unstrat) {
        if_else(padj < 0.05, 'FDR < 0.05', 'n.s.')
      } else {
        case_when(padj < 0.05 & consistent_across_strata ~ 'FDR < 0.05, consistent',
                  padj < 0.05 ~ 'FDR < 0.05', TRUE ~ 'n.s.')
      })
    pal_p <- if (unstrat) c('FDR < 0.05' = highlight[['sig']], 'n.s.' = highlight[['ns']]) else
      c('FDR < 0.05, consistent' = highlight[['sig']], 'FDR < 0.05' = highlight[['weak']], 'n.s.' = highlight[['ns']])
    p <- ggplot(df_p, aes(delta_pct, reorder(category, delta_pct), colour = sig_class)) +
      geom_vline(xintercept = 0, linetype = 2, colour = 'grey65') +
      geom_point(size = 3) +
      scale_colour_manual(values = pal_p) +
      facet_wrap(~ contrast) +
      labs(title = paste('Replicate-level composition shift:', nm),
           subtitle = paste0(unique(df_p$design), ' (', unique(df_p$transform), ', ', unique(df_p$method), ')'),
           x = 'Mean proportion change (percentage points)', y = NULL, colour = NULL) +
      theme_classic()
    h <- max(4.5, 2 + 0.3 * n_distinct(df_p$category))
    ggsave(fig_path(cfg, paste0('composition_effects_', nm, '.pdf')), p, width = 9, height = h)
    ggsave(fig_path(cfg, paste0('composition_effects_', nm, '.png')), p, width = 9, height = h, dpi = 120)
  }
}

status_tbl <- bind_rows(statuses)
res_tbl    <- bind_rows(results)
frac_tbl   <- bind_rows(fractions)
write_csv(status_tbl, tab_path(cfg, 'composition_status.csv'))
write_csv(res_tbl,    tab_path(cfg, 'composition_results.csv'))
write_csv(frac_tbl,   tab_path(cfg, 'composition_replicate_fractions.csv'))

summary_tbl <- if (nrow(res_tbl)) {
  res_tbl |>
    group_by(grouping, contrast, design, method, transform, strata_support) |>
    summarise(categories_tested = n(),
              sig_fdr05 = sum(padj < 0.05, na.rm = TRUE),
              sig_and_consistent = sum(padj < 0.05 & consistent_across_strata, na.rm = TRUE),
              expanded = sum(padj < 0.05 & delta_pct > 0, na.rm = TRUE),
              contracted = sum(padj < 0.05 & delta_pct < 0, na.rm = TRUE), .groups = 'drop')
} else {
  tibble(grouping = character(), contrast = character(), design = character(), method = character(),
         transform = character(), strata_support = character(), categories_tested = integer(),
         sig_fdr05 = integer(), sig_and_consistent = integer(), expanded = integer(), contracted = integer())
}
write_csv(summary_tbl, tab_path(cfg, 'composition_summary.csv'))

step_finish(cfg)
