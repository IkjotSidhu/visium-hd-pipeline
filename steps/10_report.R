# ---- 10_report.R ----
# Lightweight static HTML report. No pandoc, browser, server or network needed.
# The launcher submits this once after every selected resolution chain finishes.
# Writes <output_dir>/index.html with relative links, so the output folder can be copied.
#
# Usage: Rscript steps/10_report.R config.yaml

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg <- step_setup('10_report')
filter <- Sys.getenv('VHD_REPORT_RESOLUTIONS', '')              # set by run_pipeline.sh -r
resolutions <- as.character(unlist(cfg$bin_sizes))
if (nzchar(filter)) resolutions <- intersect(resolutions, strsplit(filter, ':', fixed = TRUE)[[1]])

# Paths relative to output_dir, for links that survive copying the folder
relative <- function(path) substring(path, nchar(cfg$output_dir) + 2L)
href <- function(path) html_escape(URLencode(relative(path), reserved = FALSE))
link <- function(path, label = basename(path)) paste0('<a href="', href(path), '">', html_escape(label), '</a>')

# ---- Page header ----
parts <- c('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
  paste0('<title>', html_escape(cfg$project_name), ' — analysis report</title>'),
  '<style>body{font:16px/1.5 system-ui,sans-serif;max-width:1150px;margin:40px auto;padding:0 20px;color:#243247;background:#fafbfc}h1,h2,h3{line-height:1.2}a{color:#165c9c}section{background:white;padding:22px;margin:20px 0;border:1px solid #dce2e8;border-radius:8px}.table-scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:7px;border-bottom:1px solid #ddd;text-align:left;vertical-align:top}th{background:#eff4f8}img{max-width:100%;height:auto}figure{margin:20px 0}small{color:#556}code{overflow-wrap:anywhere}.notice{border-left:4px solid #c28a2c;padding:12px;background:#fff6e5}</style></head><body>',
  paste0('<h1>', html_escape(cfg$project_name), '</h1><p>Visium HD analysis overview · Generated ', html_escape(format(Sys.time())), '</p>'),
  '<p class="notice">Exploratory analysis. Missing, disabled and skipped outputs are shown explicitly. Existing artifacts may come from different partial runs; inspect step timestamps, settings and provenance before combining results.</p>',
  paste0('<p>Bin sizes / segmented cells: ', html_escape(paste(resolutions, collapse = ', ')), '. ',
         'Pipeline commit: <code>', html_escape(cfg$pipeline_commit %||% 'unavailable'), '</code>. ',
         'Working tree: ', html_escape(cfg$pipeline_worktree %||% 'unavailable'), '.</p>'),
  '<nav><a href="#study">Study</a> · <a href="#provenance">Provenance</a></nav>')

fig_tag <- function(path) {
  paste0('<figure><a href="', href(path), '"><img loading="lazy" src="', href(path),
         '" alt="', html_escape(relative(path)), '"></a><figcaption>', html_escape(relative(path)), '</figcaption></figure>')
}

# ---- Study design and replicate assignment ----
ss <- read_sample_sheet(cfg)
parts <- c(parts, '<section id="study"><h2>Study design and interpretation</h2>',
           html_table(ss |> select(-spaceranger_dir), cfg$report$max_table_rows))
notes <- c('Tissue strips and bins/cells do not increase the number of independent donors.',
           'Whole-tissue differences can reflect cell composition and expression.', unlist(cfg$de$interpretation_notes))
parts <- c(parts, paste0('<ul>', paste0('<li>', html_escape(notes), '</li>', collapse = ''), '</ul></section>'))
assignment <- step_dir(cfg, '01_assign_replicates')
if (dir.exists(assignment)) {
  rep_summary <- file.path(assignment, 'tables', 'replicate_summary.csv')
  images <- list.files(file.path(assignment, 'figures'), pattern = '\\.png$', full.names = TRUE)
  parts <- c(parts, '<section><h2>Replicate assignment</h2>',
             if (file.exists(rep_summary)) c(paste0('<p>', link(rep_summary, 'Download replicate summary'), '</p>'),
               html_table(read_csv(rep_summary, show_col_types = FALSE), cfg$report$max_table_rows)),
             vapply(images, fig_tag, character(1)), '</section>')
}

# ---- One section per bin size / cells ----
# Key summary tables shown inline when present (per-resolution annotation_status is shown inside each resolution block)
summary_files <- c('03_cluster/tables/clustering_resolution_summary.csv',
  'secondary_qc/spotsweeper/tables/spotsweeper_summary.csv',
  '06_pseudobulk_de/tables/pseudobulk_de_status.csv',
  '06_pseudobulk_de/tables/pseudobulk_de_summary.csv',
  '06_pseudobulk_de/tables/pseudobulk_diagnostics_status.csv',
  '07_rctd/tables/rctd_composition_per_replicate.csv',
  '09_pathways/tables/pathway_status.csv',
  '09_pathways/tables/pathway_summary.csv')
artifact_rows <- list()
for (res in resolutions) {
  label <- if (res == 'cells') 'cells' else sprintf('%03dum', as.integer(res))
  root <- file.path(cfg$output_dir, label)
  parts <- c(parts, paste0('<section><h2>', html_escape(label), '</h2>'))

  # Step status: disabled, complete (params + sessionInfo written) or missing
  for (step in c('02_load_qc', '03_cluster', '04_markers', '05_banksy', '06_pseudobulk_de', '07_rctd', '08_annotation', '09_pathways')) {
    params <- file.path(root, step, 'params_used.yaml')
    complete <- file.exists(params) && file.exists(file.path(root, step, 'sessionInfo.txt'))
    enabled <- switch(step, '05_banksy' = cfg$banksy$run, '06_pseudobulk_de' = cfg$de$run,
      '07_rctd' = cfg$rctd$run, '08_annotation' = cfg$annotation$run,
      '09_pathways' = cfg$pathways$run && cfg$de$run, TRUE)
    state <- if (!isTRUE(enabled)) 'disabled in current config' else if (complete) 'artifacts present' else 'missing/incomplete'
    parts <- c(parts, paste0('<p><strong>', html_escape(step), '</strong>: ', html_escape(state),
      if (complete) paste0(' · last completed ', html_escape(as.character(file.info(params)$mtime)), ' · ', link(params, 'settings')) else '', '</p>'))
  }

  # QC tables (from step 02's saved report object; older runs only have qc_summary.csv)
  qc_path <- file.path(root, '02_load_qc', 'qc_reports.rds')
  if (file.exists(qc_path)) {
    reports <- readRDS(qc_path)
    parts <- c(parts, paste0('<p>', link(file.path(root, '02_load_qc', 'qc_report.html'), 'Open dedicated QC report'), '</p>'),
      render_qc_sections(reports, table_prefix = paste0(label, '/02_load_qc/tables/'),
                         max_rows = cfg$report$max_table_rows, id_prefix = paste0(label, '-')))
  } else {
    legacy <- file.path(root, '02_load_qc/tables/qc_summary.csv')
    if (file.exists(legacy))
      parts <- c(parts, '<h3>QC summary</h3>', html_table(read_csv(legacy, show_col_types = FALSE), cfg$report$max_table_rows))
  }
  for (file in summary_files) {
    path <- file.path(root, file)
    if (file.exists(path)) {
      tbl <- tryCatch(read_csv(path, show_col_types = FALSE), error = function(e) NULL)
      if (!is.null(tbl)) parts <- c(parts, paste0('<h3>', html_escape(basename(file)), '</h3><p>', link(path, 'Download table'), '</p>'),
                                    html_table(tbl, cfg$report$max_table_rows))
    }
  }

  # Figures: shared QC/clustering/DE/RCTD/pathway plots, secondary QC, then a collapsible gallery per clustering resolution
  all_files <- list.files(root, recursive = TRUE, full.names = TRUE)
  all_files <- all_files[!file.info(all_files)$isdir]
  if (length(all_files)) {
    artifact_rows[[label]] <- tibble(resolution = label, path = vapply(all_files, relative, character(1)),
                                    bytes = file.info(all_files)$size, modified = as.character(file.info(all_files)$mtime))
    is_png <- grepl('\\.png$', all_files)
    in_res <- grepl('/res_', all_files, fixed = TRUE)
    in_sec_qc <- grepl('/secondary_qc/', all_files, fixed = TRUE)
    in_umi_genes <- grepl('/02_load_qc/figures/umi_genes/', all_files, fixed = TRUE)   # already shown inside render_qc_sections()
    in_cluster_de_diag <- grepl('/06_pseudobulk_de/figures/cluster_', all_files, fixed = TRUE)

    shared_images <- all_files[is_png & !in_res & !in_sec_qc & !in_umi_genes & !in_cluster_de_diag &
      grepl('/figures/', all_files, fixed = TRUE)]
    if (length(shared_images))
      parts <- c(parts, '<h3>Overview figures</h3>', vapply(shared_images, fig_tag, character(1)))

    sec_qc_images <- all_files[is_png & in_sec_qc]
    if (length(sec_qc_images)) {
      parts <- c(parts, paste0('<details><summary>Secondary QC &amp; SpotSweeper — ', length(sec_qc_images), ' plots</summary>'),
                 vapply(sec_qc_images, fig_tag, character(1)), '</details>')
    }

    cluster_de_images <- all_files[is_png & in_cluster_de_diag]
    if (length(cluster_de_images)) {
      parts <- c(parts, paste0('<details><summary>Per-cluster pseudobulk PCA &amp; sample distances — ', length(cluster_de_images), ' plots</summary>'),
                 vapply(cluster_de_images, fig_tag, character(1)), '</details>')
    }

    parts <- c(parts, '<h3>Plots by clustering resolution</h3>',
      paste0('<p>DE/pathway comparisons use primary clustering resolution ',
             html_escape(resolution_label(cfg$clustering$main_resolution)), '.</p>'))
    disk_res <- suppressWarnings(as.numeric(sub('^.*/res_([0-9.]+)/.*$', '\\1', grep('/res_[0-9.]+/', all_files, value = TRUE))))
    gallery_res <- sort(unique(c(active_resolutions(cfg), disk_res[is.finite(disk_res)])))
    for (r in gallery_res) {
      folder <- paste0('res_', resolution_label(r))
      selected <- all_files[grepl(paste0('/', folder, '/'), all_files, fixed = TRUE)]
      images <- selected[grepl('\\.png$', selected)]
      parts <- c(parts, paste0('<details><summary>Clustering resolution ', html_escape(resolution_label(r)),
                              ' — ', length(images), ' plots</summary>'))
      if (!length(images)) parts <- c(parts, '<p>Plots missing or not yet generated for this resolution.</p>')
      for (stage in c('04_markers', '08_annotation')) {
        name <- if (stage == '04_markers') 'marker_status.csv' else 'annotation_status.csv'
        path <- file.path(root, stage, folder, 'tables', name)
        if (file.exists(path)) parts <- c(parts, paste0('<p>', link(path), '</p>'),
          html_table(read_csv(path, show_col_types = FALSE), cfg$report$max_table_rows))
      }
      # Every PNG is included: no truncation of the requested resolution sweep.
      if (length(images)) parts <- c(parts, vapply(images, fig_tag, character(1)))
      parts <- c(parts, '</details>')
    }
    parts <- c(parts, '<details><summary>All artifacts, tables and figures</summary><ul>',
               paste0('<li>', vapply(all_files, link, character(1)), '</li>'), '</ul></details>')
  }
  parts <- c(parts, '</section>')
}

# ---- Artifact index and provenance ----
write_csv(bind_rows(c(list(tibble(resolution = character(), path = character(), bytes = double(), modified = character())), artifact_rows)),
          tab_path(cfg, 'artifact_index.csv'))
step_finish(cfg)
parts <- c(parts, '<section id="provenance"><h2>Report provenance</h2>',
  paste0('<p>', link(file.path(cfg$step_dir, 'params_used.yaml'), 'Resolved configuration'), ' · ',
         link(file.path(cfg$step_dir, 'sessionInfo.txt'), 'R session'), ' · ',
         link(tab_path(cfg, 'artifact_index.csv'), 'Artifact index and timestamps'), '</p>'),
  '<p>Relative links keep this report usable when the entire output directory is copied. Large RDS files remain external.</p></section></body></html>')
writeLines(parts, file.path(cfg$output_dir, 'index.html'), useBytes = TRUE)
log_msg(cfg, 'Report: ', file.path(cfg$output_dir, 'index.html'))
