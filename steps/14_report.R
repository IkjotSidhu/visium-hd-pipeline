# ---- 14_report.R ----
# Self-contained interactive HTML overview. No pandoc, server or network needed.
# Submitted once after every selected resolution chain finishes (fault-tolerant
# `ended(...)` wait by default, flagging any failed step + linking its LSF logs).
# Writes <output_dir>/index.html with relative links so the folder is portable.
#
# Usage: Rscript steps/14_report.R config.yaml

# ---- Setup ----
source(file.path(dirname(sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value = TRUE))), '..', 'R', 'utils.R'))
cfg <- step_setup('14_report')
filter <- Sys.getenv('VHD_REPORT_RESOLUTIONS', '')              # set by run_pipeline.sh -r
resolutions <- as.character(unlist(cfg$bin_sizes))
if (nzchar(filter)) resolutions <- intersect(resolutions, strsplit(filter, ':', fixed = TRUE)[[1]])

# Paths relative to output_dir, for links that survive copying the folder
relative <- function(path) substring(path, nchar(cfg$output_dir) + 2L)
href <- function(path) html_escape(URLencode(relative(path), reserved = FALSE))
link <- function(path, label = basename(path)) paste0('<a href="', href(path), '">', html_escape(label), '</a>')
fig_tag <- function(path) {
  rel <- html_escape(relative(path))
  paste0('<figure class="searchable" data-search="', tolower(rel), '"><a href="', href(path),
         '"><img loading="lazy" src="', href(path), '" alt="', rel, '"></a><figcaption>', rel, '</figcaption></figure>')
}

res_nav <- paste0('<a class="pill" href="#res-', vapply(resolutions, function(r) if (r == 'cells') 'cells' else sprintf('%03dum', as.integer(r)), character(1)),
                  '">', vapply(resolutions, html_escape, character(1)), '</a>', collapse = ' ')

# ---- Page header, styling and lightweight client-side filter ----
css <- paste(
  'body{font:15px/1.55 system-ui,-apple-system,sans-serif;max-width:1220px;margin:0 auto 48px;padding:0 20px;color:#1e293b;background:#f8fafc}',
  'header.topbar{position:sticky;top:0;z-index:20;background:rgba(15,23,42,0.95);color:#f8fafc;padding:12px 20px;margin:0 -20px 24px;display:flex;flex-wrap:wrap;gap:12px;align-items:center;justify-content:space-between;backdrop-filter:blur(6px)}',
  'header.topbar a{color:#bae6fd;text-decoration:none;font-weight:500}header.topbar a.pill{background:#1e293b;border:1px solid #334155;padding:3px 10px;border-radius:999px;font-size:13px}',
  '#vhd-filter{padding:6px 12px;border-radius:6px;border:1px solid #475569;background:#0f172a;color:#f8fafc;min-width:230px;font-size:13px}',
  'h1,h2,h3{line-height:1.25;color:#0f172a}a{color:#0369a1}',
  'section{background:white;padding:22px;margin:20px 0;border:1px solid #e2e8f0;border-radius:10px;box-shadow:0 1px 2px rgba(15,23,42,0.04)}',
  '.badge{display:inline-block;padding:2px 8px;border-radius:999px;font-size:12px;font-weight:600}',
  '.b-ok{background:#dcfce7;color:#166534}.b-fail{background:#fee2e2;color:#991b1b}.b-off{background:#f1f5f9;color:#64748b}.b-miss{background:#fef3c7;color:#92400e}',
  '.step-grid{display:grid;grid-template-columns:repeat(auto-fill,minmax(340px,1fr));gap:8px;margin:14px 0}',
  '.step-card{padding:8px 12px;border:1px solid #e2e8f0;border-radius:6px;font-size:13px;background:#fcfdff}',
  '.table-scroll{overflow:auto}table{border-collapse:collapse;width:100%;font-size:13px}th,td{padding:7px 9px;border-bottom:1px solid #e2e8f0;text-align:left;vertical-align:top}th{background:#f1f5f9}',
  'img{max-width:100%;height:auto;border-radius:4px}figure{margin:18px 0}figcaption{font-size:12px;color:#475569;margin-top:4px}',
  'details{margin:12px 0;padding:10px 14px;border:1px solid #e2e8f0;border-radius:8px;background:#fafcff}summary{cursor:pointer;font-weight:600}',
  '.notice{border-left:4px solid #d97706;padding:12px 14px;background:#fffbeb;border-radius:4px}', sep = '')

parts <- c('<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">',
  paste0('<title>', html_escape(cfg$project_name), ' — Visium HD report</title><style>', css, '</style></head><body>'),
  paste0('<header class="topbar"><div><strong>', html_escape(cfg$project_name), '</strong> · <a href="#study">Study</a> · ',
         res_nav, ' · <a href="#provenance">Provenance</a></div>',
         '<input id="vhd-filter" type="search" placeholder="Filter figures &amp; tables (e.g. cluster_0, spotsweeper, stem)..." aria-label="Filter figures and tables"></header>'),
  paste0('<h1>', html_escape(cfg$project_name), '</h1><p>Visium HD analysis overview · Generated ', html_escape(format(Sys.time())), '</p>'),
  '<p class="notice">Exploratory analysis. Missing, disabled, failed and skipped outputs are shown explicitly. Existing artifacts may come from different partial runs; inspect step timestamps, settings and provenance before combining results.</p>',
  paste0('<p>Bin sizes / segmented cells: <strong>', html_escape(paste(resolutions, collapse = ', ')), '</strong> · ',
         'Pipeline commit: <code>', html_escape(cfg$pipeline_commit %||% 'unavailable'), '</code> · ',
         'Working tree: ', html_escape(cfg$pipeline_worktree %||% 'unavailable'), '.</p>'))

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
summary_files <- c(
  '03_cluster/tables/clustering_resolution_summary.csv',
  'secondary_qc/spotsweeper/tables/spotsweeper_summary.csv',
  '06_pseudobulk_de/tables/pseudobulk_de_status.csv',
  '06_pseudobulk_de/tables/pseudobulk_de_summary.csv',
  '06_pseudobulk_de/tables/pseudobulk_diagnostics_status.csv',
  '07_rctd/tables/rctd_composition_per_replicate.csv',
  '09_pathways/tables/pathway_status.csv',
  '09_pathways/tables/pathway_summary.csv',
  '10_signatures/tables/signature_status.csv',
  '10_signatures/tables/signature_by_cluster.csv',
  '11_composition/tables/composition_status.csv',
  '11_composition/tables/composition_summary.csv',
  '11_composition/tables/composition_results.csv',
  '12_spatial_niches/tables/niche_enrichment_summary.csv',
  '12_spatial_niches/tables/niche_condition_diff.csv',
  '13_loupe/tables/loupe_export_manifest.csv')

all_steps <- c('02_load_qc', '03_cluster', '04_markers', '05_banksy', '06_pseudobulk_de',
               '07_rctd', '08_annotation', '09_pathways', '10_signatures',
               '11_composition', '12_spatial_niches', '13_loupe')

artifact_rows <- list()
for (res in resolutions) {
  label <- if (res == 'cells') 'cells' else sprintf('%03dum', as.integer(res))
  root <- file.path(cfg$output_dir, label)
  parts <- c(parts, paste0('<section id="res-', html_escape(label), '"><h2>Resolution: ', html_escape(label), '</h2><div class="step-grid">'))

  # Step status cards: disabled, artifacts present, failed (from LSF log), or missing/incomplete
  for (step in all_steps) {
    params <- file.path(root, step, 'params_used.yaml')
    complete <- file.exists(params) && file.exists(file.path(root, step, 'sessionInfo.txt'))
    enabled <- switch(step,
      '05_banksy' = cfg$banksy$run,
      '06_pseudobulk_de' = cfg$de$run,
      '07_rctd' = cfg$rctd$run,
      '08_annotation' = cfg$annotation$run,
      '09_pathways' = cfg$pathways$run && cfg$de$run,
      '10_signatures' = has_signatures(cfg),
      '11_composition' = cfg$composition$run && cfg$de$run,
      '12_spatial_niches' = cfg$spatial_niches$run,
      '13_loupe' = cfg$loupe$run,
      TRUE)
    log_st <- step_log_status(cfg$output_dir, step, res)
    if (!isTRUE(enabled)) {
      state <- 'disabled in current config'; b_cls <- 'b-off'
    } else if (log_st$failed && !complete) {
      state <- paste0('failed (exit ', log_st$exit_code, ')'); b_cls <- 'b-fail'
    } else if (complete) {
      state <- 'artifacts present'; b_cls <- 'b-ok'
    } else {
      state <- 'missing/incomplete'; b_cls <- 'b-miss'
    }
    log_links <- c(if (!is.null(log_st$err_file)) link(log_st$err_file, 'stderr'),
                   if (!is.null(log_st$out_file)) link(log_st$out_file, 'stdout'))
    parts <- c(parts, paste0('<div class="step-card"><strong>', html_escape(step), '</strong> <span class="badge ', b_cls, '">',
      html_escape(state), '</span>',
      if (complete) paste0('<br><small>', html_escape(format(file.info(params)$mtime, '%Y-%m-%d %H:%M')), ' · ', link(params, 'settings'), '</small>') else '',
      if (length(log_links)) paste0('<br><small>Logs: ', paste(log_links, collapse = ' · '), '</small>') else '',
      '</div>'))
  }
  parts <- c(parts, '</div>')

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
      if (!is.null(tbl)) parts <- c(parts,
        paste0('<div class="searchable" data-search="', tolower(html_escape(file)), '"><h3>', html_escape(basename(file)),
               '</h3><p>', link(path, 'Download table'), '</p>', html_table(tbl, cfg$report$max_table_rows), '</div>'))
    }
  }

  # Loupe Browser quick-download links when present
  loupe_dir <- file.path(root, '13_loupe', 'tables')
  if (dir.exists(loupe_dir)) {
    loupe_csvs <- list.files(loupe_dir, pattern = '_loupe_(categories|umap)\\.csv$', full.names = TRUE)
    if (length(loupe_csvs))
      parts <- c(parts, '<h3>10x Loupe Browser imports</h3><p>',
                 paste(vapply(loupe_csvs, link, character(1)), collapse = ' · '), '</p>')
  }

  # Figures: shared overview plots, secondary QC, per-cluster DE PCA, then resolution galleries
  all_files <- list.files(root, recursive = TRUE, full.names = TRUE)
  all_files <- all_files[!file.info(all_files)$isdir]
  if (length(all_files)) {
    artifact_rows[[label]] <- tibble(resolution = label, path = vapply(all_files, relative, character(1)),
                                    bytes = file.info(all_files)$size, modified = as.character(file.info(all_files)$mtime))
    is_png <- grepl('\\.png$', all_files)
    in_res <- grepl('/res_', all_files, fixed = TRUE)
    in_sec_qc <- grepl('/secondary_qc/', all_files, fixed = TRUE)
    in_umi_genes <- grepl('/02_load_qc/figures/umi_genes/', all_files, fixed = TRUE)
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
      paste0('<p>DE/pathway/composition/niche comparisons use primary clustering resolution ',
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
      if (length(images)) parts <- c(parts, vapply(images, fig_tag, character(1)))
      parts <- c(parts, '</details>')
    }
    parts <- c(parts, '<details><summary>All artifacts, tables and figures</summary><ul>',
               paste0('<li>', vapply(all_files, link, character(1)), '</li>'), '</ul></details>')
  }
  parts <- c(parts, '</section>')
}

# ---- Artifact index, provenance, and filter script ----
write_csv(bind_rows(c(list(tibble(resolution = character(), path = character(), bytes = double(), modified = character())), artifact_rows)),
          tab_path(cfg, 'artifact_index.csv'))
step_finish(cfg)

js <- paste(
  '<script>(function(){var q=document.getElementById("vhd-filter");if(!q)return;',
  'q.addEventListener("input",function(){var v=q.value.trim().toLowerCase();',
  'document.querySelectorAll(".searchable").forEach(function(el){',
  'var hay=(el.getAttribute("data-search")||"")+" "+el.textContent.toLowerCase();',
  'el.style.display=(!v||hay.indexOf(v)!==-1)?"":"none";});',
  'if(v)document.querySelectorAll("details").forEach(function(d){if(d.querySelector(".searchable:not([style*=\\"none\\"])"))d.open=true;});',
  '});})();</script>', sep = '')

parts <- c(parts, '<section id="provenance"><h2>Report provenance</h2>',
  paste0('<p>', link(file.path(cfg$step_dir, 'params_used.yaml'), 'Resolved configuration'), ' · ',
         link(file.path(cfg$step_dir, 'sessionInfo.txt'), 'R session'), ' · ',
         link(tab_path(cfg, 'artifact_index.csv'), 'Artifact index and timestamps'), '</p>'),
  '<p>Relative links keep this report usable when the entire output directory is copied. Large RDS files remain external.</p></section>',
  js, '</body></html>')
writeLines(parts, file.path(cfg$output_dir, 'index.html'), useBytes = TRUE)
log_msg(cfg, 'Report: ', file.path(cfg$output_dir, 'index.html'))
