# ---- spatial_analytics.R ----
# Pure helpers for auto-scaled LSF resources, lightweight unit metadata handoff,
# gene signature scoring (step 10), replicate-level differential composition
# (step 11), spatial k-NN niche co-localization (step 12), Loupe Browser
# barcode recovery (step 13), and LSF job log inspection (step 14).
# No packages are attached at source time so load_config()/plan_jobs() stay instant.

has_signatures <- function(cfg) {
  isTRUE(cfg$signatures$run) &&
    (length(cfg$signatures$sets) > 0L || !is.null(cfg$signatures$gmt_file))
}

# ---- LSF memory auto-scaling from Space Ranger metrics_summary.csv ----
# Defaults in default_config suit ~100k units; larger multi-slide runs scale up
# automatically unless the user explicitly set mem_mb for that step.
estimate_memory_scale <- function(cfg, res) {
  if (!isTRUE(cfg$lsf$auto_scale_mem) || is.null(cfg$sample_sheet) || !file.exists(cfg$sample_sheet))
    return(1)
  ss <- tryCatch(utils::read.csv(cfg$sample_sheet, check.names = FALSE), error = function(e) NULL)
  if (is.null(ss) || !all(c('library_id', 'spaceranger_dir') %in% names(ss))) return(1)
  libs <- ss[!duplicated(ss$library_id), c('library_id', 'spaceranger_dir'), drop = FALSE]
  col_target <- if (res == 'cells') 'Number of Cells' else
    paste0('Number of ', if (res == '2') 'Squares' else 'Bins', ' Under Tissue ', res, ' \u00b5m')
  total <- 0
  found <- FALSE
  for (i in seq_len(nrow(libs))) {
    sr <- libs$spaceranger_dir[i]
    if (!grepl('^/', sr)) sr <- file.path(cfg$base_dir %||% '.', sr)
    mfile <- file.path(sr, 'metrics_summary.csv')
    if (!file.exists(mfile)) next
    m <- tryCatch(utils::read.csv(mfile, check.names = FALSE, colClasses = 'character'), error = function(e) NULL)
    if (is.null(m) || !nrow(m) || !col_target %in% names(m)) next
    val <- suppressWarnings(as.numeric(gsub('[,%]', '', m[[col_target]][1])))
    if (is.finite(val) && val > 0) {
      total <- total + val
      found <- TRUE
    }
  }
  if (!found) return(1)
  if (!is.null(cfg$test_fraction) && is.finite(cfg$test_fraction)) total <- total * cfg$test_fraction
  baseline <- cfg$lsf$scale_baseline_units %||% 100000
  max_scale <- cfg$lsf$max_mem_scale %||% 4
  min(max_scale, max(1, total / baseline))
}

scale_step_memory <- function(mem_mb, cores, scale, max_total_mb = 750000) {
  if (scale <= 1) return(as.integer(mem_mb))
  scaled <- ceiling((mem_mb * scale) / 1000) * 1000
  per_core_cap <- floor(max_total_mb / max(1L, as.integer(cores)))
  as.integer(max(mem_mb, min(scaled, per_core_cap)))
}

# ---- Lightweight per-unit metadata handoff ----
# Step 03 writes 03_cluster/tables/unit_metadata.csv.gz (~10-20 MB vs multi-GB
# 03_cluster.rds), so steps 11-13 run in seconds; falls back to 03_cluster.rds
# seamlessly for legacy runs or synthetic Seurat test fixtures.
unit_metadata_path <- function(cfg) {
  base_cfg <- cfg; base_cfg$cluster_resolution <- NULL
  file.path(step_dir(base_cfg, '03_cluster'), 'tables', 'unit_metadata.csv.gz')
}

read_unit_metadata <- function(cfg) {
  p <- unit_metadata_path(cfg)
  if (file.exists(p)) {
    log_msg(cfg, 'Reading lightweight ', basename(p))
    md <- readr::read_csv(p, col_types = readr::cols(cell = readr::col_character()), show_col_types = FALSE)
    for (col in grep('^cluster_res_', names(md), value = TRUE))
      md[[col]] <- factor(as.character(md[[col]]), levels = sort_levels(md[[col]]))
    return(md)
  }
  obj <- read_step_rds(cfg, '03_cluster')
  md <- tibble::as_tibble(obj[[]], rownames = 'cell')
  reds <- SeuratObject::Reductions(obj)
  umap_red <- setdiff(grep('umap', reds, value = TRUE), 'umap.sketch')[1]
  if (!is.na(umap_red)) {
    emb <- SeuratObject::Embeddings(obj, umap_red)
    md$umap_1 <- emb[md$cell, 1]
    md$umap_2 <- emb[md$cell, 2]
  }
  md
}

# ---- Step 10: Gene signature collection & scoring ----
collect_signature_sets <- function(cfg) {
  sets <- list()
  if (length(cfg$signatures$sets)) {
    raw <- cfg$signatures$sets
    for (nm in names(raw)) sets[[nm]] <- unique(as.character(unlist(raw[[nm]])))
  }
  if (!is.null(cfg$signatures$gmt_file)) {
    gmt <- read_gmt(cfg$signatures$gmt_file)
    overlap <- intersect(names(sets), names(gmt))
    if (length(overlap)) stop('Duplicate signature names between sets and gmt_file: ', paste(overlap, collapse = ', '))
    sets <- c(sets, gmt)
  }
  sets
}

score_gene_signatures <- function(obj, assay, sets, min_genes = 2L, ctrl = 50L, seed = 1234L) {
  genes_all <- rownames(obj[[assay]])
  status_rows <- list()
  eligible <- list()
  for (nm in names(sets)) {
    req <- unique(trimws(sets[[nm]][nzchar(trimws(sets[[nm]]))]))
    det <- intersect(req, genes_all)
    miss <- setdiff(req, genes_all)
    ok <- length(det) >= min_genes
    status_rows[[nm]] <- tibble::tibble(
      signature = nm, n_genes_input = length(req), n_genes_detected = length(det),
      genes_detected = paste(det, collapse = ';'), genes_missing = paste(miss, collapse = ';'),
      status = if (ok) 'scored' else 'skipped',
      reason = if (ok) '' else paste0('Fewer than ', min_genes, ' signature genes detected'))
    if (ok) eligible[[nm]] <- det
  }
  scores <- tibble::tibble(cell = colnames(obj))
  if (length(eligible)) {
    n_feat <- length(genes_all)
    nbin <- min(24L, max(2L, floor(n_feat / 5L)))
    ctrl_use <- min(as.integer(ctrl), max(1L, floor(n_feat / 10L)))
    SeuratObject::DefaultAssay(obj) <- assay
    scored_mat <- tryCatch({
      tmp <- Seurat::AddModuleScore(obj, features = unname(eligible), name = '.vhd_sig_',
                                    nbin = nbin, ctrl = ctrl_use, seed = seed, assay = assay)
      cols <- paste0('.vhd_sig_', seq_along(eligible))
      as.matrix(tmp[[]][, cols, drop = FALSE])
    }, error = function(e) {
      # Fallback when discrete/tiny expression matrices cannot form nbin quantiles
      dat <- SeuratObject::LayerData(obj, assay = assay, layer = 'data')
      bg <- Matrix::colMeans(dat)
      vapply(eligible, function(gs) Matrix::colMeans(dat[gs, , drop = FALSE]) - bg, numeric(ncol(dat)))
    })
    if (is.null(dim(scored_mat))) scored_mat <- matrix(scored_mat, ncol = length(eligible))
    colnames(scored_mat) <- names(eligible)
    scores <- dplyr::bind_cols(scores, tibble::as_tibble(scored_mat))
  }
  list(scores = scores, status = dplyr::bind_rows(status_rows))
}

# ---- Step 11: Replicate-level differential composition (propeller logit / asin) ----
transform_proportions <- function(counts, totals, method = c('logit', 'asin')) {
  method <- match.arg(method)
  totals_mat <- matrix(rep(totals, each = nrow(counts)), nrow = nrow(counts))
  if (method == 'logit') {
    log((counts + 0.5) / (totals_mat - counts + 0.5))
  } else {
    asin(sqrt((counts + 0.375) / (totals_mat + 0.75)))
  }
}

run_composition_test <- function(unit_df, group_col, sample_tbl, cfg, grouping_name) {
  cond <- cfg$de$condition_col
  covars <- unlist(cfg$de$covariates)
  min_units <- cfg$composition$min_total_units
  transform <- cfg$composition$transform

  clean <- unit_df[!is.na(unit_df[[group_col]]) & nzchar(as.character(unit_df[[group_col]])), , drop = FALSE]
  cats <- sort_levels(clean[[group_col]])
  totals_all <- table(clean$replicate_id)
  keep_reps <- intersect(sample_tbl$replicate_id, names(totals_all)[totals_all >= min_units])

  empty_res <- tibble::tibble(
    grouping = character(), contrast = character(), design = character(), method = character(),
    transform = character(), dropped_covariates = character(), category = character(),
    mean_frac_ref = double(), mean_frac_comp = double(), delta_pct = double(),
    effect = double(), se = double(), t_stat = double(), pvalue = double(), padj = double(),
    n_strata_compared = integer(), n_strata_expected = integer(), strata_support = character(),
    direction_agrees_available = logical(), consistent_across_strata = logical())

  skip <- function(reason, design = '', dropped = '') {
    list(status = tibble::tibble(grouping = grouping_name, status = 'skipped', reason = reason,
                                 design = design, method = '', transform = transform,
                                 dropped_covariates = dropped, n_replicates = length(keep_reps),
                                 n_categories = length(cats)),
         results = empty_res, fractions = tibble::tibble())
  }

  if (length(cats) < 2L) return(skip('fewer than two categories'))
  if (length(keep_reps) < 2L) return(skip('fewer than two eligible replicates'))

  sub_df <- clean[clean$replicate_id %in% keep_reps, , drop = FALSE]
  cnt_tbl <- table(factor(as.character(sub_df[[group_col]]), levels = cats),
                   factor(sub_df$replicate_id, levels = keep_reps))
  counts_mat <- unclass(cnt_tbl)
  totals <- colSums(counts_mat)
  props_mat <- sweep(counts_mat, 2, totals, '/')

  fractions <- tibble::as_tibble(as.data.frame(cnt_tbl, stringsAsFactors = FALSE)) |>
    dplyr::rename(category = Var1, replicate_id = Var2, n_units = Freq) |>
    dplyr::group_by(replicate_id) |>
    dplyr::mutate(total_units = sum(n_units), fraction = n_units / total_units) |>
    dplyr::ungroup() |>
    dplyr::left_join(sample_tbl, by = 'replicate_id') |>
    dplyr::mutate(grouping = grouping_name, .before = 1)

  if (!cond %in% names(sample_tbl)) return(skip(paste('condition_col absent:', cond)))
  ref_level <- cfg$de$reference %||% sort(unique(as.character(sample_tbl[[cond]])))[1]
  cd <- sample_tbl[match(keep_reps, sample_tbl$replicate_id), , drop = FALSE]
  for (v in c(cond, covars)) cd[[v]] <- factor(cd[[v]])
  if (!ref_level %in% levels(cd[[cond]]) || nlevels(cd[[cond]]) < 2L)
    return(skip('reference condition absent or fewer than two conditions'))
  cd[[cond]] <- stats::relevel(cd[[cond]], ref = ref_level)

  design_check <- choose_de_design(cd, cond, covars, cfg$de$covariate_policy)
  fml <- design_check$formula
  design_text <- paste(deparse(fml), collapse = '')
  dropped <- paste(design_check$dropped, collapse = ';')
  if (!design_check$ok) {
    out <- skip(design_check$reason, design_text, dropped)
    out$fractions <- fractions
    return(out)
  }

  Y <- transform_proportions(counts_mat, totals, method = transform)
  mm <- stats::model.matrix(fml, cd)
  use_limma <- requireNamespace('limma', quietly = TRUE) && nrow(Y) >= 3L && nrow(mm) > ncol(mm) + 1L
  method_used <- if (use_limma) 'limma_ebayes' else 'ols_t'

  if (use_limma) {
    eb <- limma::eBayes(limma::lmFit(Y, mm))
  } else {
    fit <- stats::lm.fit(mm, t(Y))
    df_resid <- nrow(mm) - ncol(mm)
    resid_mat <- as.matrix(fit$residuals)
    sigma <- sqrt(colSums(resid_mat^2) / df_resid)
    cov_unscaled <- chol2inv(fit$qr$qr[seq_len(ncol(mm)), seq_len(ncol(mm)), drop = FALSE])
    colnames(cov_unscaled) <- rownames(cov_unscaled) <- colnames(mm)
    coefs <- fit$coefficients
    if (is.null(dim(coefs))) coefs <- matrix(coefs, nrow = ncol(mm), dimnames = list(colnames(mm), rownames(Y)))
  }

  strata <- if (length(covars)) factor(cd[[covars[1]]]) else factor(rep('all', nrow(cd)))
  expected <- if (length(covars)) sort(unique(as.character(sample_tbl[[covars[1]]]))) else character()

  res_list <- lapply(setdiff(levels(cd[[cond]]), ref_level), function(lv) {
    coef_col <- paste0(cond, lv)
    if (use_limma) {
      est <- eb$coefficients[, coef_col]
      t_stat <- eb$t[, coef_col]
      pval <- eb$p.value[, coef_col]
      se <- sqrt(eb$s2.post) * eb$stdev.unscaled[, coef_col]
    } else {
      est <- coefs[coef_col, ]
      se <- sigma * sqrt(cov_unscaled[coef_col, coef_col])
      t_stat <- ifelse(se > 0, est / se, NA_real_)
      pval <- 2 * stats::pt(-abs(t_stat), df = df_resid)
    }
    padj <- stats::p.adjust(pval, method = 'BH')

    is_ref <- cd[[cond]] == ref_level
    is_cmp <- cd[[cond]] == lv
    mean_ref <- rowMeans(props_mat[, is_ref, drop = FALSE])
    mean_cmp <- rowMeans(props_mat[, is_cmp, drop = FALSE])

    dirs <- list()
    if (length(covars)) {
      for (s in levels(strata)) {
        a <- is_cmp & strata == s; b <- is_ref & strata == s
        if (any(a) && any(b))
          dirs[[s]] <- sign(rowMeans(Y[, a, drop = FALSE]) - rowMeans(Y[, b, drop = FALSE]))
      }
    }
    ev <- strata_evidence(dirs, est, length(expected), cfg$de$min_strata)
    if (!length(covars)) {
      ev$consistent[] <- NA
      ev$support <- 'no_stratification'
    }

    tibble::tibble(
      grouping = grouping_name, contrast = paste(lv, 'vs', ref_level), design = design_text,
      method = method_used, transform = transform, dropped_covariates = dropped,
      category = rownames(Y), mean_frac_ref = round(mean_ref, 5), mean_frac_comp = round(mean_cmp, 5),
      delta_pct = round(100 * (mean_cmp - mean_ref), 3),
      effect = est, se = se, t_stat = t_stat, pvalue = pval, padj = padj,
      n_strata_compared = if (length(covars)) length(dirs) else 0L,
      n_strata_expected = length(expected), strata_support = ev$support,
      direction_agrees_available = ev$available, consistent_across_strata = ev$consistent)
  })

  list(status = tibble::tibble(grouping = grouping_name, status = 'tested', reason = '',
                               design = design_text, method = method_used, transform = transform,
                               dropped_covariates = dropped, n_replicates = length(keep_reps),
                               n_categories = nrow(Y)),
       results = dplyr::bind_rows(c(list(empty_res), res_list)),
       fractions = fractions)
}

# ---- Step 12: Spatial k-NN neighbourhood co-localization & niche enrichment ----
spatial_knn_adjacency <- function(x, y, k = 15L, max_dist = Inf) {
  n <- length(x)
  if (n < 2L) return(Matrix::Matrix(0, n, n, sparse = TRUE))
  k_eff <- min(as.integer(k), n - 1L)
  coords <- cbind(as.numeric(x), as.numeric(y))
  if (requireNamespace('RANN', quietly = TRUE)) {
    nn <- RANN::nn2(coords, k = k_eff + 1L)
    idx <- nn$nn.idx[, -1, drop = FALSE]
    dst <- nn$nn.dists[, -1, drop = FALSE]
  } else if (requireNamespace('FNN', quietly = TRUE)) {
    nn <- FNN::get.knn(coords, k = k_eff)
    idx <- nn$nn.index
    dst <- nn$nn.dist
  } else {
    dmat <- as.matrix(stats::dist(coords))
    diag(dmat) <- Inf
    idx <- t(apply(dmat, 1, function(r) head(order(r), k_eff)))
    if (k_eff == 1L) idx <- matrix(idx, ncol = 1L)
    dst <- matrix(dmat[cbind(rep(seq_len(n), times = k_eff), as.vector(idx))], nrow = n, ncol = k_eff)
  }
  from <- rep(seq_len(n), times = k_eff)
  to <- as.vector(idx)
  d <- as.vector(dst)
  keep <- is.finite(d) & d <= max_dist & to >= 1L & to <= n & from != to
  adj <- Matrix::sparseMatrix(i = from[keep], j = to[keep], x = 1, dims = c(n, n))
  adj <- ((adj + Matrix::t(adj)) > 0) * 1
  Matrix::diag(adj) <- 0
  methods::as(adj, 'dgCMatrix')
}

compute_niche_enrichment <- function(df, label_col, k = 15L, max_dist = Inf,
                                     n_perm = 200L, min_units = 20L, seed = 1234L) {
  clean <- df[!is.na(df[[label_col]]) & is.finite(df$x_um) & is.finite(df$y_um), , drop = FALSE]
  n <- nrow(clean)
  labels <- factor(as.character(clean[[label_col]]), levels = sort_levels(clean[[label_col]]))
  types <- levels(labels)
  n_types <- length(types)
  if (n < 3L || n_types < 1L) return(tibble::tibble())

  adj <- spatial_knn_adjacency(clean$x_um, clean$y_um, k = k, max_dist = max_dist)
  if (sum(adj@x) == 0) return(tibble::tibble())

  ind <- Matrix::sparseMatrix(i = seq_len(n), j = as.integer(labels), x = 1, dims = c(n, n_types),
                              dimnames = list(NULL, types))
  obs <- as.matrix(Matrix::crossprod(ind, adj %*% ind))

  set.seed(seed)
  perm_arr <- array(0, dim = c(n_types, n_types, n_perm))
  for (b in seq_len(n_perm)) {
    p <- sample.int(n)
    ip <- ind[p, , drop = FALSE]
    perm_arr[, , b] <- as.matrix(Matrix::crossprod(ip, adj %*% ip))
  }
  mu <- apply(perm_arr, c(1, 2), mean)
  sd_null <- apply(perm_arr, c(1, 2), stats::sd)
  exceed <- matrix(0L, n_types, n_types)
  diff_obs <- abs(obs - mu)
  for (b in seq_len(n_perm)) exceed <- exceed + (abs(perm_arr[, , b] - mu) >= diff_obs - 1e-12)
  pval <- (1 + exceed) / (n_perm + 1)

  type_counts <- as.integer(table(labels))
  names(type_counts) <- types
  grid <- expand.grid(type_a = types, type_b = types, stringsAsFactors = FALSE)
  ia <- match(grid$type_a, types); ib <- match(grid$type_b, types)
  idx_mat <- cbind(ia, ib)
  n_a <- type_counts[grid$type_a]; n_b <- type_counts[grid$type_b]
  elig <- n_a >= min_units & n_b >= min_units & sd_null[idx_mat] > 0

  z <- ifelse(elig, (obs[idx_mat] - mu[idx_mat]) / sd_null[idx_mat], NA_real_)
  pv <- ifelse(elig, pval[idx_mat], NA_real_)
  tibble::tibble(
    type_a = grid$type_a, type_b = grid$type_b,
    n_a = n_a, n_b = n_b, eligible = elig,
    observed_contacts = obs[idx_mat], expected_contacts = round(mu[idx_mat], 2),
    log2_enrichment = round(log2((obs[idx_mat] + 1) / (mu[idx_mat] + 1)), 4),
    z_score = round(z, 4), pval_empirical = pv,
    padj = stats::p.adjust(pv, method = 'BH'))
}

# ---- Step 13: Lossless Space Ranger barcode recovery for Loupe Browser ----
strip_library_prefix <- function(cells, library_ids) {
  cells <- as.character(cells)
  library_ids <- as.character(library_ids)
  prefixes <- paste0(library_ids, '_')
  has_pref <- substr(cells, 1L, nchar(prefixes)) == prefixes
  ifelse(has_pref, substring(cells, nchar(prefixes) + 1L), cells)
}

# ---- Step 14: LSF log status inspection ----
step_log_status <- function(output_dir, step, res_code) {
  log_dir <- file.path(output_dir, 'logs')
  out_file <- file.path(log_dir, paste0(step, '_', res_code, '.out'))
  err_file <- file.path(log_dir, paste0(step, '_', res_code, '.err'))
  failed <- FALSE
  exit_code <- NA_integer_
  if (file.exists(out_file)) {
    lines <- tail(readLines(out_file, warn = FALSE), 20)
    m <- regmatches(lines, regexpr('^Exit code: [0-9]+', lines))
    if (length(m)) {
      exit_code <- as.integer(sub('^Exit code: ', '', tail(m, 1)))
      failed <- !is.na(exit_code) && exit_code != 0L
    }
  }
  list(failed = failed, exit_code = exit_code,
       out_file = if (file.exists(out_file)) out_file else NULL,
       err_file = if (file.exists(err_file) && file.info(err_file)$size > 0) err_file else NULL)
}
