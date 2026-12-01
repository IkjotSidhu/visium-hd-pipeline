<div align="center">

# Visium HD Spatial Analytics Pipeline
### **`antigravitydev` Edition** · *From Raw Space Ranger 4 Counts to Spatial Niches, Replicate-Safe Statistics & Loupe Exports*

[![Edition](https://img.shields.io/badge/branch-antigravitydev-6366f1?style=flat-square&logo=git&logoColor=white)](https://github.com/IkjotSidhu/visium-hd-pipeline/tree/antigravitydev)
[![Platform](https://img.shields.io/badge/10x_Visium_HD-Space_Ranger_4-0ea5e9?style=flat-square)](https://www.10xgenomics.com/platforms/visium)
[![Engine](https://img.shields.io/badge/R_4.4-Seurat_v5_%C2%B7_BANKSY_%C2%B7_DESeq2-10b981?style=flat-square)](renv.lock)
[![Resolutions](https://img.shields.io/badge/parallel_chains-8_%C2%B5m_%C2%B7_16_%C2%B5m_%C2%B7_cells-f59e0b?style=flat-square)](#architecture--job-topology)
[![License: MIT](https://img.shields.io/badge/license-MIT-64748b?style=flat-square)](LICENSE)

![Antigravity Edition Visium HD Spatial Analytics Workflow](assets/visium-hd-antigravity-banner.jpg)

*One YAML config · One launcher command · Parallel LSF chains for **8 µm bins, 16 µm bins, and segmented cells** · Built for multi-strip capture areas and honest biological replication (Naik Lab).*

[**Quick Start**](#quick-start) · [**What's New in `antigravitydev`**](#whats-new-in-antigravitydev) · [**Architecture**](#architecture--job-topology) · [**Recipes**](#recipes--configuration) · [**14-Step Reference**](#the-14-pipeline-steps) · [**FAQ**](FAQ.md)

</div>

---

## What's New in `antigravitydev`

This branch extends the core Naik Lab Visium HD pipeline with **five new analytical & translational stages**, **auto-scaled HPC scheduling**, and a **searchable, fault-tolerant HTML report**:

| Addition | Why It Matters |
|---|---|
| **Step 10 · Gene Signature Scoring** | Score curated marker panels or `.gmt` modules (`Seurat::AddModuleScore`) with cluster dotplots and 1st–99th percentile spatial H&E maps — zero custom post-hoc scripts. |
| **Step 11 · Replicate-Level Composition (`propeller`)** | Tests which clusters, BANKSY domains, RCTD cell types, or reviewed annotations expand/contract across conditions using empirical-logit/arcsin models at the **replicate** level (never pseudoreplicated spot counts), with paired donor consistency checks. |
| **Step 12 · Spatial Niche Co-localization** | Physical-distance-gated (`max_dist_um`) $k$-NN permutation tests within each tissue strip quantify homotypic clustering, heterotypic cell–cell contact enrichment, and condition-driven niche remodeling. |
| **Step 13 · 10x Loupe Browser Exports** | Losslessly strips merged library prefixes back to Space Ranger barcodes and writes drag-and-drop `<library_id>_loupe_categories.csv` + `<library_id>_loupe_umap.csv` files per capture area. |
| **Step 14 · Searchable Fault-Tolerant Dashboard** | Sticky resolution navigation, instant client-side search across figures/tables, and LSF `ended(...)` log inspection that flags failed jobs in red with direct `stderr`/`stdout` links. |
| **Decoupled `clustree` vs Gallery Sweeps** | Computes all 20 resolutions (`0.1–2.0`) on the sketch for `clustree` while rendering heavy H&E vector PDFs & marker heatmaps only for `output_resolutions` (~5× faster, ~12 GB less PDF bloat). |
| **Auto-Scaled LSF Memory & `-c` Preflight** | Reads `metrics_summary.csv` to scale per-core memory automatically on dense slides (>100k units), and validates every config/CSV/Space Ranger path up front with `run_pipeline.sh -c`. |

---

## Architecture & Job Topology

```mermaid
flowchart LR
    CFG["config.yaml + sample_sheet.csv"] --> S01["01 Assign Replicates & Strip Scans"]
    S01 --> C8["8 µm Chain (Steps 02–13)"]
    S01 --> C16["16 µm Chain (Steps 02–13)"]
    S01 --> CC["Segmented Cells Chain (Steps 02–13)"]

    subgraph PerResolution["Per-Resolution Parallel LSF Chain"]
      direction TB
      S02["02 Load, QC & SpotSweeper"] --> S03["03 Sketch, Harmony & Cluster"]
      S03 --> S04["04 Cluster Markers"]
      S04 --> S05["05 BANKSY Domains"]
      S05 --> S06["06 Pseudobulk DESeq2"]
      S06 --> S07["07 RCTD Deconvolution"]
      S07 --> S08["08 Fingerprinted Annotation"]
      S08 --> S09["09 Preranked fgsea"]
      S09 --> S10["10 Gene Signatures"]
      S10 --> S11["11 Differential Composition"]
      S11 --> S12["12 Spatial k-NN Niches"]
      S12 --> S13["13 Loupe Browser Export"]
    end

    C8 --> S14["14 Searchable index.html"]
    C16 --> S14
    CC --> S14
```

---

## Quick Start

### 1. Create your sample sheet
Copy [`sample_sheet_template.csv`](sample_sheet_template.csv) — **one row per tissue piece / biological replicate**:

| replicate_id | library_id | spaceranger_dir | donor | condition |
|---|---|---|---|---|
| D1_Control | Run1 | data/Run1 | D1 | Control |
| D1_Treated | Run1 | data/Run1 | D1 | Treated |
| D2_Control | Run2 | data/Run2 | D2 | Control |
| D2_Treated | Run2 | data/Run2 | D2 | Treated |

- `replicate_id` — unique name for the tissue strip/piece (the unit of biological replication)
- `library_id` — Space Ranger capture area (`outs/` run) holding that piece
- `spaceranger_dir` — folder containing `binned_outputs/` (and `segmented_outputs/` for SR4 cells)
- Any extra columns (`donor`, `condition`, `tissue`, `region`, ...) propagate automatically onto every bin/cell

### 2. Copy and customize the config
```bash
cp /path/to/visium-hd-pipeline/config_template.yaml config.yaml
```
At minimum set `sample_sheet`, and — when multiple strips share a capture area — set `replicates: layout: left_to_right` (or `top_to_bottom` / `manual`).

### 3. Preflight-check and launch
```bash
bash /path/to/visium-hd-pipeline/run_pipeline.sh config.yaml -c   # validate config, paths & auto-scaled LSF plan
bash /path/to/visium-hd-pipeline/run_pipeline.sh config.yaml      # submit parallel LSF job chains
```
Monitor jobs with `bjobs`; logs land in `output/logs/`. When complete, open **`output/index.html`**.

---

## Check These First

| Artifact | What It Verifies |
|---|---|
| `output/01_assign_replicates/figures/replicate_assignment_*.png` | Every tissue piece received the right `replicate_id` |
| `output/008um/02_load_qc/qc_report.html` | Retention by group/sample/replicate and filter breakdown |
| `output/008um/secondary_qc/spotsweeper/figures/spotsweeper_flagged_by_strip.png` | Local low-UMI / high-MT% spatial outliers (labelled, never dropped) |
| `output/008um/03_cluster/figures/umap_metadata_donor.png` | Donors mix cleanly after Harmony integration |
| `output/008um/06_pseudobulk_de/tables/pseudobulk_de_status.csv` | Which subsets were tested vs skipped (and exact statistical reason) |
| `output/008um/11_composition/tables/composition_results.csv` | Which clusters / cell types expanded or contracted across replicates |
| `output/008um/12_spatial_niches/figures/niche_heatmap_*.png` | Which cell types/clusters spatially co-localize vs avoid each other |
| `output/008um/13_loupe/tables/*_loupe_categories.csv` | Drag-and-drop overlays ready for 10x Loupe Browser |

*(Identical hierarchies are written under `016um/` and `cells/`.)*

---

## Recipes & Configuration

### Everyday CLI workflows
```bash
# Fast end-to-end smoke run on 10% of each replicate -> <output_dir>_test/
bash run_pipeline.sh config.yaml -t 0.1

# Validate config + Space Ranger folders and inspect auto-scaled memory table
bash run_pipeline.sh config.yaml -c

# Dry-run: print exact LSF bsub commands without submitting
bash run_pipeline.sh config.yaml -n

# Rerun specific steps or a single step (reuses saved checkpoints)
bash run_pipeline.sh config.yaml -s 06-14        # rerun from pseudobulk DE onward
bash run_pipeline.sh config.yaml -s 12           # rerun only spatial niche enrichment
bash run_pipeline.sh config.yaml -s 14           # rebuild output/index.html only

# Restrict to specific bin sizes / segmentation
bash run_pipeline.sh config.yaml -r 8
bash run_pipeline.sh config.yaml -r 16,cells
```

### Resolution sweeps without PDF bloat
`resolutions` runs on the sketch so `clustree` displays the full `0.1–2.0` hierarchy and `03_cluster.rds` stores all 20 columns, while `output_resolutions` selects which resolutions generate spatial H&E PDFs, marker heatmaps, and annotation templates:
```yaml
clustering:
  resolutions: [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3, 1.4, 1.5, 1.6, 1.7, 1.8, 1.9, 2.0]
  output_resolutions: [0.2, 0.5, 1.0, 1.5]
  main_resolution: 1.0
```

### Score custom gene signatures on tissue (Step 10)
```yaml
signatures:
  run: true
  sets:
    Stem_Crypt: [LGR5, OLFM4, ASCL2, RGMB]
    Inflammatory_Myeloid: [IL1B, TNF, CXCL8, S100A8, S100A9]
    Interferon_Response: [ISG15, IFIT1, IFIT3, MX1, OAS1]
  gmt_file: null                # or point to a versioned .gmt file
```

### Replicate-level differential composition (Step 11)
Uses `de$condition_col`, `de$reference`, `de$covariates`, and `de$covariate_policy` (`strict` vs `drop`) on empirical-logit (`propeller`) or arcsin-sqrt transformed proportions across clusters, BANKSY domains, RCTD types, and reviewed annotations:
```yaml
composition:
  run: true
  transform: logit              # logit | asin
  min_total_units: 50
```

### Spatial neighbourhood co-localization & niche remodeling (Step 12)
Builds a physical-distance-gated $k$-NN graph inside each tissue strip (`max_dist_um` prevents edges from jumping across tears or lumen gaps) and compares observed contacts against `n_perm` label permutations:
```yaml
spatial_niches:
  run: true
  k_neighbors: 15
  max_dist_um: 100
  n_perm: 200
  min_units_per_type: 20
```

### Import clusters, UMAP & annotations into 10x Loupe Browser (Step 13)
1. Open your Space Ranger `.cloupe` file in Loupe Browser (8 µm, 16 µm, or segmented cells).
2. **Categories:** *Import Categories* → select `output/008um/13_loupe/tables/<library_id>_loupe_categories.csv`.
3. **UMAP:** *Import Projections* → select `output/008um/13_loupe/tables/<library_id>_loupe_umap.csv`.

### QC, SpotSweeper, DE, Pathways, RCTD & Fingerprinted Annotations
```yaml
qc:
  min_counts: {"8": 50, "16": 100, cells: 50}
  max_mt_pct: 100               # 100 = off by default; SpotSweeper flags local high-MT% outliers without dropping

de:
  run: true
  condition_col: condition
  reference: Control
  covariates: [donor]           # paired design; strict policy skips confounded subsets rather than dropping covariates

pathways:
  gmt_file: metadata/gene_sets/reactome_human_v97.gmt
  collection: Reactome human pathways
  version: "97"

rctd:
  run: true
  reference_rds: /path/to/reference_seurat.rds
  celltype_col: cell_type
  reference_assay: RNA          # must hold raw integer counts (validated up front)

annotation:
  run: true
  mapping_files:
    "8":
      "1.0": metadata/annotations_8_res1.0.csv   # SHA-256 fingerprinted against clustering_key
```

---

## The 14 Pipeline Steps

| Step | Stage | Key Outputs |
|---|---|---|
| **01** | `01_assign_replicates` | Auto-detects (or manually maps) multi-strip capture areas; crops full-scan per-strip H&E via GDAL |
| **02** | `02_load_qc` | Standalone `qc_report.html`, Space Ranger overview, UMI-vs-genes OLS fits, SpotSweeper local outlier maps |
| **03** | `03_cluster` | Leverage-score sketch, Harmony integration, 20-level `clustree`, projected UMAPs, `unit_metadata.csv.gz` |
| **04** | `04_markers` | Wilcoxon/presto cluster markers on balanced sketch, top-3 dotplot, z-scored expression heatmap |
| **05** | `05_banksy` | Spatially informed BANKSY domain labels and hires/strip H&E domain maps |
| **06** | `06_pseudobulk_de` | Replicate-level DESeq2 (whole tissue + per cluster), donor-consistency audit, VST PCA & distance heatmaps |
| **07** | `07_rctd` | Content-addressed cached `spacexr` deconvolution weights, dominant-type maps & replicate composition |
| **08** | `08_annotation` | Fingerprinted `annotation_template.csv` + reviewed `broad_type`/`cell_state` maps & marker evidence |
| **09** | `09_pathways` | Preranked `fgseaMultilevel` on signed Wald statistics with explicit GMT manifest & leading-edge tables |
| **10** | `10_signatures` | Background-matched gene signature scores, cluster dotplots & 1st–99th percentile spatial H&E maps |
| **11** | `11_composition` | Replicate-level `propeller` empirical-logit / arcsin differential abundance across all groupings |
| **12** | `12_spatial_niches` | Distance-gated $k$-NN permutation contact enrichment z-scores, heatmaps & cross-condition shifts |
| **13** | `13_loupe` | Barcode-restored `<library_id>_loupe_categories.csv` and `<library_id>_loupe_umap.csv` per capture area |
| **14** | `14_report` | Portable, searchable `output/index.html` with LSF failure detection, inline tables & lazy-loaded galleries |

---

## Output Layout

```text
output/
├── 01_assign_replicates/        assignment tables, H&E overlays, strip_images/ (GDAL full-scan crops)
├── 008um/                       mirrored for 016um/ and cells/
│   ├── 02_load_qc/              qc_report.html, figures/, tables/
│   ├── 03_cluster/              clustree, metadata UMAPs, unit_metadata.csv.gz, res_<r>/ galleries
│   ├── 04_markers/res_<r>/      marker tables, dotplots, z-score heatmaps
│   ├── 05_banksy/res_<r>/       spatial domain tables & H&E maps
│   ├── 06_pseudobulk_de/        DESeq2 results, skip reasons, volcano, VST PCA (raw + covariate-regressed)
│   ├── 07_rctd/                 deconvolution weights, cache manifest, dominant-type maps
│   ├── 08_annotation/res_<r>/   fingerprinted templates, reviewed annotations & spatial maps
│   ├── 09_pathways/             fgsea results, coverage, gene_set_manifest.yaml
│   ├── 10_signatures/           module scores, cluster dotplots & spatial signature maps
│   ├── 11_composition/          replicate-level differential abundance results & effect plots
│   ├── 12_spatial_niches/       k-NN contact z-scores, interaction heatmaps & condition shifts
│   ├── 13_loupe/                <library_id>_loupe_categories.csv & <library_id>_loupe_umap.csv
│   ├── secondary_qc/            per-cluster QC boxplots + spotsweeper/ local outlier checks
│   └── rds/                     checkpointed objects + content-hashed rctd/ cache
├── 14_report/                   artifact_index.csv, params_used.yaml, sessionInfo.txt
├── index.html                   searchable single-page project overview
└── logs/                        LSF .out / .err logs per step & resolution
```

---

## Requirements & Testing

- **Minerva HPC:** `R/4.4.1` and `gdal/3.9.1` modules, using the prebuilt lab library (`r_library` in config).
- **Standalone / Portable:** Restore exact package versions anywhere via `renv::restore()` using [`renv.lock`](renv.lock).
- **Regression Suite:** Run syntax checks and all unit/integration suites with:
  ```bash
  Rscript tests/run_all.R
  ```
- **Further Reading:** See [**FAQ.md**](FAQ.md) for production lessons on Visium HD QC, lateral transcript bleed, cell segmentation biases, RCTD reference pitfalls, and small-$n$ statistics.
