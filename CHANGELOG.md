# Changelog

All notable changes to this capsule are documented in this file.

## 2026-12-10 (Slc17a7 QC)

- GMM source `spot_unmixing`: for assets from hcr-spot-unmixing 0.2.6 on (its `metrics.json`
  `code_version`, with the R1 floor applied), the asset's brightness-floored R1 main counts are used;
  the intensity ≥ 200 recount from `spots/unmixed_spots_R1.parquet` is kept for older assets.
- New preset keys `gmm_slc17a7_rule` (`fixed` | `relative`) and `gmm_slc17a7_fraction`. `relative`
  removes gated cells with Slc17a7 above `fraction` × the median of excitatory cells (above the
  excitatory mode's foot); the `spot_unmixing` preset uses it with 0.5. The fixed 150 cut removed
  31k of 41.5k gated cells in 790322 (large Pvalb / Sst cells collect neighbouring Slc17a7 spots).
  Other presets keep `fixed` / 150. `inputs.json` records the cut (`slc17a7_qc`) and the R1 count
  source (`r1_counts`).

## 2026-12-10

- Added the **hcr-spot-unmixing** input. GMM source `spot_unmixing` (first in `auto`) reads the
  asset's wide unmixed `cell_by_gene/cell_by_gene.parquet` and recounts R1 Slc17a7 from
  `spots/unmixed_spots_R1.parquet` with the ≥ 200 intensity floor. Outputs are named
  `unmixed_*_spot-unmixing`; `inputs.json` records the `table_type`, which `cell_typing_table.py`
  uses to find the labels.
- `--spots spot_unmixing`: the GMM runs first and MapMyCells / Tasic read its all-cells /
  inhibitory tables. The GMM now always runs before MapMyCells and Tasic.
- Added the `spot_unmixing` preset (all three strategies); the app panel lists it and the new
  `--gmm-source` choice.
- The derived asset name passes a `<project>_spot-unmixing_<ts>` source's prefix on.

## 2026-09-25

- Added the **inhibitory GMM** strategy (`--run-inhibitory-gmm`, [code/inhibitory_gmm/](code/inhibitory_gmm/)),
  ported from `run_inhibitory_cell_analysis` in `hcr-pairwise-spot-unmixing`: mixed all-rounds
  cell × gene → per-gene GMM inhibitory gating → Slc17a7 ≤ 150 QC → k-means clusters.
  Inputs come from a pairwise-unmixing asset, a spot-parquet asset, or processed round assets
  (`--gmm-source`), so no pairwise-unmixing run is needed.
- `mixed_cluster_labels_*.csv` now carries `cell_id`; GMM thresholds are saved as a CSV.
- Added `--config` presets in [code/configs/](code/configs/) (`mapmycells`, `tasic_superclusters`,
  `p3_mixed_inhibitory_gmm`, `p3_mixed_inhibitory_gmm_no_gfp`). Explicit arguments override the preset.
  On 839909 (pan-neuronal GFP) the GFP gate passes 60% of the full preset's inhibitory calls on
  GFP alone; the `no_gfp` preset drops it.
- App panel: added `--config`, `--run-inhibitory-gmm`, `--gmm-spots` and `--gmm-source`; removed
  the `--run-*` and `--spots` defaults so an untouched panel does not override a preset.
- `cell_typing_table.csv` gains `kmean_cluster_<k>` / `gmm_inhibitory_positive` when the GMM strategy ran.
- Added inhibitory **subclasses and subtypes** ([code/inhibitory_gmm/subtypes.py](code/inhibitory_gmm/subtypes.py)):
  Pvalb/Sst/Vip/Other from GMM positivity, fixed-k subtypes per subclass on log1p counts
  (GFP, Slc17a7, Gad2 excluded), an all-gene k-means, three per-cell tables and three raw-count
  heatmaps under `inhibitory_gmm/subtypes/`. On in `p3_mixed_inhibitory_gmm_no_gfp`
  (Pvalb 1, Sst 3, Vip 3, Other 2; all-gene k = 10); adds `gmm_subclass` / `gmm_subtype` to
  `cell_typing_table.csv`.
- Added **cell classes** for every cell ([code/inhibitory_gmm/classes.py](code/inhibitory_gmm/classes.py)):
  Inhibitory (takes precedence) / Excitatory (Slc17a7 GMM threshold) / Unassigned. The root
  `cell_typing_table.csv` then covers all cells with `class`, `subclass`, `subtype`,
  `subtype_silhouette` (per-cell silhouette within the subclass), `gmm_inhibitory_positive`,
  `slc17a7_positive` first, and [code/cell_typing_table.md](code/cell_typing_table.md) (procedure
  and column reference) is copied beside it. On in `p3_mixed_inhibitory_gmm_no_gfp`.
- Added unit tests under `tests/`.

## 2026-05-28

- Added spot-mode input selection to [code/run_capsule.py](code/run_capsule.py) with `--spots {filtered|all_spots}`.
- Default behavior now runs taxonomy mapping on `filtered` spots.
- Added `all_spots` mode for taxonomy mapping runs.
- Implemented CSV resolution for both inhibitory and all-cells inputs using the new folder/file naming convention:
  - `inhibitory_cells_unmixed_filtered/unmixed_inhibitory_cells_filtered.csv`
  - `all_cells_unmixed_filtered/unmixed_all_cells_filtered.csv`
  - `inhibitory_cells_unmixed_all_spots/unmixed_inhibitory_cells_all_spots.csv`
  - `all_cells_unmixed_all_spots/unmixed_all_cells_all_spots.csv`
- Kept backward-compatible fallback support for legacy paths:
  - `inhibitory_cells_unmixed/unmixed_inhibitory_cells.csv`
  - `all_cells_unmixed/unmixed_all_cells.csv`
  - `unmixed_cell_by_gene_all_rounds.csv` (all-cells fallback)
- Updated output folder naming to include spot mode to avoid collisions:
  - `inhibitory_cells_filtered`, `all_cells_filtered`
  - `inhibitory_cells_all_spots`, `all_cells_all_spots`

## 2026-05-14

- Spectral ratio metrics and nn5 density computed on full pre-split spot population.
- Both unmixed and removed spots now carry matching QC columns.

## 2026-05-13

- Added neighbor ratio QC metrics.
- Added all-rounds parquet export.
- Added AnnData cell-by-gene output.
