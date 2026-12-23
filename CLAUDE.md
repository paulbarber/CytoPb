# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

CytoPb is a set of R scripts (not an R package) for segmentation-free, gating-free cell typing of multiplexed images (IMC, CODEX, IF). Marker intensities are turned into per-pixel probabilities of positivity, then combined with fuzzy logic into per-pixel cell type probability maps, which feed neighbourhood and cell-type proximity analysis. Paper: https://www.biorxiv.org/content/10.1101/2023.07.26.550516v1. Licence: GPL v2+.

## Running

There is no build, lint or test runner. Scripts are run with `source()` from an R session whose **working directory is the repo root**, because they `source("R/...")` with relative paths. The data lives elsewhere, in `working_folder`.

- `CytoPb_RUN ALL.R` is the template driver: it sets `working_folder` and options as globals, then sources the numbered scripts in order. Users copy and edit it per dataset.
- Any script run alone with no `working_folder` defined pops up `choose.dir()` (Windows-only).
- From a shell: `Rscript -e "setwd('C:/Devel/CytoPb'); working_folder <- 'D:/data1'; source('CytoPb_1 Determine Channel Ranges.R')"`.
- Dependencies are Bioconductor/CRAN: cytomapper, EBImage, imcRtools, RBioFormats (qptiff import), ggplot2, strex, umap, tidyr, Polychrome, dbscan.
- R 4.3.1 at `C:/Program Files/R/R-4.3.1/bin/Rscript.exe` has all of the dependencies above installed (dbscan not checked).
- **Import tests:** `Rscript "tests/Make Synthetic Test Data.R"` writes small synthetic tissue datasets with ground truth to `test_data/synthetic/<format>/`, one per import format: `imc_txt`, `codex_tif`, `single_plane_tifs` and `qptiff`. Next, `Rscript "tests/Import Tests.R"` copies each dataset to a temporary folder, runs its import script and then scripts 1–3, each in a fresh R process, and prints PASS/FAIL checks: panel channels, channel order and contrast, imported pixel values matching the raw files, and per-pixel cell type accuracy against the ground truth. The tests should report all PASS; run them after changing any script 0–3. `test_data/CytoPb_RUN ALL.R` is a driver that runs the whole pipeline, including 4 and 4a, in place on one synthetic dataset. If `CellType_Results/` already exists there, script 3 stops under `Rscript` unless `overwrite_results = TRUE` is set.
- `tests/Overlap Signal Scale Tests.R` is an exploratory script for choosing the blur sigma, not an automated test.

## Pipeline architecture

Numbered scripts are stages. Each one reads and extends shared state in the data folder:

0. **Import** (`CytoPb_0 Import *.R`, one per input format): `raw/` → multi-channel tiffs in `img/` plus `panel.csv` (columns `channel,name,keep`). If a `panel.csv` already exists it is used, not regenerated.
1. **Channel ranges**: estimates the negative and positive intensity for each channel and image, from a simple threshold (`estimateNegPosValue`) or, with `use_blob_ranges = TRUE`, from peaks of the blurred channel split into negative and positive groups (`estimateNegPosFromBlobs`; positive is `NA` when none are found). Writes `pos_value_table.csv` and `neg_value_table.csv`, then **creates** `CytoPb.RData` with `save.image()`.
2. **Channel probabilities**: loads `CytoPb.RData` and re-reads the pos/neg tables (users edit `pos_value_table.csv` by hand between 1 and 2). Writes the channel probability maps to `objects/` and QC images to `channel_png/`. Setting `TEST_specific_channel` / `TEST_specific_image` runs a quick subset into `channel_png_TEST/`.
3. **Cell type probabilities**: combines the channel maps using `cell_type_matrix.csv` (1 = must be positive, -1 = must be negative, blank = don't care) and the optional `cell_type_colours.txt`. Writes to `CellType_Results/`, including the cell type map objects in `CellType_Results/objects/`. If that folder already exists it asks for `y` (interactive sessions only). When not interactive it stops, unless `overwrite_results = TRUE` is set. If the matrix is missing, it writes a template and stops.
4. **Neighbourhoods** (experimental): grids the cell type maps and clusters them with UMAP or k-means. 4a, **Proximity**: a scale-space overlap signature for each pair in `cell_type_pairs`.
- 2a/2b: unfinished pixel/gridded UMAP exploration.

Key conventions when editing scripts:
- **State passes between stages through `CytoPb.RData`**: each script does `load(global_data_filename)` and, except for 4a, saves the whole workspace again at the end with `save.image()`. Any variable left in the global environment persists into later stages.
- **Option pattern**: a user option is a global variable that is checked with `exists()`, copied to an internal name, then `rm()`'d so it doesn't get baked into `CytoPb.RData` and override a later re-run (e.g. `probability_threshold` → `prob_threshold`, `use_global_ranges` → `use_global`). Follow the same pattern for new options.
- Per-image probability maps are 3D arrays (x, y, channel or cell type) saved as `.RData` through the helpers in `R/objects.R` (`save/loadChannelMapObject`, `save/loadCellTypeMapObject`). These need `objects_folder` / `celltype_objects_folder` to be defined.
- `R/` holds helper functions that the scripts source: `estimateNegPosValue`, `estimateNegPosFromBlobs`, `plotPosValues`, `binImage`, `kmeansAICBIC` and `objects`.
- `example_input_files/` shows the expected formats of `panel.csv`, `cell_type_matrix.csv` and `cell_type_colours.txt`.
