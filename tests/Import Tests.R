# CytoPb: Import Tests
# Tests every CytoPb_0 import script on the synthetic data made by
# "tests/Make Synthetic Test Data.R", then optionally runs scripts 1-3 on the
# imported images and compares the cell type maps with the ground truth.

# Run from the repository root, e.g.
#   Rscript "tests/Import Tests.R"
# Each dataset is copied to a temporary working folder and every CytoPb script
# runs in a fresh R process, so the repository and test_data are not changed.
# output: a summary of checks printed to the console, and the location of the
# temporary working folders to inspect.

suppressMessages(library(cytomapper))

synthetic_root <- "test_data/synthetic"
run_pipeline <- TRUE     # also run scripts 1-3 and compare with the ground truth

if(!dir.exists(synthetic_root)){
  stop("Run tests/Make Synthetic Test Data.R first.")
}

tests <- data.frame(
  dataset = c("imc_txt", "codex_tif", "single_plane_tifs", "qptiff"),
  script  = c("CytoPb_0 Import IMC txt data.R", "CytoPb_0 Import CODEX tif data.R",
              "CytoPb_0 Import Single plane tifs.R", "CytoPb_0 Import qptiff data.R"),
  package = c("imcRtools", "cytomapper", "EBImage", "RBioFormats"),
  image_scale_umperpixel = c(1, 0.75488, 1, 0.4988 * 2))

# marker names expected in panel.csv (keep == 1) after each import, in order
expected_keep <- list(
  imc_txt = c("CD45", "Vimentin", "PanCK", "CD31", "CD4", "CD20", "CD8", "Ki67", "CD3", "DNA"),
  codex_tif = c("HOECHST1", "CD45", "CD3", "CD4", "CD8", "CD20", "PanCK", "Vimentin", "CD31", "Ki67", "DRAQ5"),
  single_plane_tifs = sort(c("DNA", "CD45", "CD3", "CD4", "CD8", "CD20", "PanCK", "Vimentin", "CD31", "Ki67")),
  qptiff = c("DAPI", "Opal 480", "Opal 520", "Opal 570", "Opal 620", "Opal 690", "Opal 780", "Sample AF"))

# which ground truth cell types (label numbers in celltype_label_key.csv) are positive for each marker
positive_types <- list(DNA = 1:6, HOECHST1 = 1:6, DRAQ5 = 1:6, DAPI = 1:6,
                       CD45 = 2:4, CD3 = 2:3, CD4 = 2, CD8 = 3, CD20 = 4,
                       PanCK = 1, Vimentin = 5:6, CD31 = 5)
qptiff_markers <- c("DAPI" = "DAPI", "Opal 520" = "CD3", "Opal 570" = "CD8",
                    "Opal 620" = "CD20", "Opal 690" = "PanCK", "Opal 780" = "CD31")

rscript <- file.path(R.home("bin"), "Rscript")
repo <- getwd()
results <- data.frame(dataset = character(), check = character(), result = character())
record <- function(dataset, check, ok, detail = ""){
  r <- ifelse(isTRUE(ok), "PASS", "FAIL")
  if(nzchar(detail)) r <- paste(r, "-", detail)
  results[nrow(results) + 1, ] <<- c(dataset, check, r)
  cat(sprintf("  %-28s %s\n", check, r))
}

# Run some R code in a fresh R process with working_folder set, return TRUE on success
runInFreshR <- function(working_folder, code, log_name){
  driver <- tempfile(fileext = ".R")
  writeLines(c(paste0("setwd('", repo, "')"),
               paste0("working_folder <- '", working_folder, "'"),
               code), driver)
  log <- paste0(working_folder, "/", log_name)
  status <- system2(rscript, shQuote(driver), stdout = log, stderr = log, stdin = "")
  status == 0
}

lastLines <- function(file, n = 3){
  l <- readLines(file, warn = F)
  l <- l[!grepl("built under R version|^Warning message|^In addition", l)]
  paste(trimws(tail(l[nzchar(trimws(l))], n)), collapse = " | ")
}

# Raw pixel values of the kept channels as [x, y, channel], read directly from
# the raw files to check that each import keeps the original values
readRawValues <- function(dataset, wf, image_name, keep_names){
  raw_files <- list.files(file.path(wf, "raw"), recursive = T, full.names = T)
  if(dataset == "imc_txt"){
    d <- read.delim(raw_files[basename(raw_files) == paste0(image_name, ".txt")], check.names = F)
    cols <- sapply(keep_names, function(n) grep(paste0("-", n, "("), names(d), fixed = T))
    return(array(as.matrix(d[, cols]), dim = c(max(d$X) + 1, max(d$Y) + 1, length(keep_names))))
  }
  if(dataset == "codex_tif"){
    pages <- tiff::readTIFF(raw_files[basename(raw_files) == paste0(image_name, ".tif")], all = T, as.is = T)
    channel_names <- sub(" - .*", "", readLines(file.path(wf, "channelNames.txt")))
    pages <- pages[match(keep_names, channel_names)]
  } else if(dataset == "single_plane_tifs"){   # float tiffs, read unscaled
    pages <- lapply(keep_names, function(n)
      tiff::readTIFF(file.path(wf, "raw", image_name, paste0(n, ".tiff"))))
  } else {   # qptiff, the resolution 2 pages follow the full resolution channels and the thumbnail
    pages <- tiff::readTIFF(raw_files[basename(raw_files) == paste0(image_name, ".qptiff")], all = T, as.is = T)
    n <- length(keep_names)
    pages <- pages[(n + 2):(2*n + 1)]
  }
  simplify2array(lapply(pages, t))   # tiff rows are y
}
# multiplier to get from loadImages values of the img tiffs back to raw values
img_scale <- c(imc_txt = 65535, codex_tif = 65535, single_plane_tifs = 2^16, qptiff = 65535)

readLabels <- function(file, dims){
  # ground truth labels, resampled (nearest) to the size of an imported image
  g <- round(loadImages(file)[[1]] * 65535)
  xi <- round(seq(1, dim(g)[1], length.out = dims[1]))
  yi <- round(seq(1, dim(g)[2], length.out = dims[2]))
  g[xi, yi]
}

# not in tempdir(), which is deleted when this R session ends
work_root <- file.path(dirname(tempdir()),
                       paste0("CytoPb_import_tests_", format(Sys.time(), "%Y%m%d_%H%M%S")))
dir.create(work_root)

for(t in 1:nrow(tests)){

  dataset <- tests$dataset[t]
  cat("\n", dataset, "\n", sep = "")

  if(!requireNamespace(tests$package[t], quietly = TRUE)){
    record(dataset, "import", FALSE, paste("package", tests$package[t], "is not installed"))
    next
  }

  wf <- normalizePath(file.path(work_root, dataset), winslash = "/", mustWork = F)
  file.copy(file.path(synthetic_root, dataset), work_root, recursive = T)

  # ---- Import ----
  code <- paste0("source('", tests$script[t], "')")
  ok <- runInFreshR(wf, code, "import_log.txt")
  record(dataset, "import runs", ok, ifelse(ok, "", lastLines(file.path(wf, "import_log.txt"))))
  if(!ok) next

  # ---- panel.csv ----
  panel <- read.csv(file.path(wf, "panel.csv"))
  keep_names <- panel$name[panel$keep == 1]
  record(dataset, "panel.csv kept channels", identical(keep_names, expected_keep[[dataset]]),
         paste(keep_names, collapse = ","))
  extra_panels <- list.files(wf, pattern = "^panel_.*\\.csv$")
  extra_panels <- extra_panels[extra_panels != "panel_with_markers.csv"]
  record(dataset, "no mismatched panel files", length(extra_panels) == 0,
         paste(extra_panels, collapse = ","))

  # ---- img tiffs ----
  img_files <- list.files(file.path(wf, "img"), pattern = "\\.tiff?$", full.names = T)
  record(dataset, "one img tiff per raw image", length(img_files) == 2,
         paste(basename(img_files), collapse = ","))

  gt_files <- list.files(file.path(wf, "ground_truth"), pattern = "_celltype_labels\\.tif$", full.names = T)
  channel_markers <- if(dataset == "qptiff") qptiff_markers[keep_names] else keep_names

  for(f in img_files){
    image_name <- sub("\\.tiff?$", "", basename(f))
    img <- loadImages(f)[[1]]
    if(length(dim(img)) == 2) dim(img) <- c(dim(img), 1)
    record(dataset, paste(image_name, "channels"), dim(img)[3] == length(keep_names),
           paste(dim(img), collapse = "x"))

    record(dataset, paste(image_name, "has signal"), all(apply(img, 3, max) > 0),
           paste("max per channel", paste(signif(apply(img, 3, max), 2), collapse = ",")))

    # the img tiff should have the raw values, integer counts exactly
    raw_values <- readRawValues(dataset, wf, image_name, keep_names)
    imported <- img * img_scale[[dataset]]
    if(dataset != "single_plane_tifs") imported <- round(imported)
    if(!identical(dim(imported), dim(raw_values))){
      record(dataset, paste(image_name, "pixel values kept"), FALSE,
             paste("raw is", paste(dim(raw_values), collapse = "x")))
    } else {
      err <- abs(imported - raw_values) / pmax(abs(raw_values), 1)
      record(dataset, paste(image_name, "pixel values kept"), max(err) < 1e-3,
             paste0("max relative error ", signif(max(err), 2), ", ",
                    round(100 * mean(err >= 1e-3), 1), "% of values changed"))
    }

    # each marker should be brighter in its positive cell types, which also
    # shows the channels are in the right order and not duplicated
    gt <- gt_files[startsWith(basename(gt_files), paste0(image_name, "_celltype"))]
    if(length(gt) != 1) next
    labels <- readLabels(gt, dim(img))
    contrast <- sapply(seq_along(keep_names), function(k){
      m <- channel_markers[k]
      if(is.na(m) || is.null(positive_types[[m]])) return(NA)
      pos <- labels %in% positive_types[[m]]
      mean(img[,,k][pos]) / mean(img[,,k][!pos])
    })
    names(contrast) <- keep_names
    tested <- !is.na(contrast)
    record(dataset, paste(image_name, "marker contrast"), all(contrast[tested] > 1.5),
           paste(paste0(names(contrast)[tested], "=", round(contrast[tested], 1)), collapse = ","))
    identical_channels <- sum(duplicated(lapply(1:dim(img)[3], function(k) img[,,k])))
    record(dataset, paste(image_name, "channels differ"), identical_channels == 0,
           ifelse(identical_channels == 0, "", paste(identical_channels, "duplicated channels")))
  }

  if(!run_pipeline) next

  # ---- Scripts 1-3 ----
  if(dataset == "qptiff"){   # the user would name the markers in panel.csv
    file.copy(file.path(wf, "panel_with_markers.csv"), file.path(wf, "panel.csv"), overwrite = T)
  }
  code <- c(paste0("image_scale_umperpixel <- ", tests$image_scale_umperpixel[t]),
            "probability_threshold <- 0.1",
            "source('CytoPb_1 Determine Channel Ranges.R')",
            "source('CytoPb_2 Channel Probabilities.R')",
            "source('CytoPb_3 Cell Type Probabilities.R')")
  ok <- runInFreshR(wf, code, "pipeline_log.txt")
  record(dataset, "scripts 1-3 run", ok, ifelse(ok, "", lastLines(file.path(wf, "pipeline_log.txt"))))
  if(!ok) next

  # pixel agreement of the most likely cell type with the ground truth, inside cells
  key <- read.csv(file.path(wf, "ground_truth", "celltype_label_key.csv"))
  for(f in img_files){
    image_name <- sub("\\.tiff?$", "", basename(f))
    load(file.path(wf, "CellType_Results", "objects", paste0(image_name, "_celltype_probability_maps.RData")))
    ct <- celltype_probability_maps
    predicted <- dimnames(ct)[[3]][apply(ct, c(1, 2), which.max)]
    gt <- gt_files[startsWith(basename(gt_files), paste0(image_name, "_celltype"))]
    labels <- readLabels(gt, dim(ct))
    truth <- key$type[match(labels, key$label)]
    in_scope <- !is.na(truth) & truth %in% dimnames(ct)[[3]]
    accuracy <- mean(predicted[in_scope] == truth[in_scope])
    record(dataset, paste(image_name, "cell type accuracy"), accuracy > 0.7,
           paste0(round(100 * accuracy), "% of cell pixels"))
  }
}

cat("\nSummary\n")
print(table(results$dataset, sub(" .*", "", results$result)))
cat("\nWorking folders and logs are in:", work_root, "\n")
