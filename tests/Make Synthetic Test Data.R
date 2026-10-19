# CytoPb: Make Synthetic Test Data
# Small synthetic multiplexed images of tissue with known cell types,
# written in the raw formats expected by each of the CytoPb_0 import scripts.

# Run from the repository root, e.g.
#   Rscript "tests/Make Synthetic Test Data.R"
# output: test_data/synthetic/<format>/  one CytoPb working folder per format
#   imc_txt/            raw/<sample>/<ROI>.txt          (CytoPb_0 Import IMC txt data.R)
#   codex_tif/          raw/*.tif + channelNames.txt    (CytoPb_0 Import CODEX tif data.R)
#   single_plane_tifs/  raw/<image>/<marker>.tiff       (CytoPb_0 Import Single plane tifs.R)
#   qptiff/             raw/*.qptiff                    (CytoPb_0 Import qptiff data.R)
# Each folder also gets cell_type_matrix.csv, cell_type_colours.txt and a
# ground_truth folder (per pixel cell type label tiff and a table of cells).

# The tissue is simulated in um, so the same tissue can be rasterised at the
# pixel size of each modality. There is a tumour region (PanCK+) and a stroma
# with T cells (CD8 enriched near the tumour edge), B cells, endothelium and
# fibroblasts. Ki67 marks a subset of the tumour and T cells.

suppressMessages(library(EBImage))

out_root <- "test_data/synthetic"
field_um <- 200    # side of the square field of view
images_to_make <- list(list(name = "SynthA", seed = 1, tumour_fraction = 0.5),
                       list(name = "SynthB", seed = 2, tumour_fraction = 0.3))

markers <- c("DNA", "CD45", "CD3", "CD4", "CD8", "CD20",
             "PanCK", "Vimentin", "CD31", "Ki67")

# cell types, their markers and where in the cell the marker is
cell_types <- data.frame(
  type   = c("Tumour", "CD4Tcell", "CD8Tcell", "Bcell", "Endothelium", "Fibroblast"),
  radius = c(6, 4, 4, 4, 5, 5),
  colour = c("Magenta", "Green", "Red", "Yellow", "Cyan", "Blue"))
cell_markers <- list(
  Tumour      = c(PanCK = "cyto"),
  CD4Tcell    = c(CD45 = "mem", CD3 = "mem", CD4 = "mem"),
  CD8Tcell    = c(CD45 = "mem", CD3 = "mem", CD8 = "mem"),
  Bcell       = c(CD45 = "mem", CD20 = "mem"),
  Endothelium = c(CD31 = "mem", Vimentin = "cyto"),
  Fibroblast  = c(Vimentin = "cyto"))

# cell type matrix for script 3, 1 = positive, -1 = negative
ct_matrix_entries <- list(
  Tumour      = c(PanCK = 1, CD45 = -1),
  CD4Tcell    = c(CD3 = 1, CD4 = 1),
  CD8Tcell    = c(CD3 = 1, CD8 = 1),
  Bcell       = c(CD20 = 1, CD3 = -1),
  Endothelium = c(CD31 = 1),
  Fibroblast  = c(Vimentin = 1, CD31 = -1, CD45 = -1))


# ---------------- Tissue simulation ----------------

simulateTissue <- function(seed, tumour_fraction){

  set.seed(seed)

  # cell centres by dart throwing with a minimum spacing
  min_d <- 9
  pts <- matrix(runif(2, 0, field_um), ncol = 2)
  for(k in 1:6000){
    p <- runif(2, 0, field_um)
    if(min((pts[,1]-p[1])^2 + (pts[,2]-p[2])^2) > min_d^2) pts <- rbind(pts, p)
  }
  cells <- data.frame(id = 1:nrow(pts), x_um = pts[,1], y_um = pts[,2])

  # wavy tumour boundary, d is the signed distance (um) into the stroma
  boundary <- tumour_fraction * field_um + 12 * sin(cells$y_um / 20)
  d <- cells$x_um - boundary

  # stroma composition, CD8 T cells are attracted to the tumour edge
  # B cells form a follicle-like cluster
  follicle <- c(0.85, 0.75) * field_um
  df <- sqrt((cells$x_um - follicle[1])^2 + (cells$y_um - follicle[2])^2)
  type <- character(nrow(cells))
  for(k in 1:nrow(cells)){
    if(d[k] < 0){
      type[k] <- "Tumour"
    } else {
      w <- c(CD4Tcell = 0.25,
             CD8Tcell = 0.05 + 0.6 * exp(-d[k] / 20),
             Bcell = 0.05 + 1.5 * exp(-df[k] / 25),
             Endothelium = 0.1,
             Fibroblast = 0.3)
      type[k] <- sample(names(w), 1, prob = w)
    }
  }
  cells$type <- type
  cells$radius_um <- cell_types$radius[match(type, cell_types$type)] * runif(nrow(cells), 0.85, 1.15)
  p_ki67 <- ifelse(type == "Tumour", 0.35, ifelse(type %in% c("CD4Tcell", "CD8Tcell"), 0.1, 0.02))
  cells$Ki67 <- runif(nrow(cells)) < p_ki67
  # cell to cell variation in expression
  cells$brightness <- rlnorm(nrow(cells), 0, 0.3)

  cells
}

# Rasterise the tissue to noise-free marker images (0-1 scale) at a pixel size
# Returns list of the marker array [x, y, marker] and the cell type label image
rasteriseTissue <- function(cells, px_um, blur_um){

  n <- round(field_um / px_um)
  centres <- (1:n - 0.5) * px_um

  label <- matrix(0L, n, n)    # cell id at each pixel
  rr <- matrix(Inf, n, n)      # distance from the cell centre / radius
  for(k in 1:nrow(cells)){
    r <- cells$radius_um[k]
    xi <- which(abs(centres - cells$x_um[k]) <= r)
    yi <- which(abs(centres - cells$y_um[k]) <= r)
    if(length(xi) == 0 || length(yi) == 0) next
    d <- sqrt(outer((centres[xi] - cells$x_um[k])^2, (centres[yi] - cells$y_um[k])^2, "+")) / r
    closer <- d < 1 & d < rr[xi, yi]
    rr[xi, yi][closer] <- d[closer]
    label[xi, yi][closer] <- k
  }

  in_cell <- label > 0
  compartment <- list(
    nuc  = in_cell & rr < 0.6,
    cyto = in_cell & rr >= 0.6,
    mem  = in_cell & rr >= 0.7)

  brightness <- matrix(0, n, n)
  brightness[in_cell] <- cells$brightness[label[in_cell]]
  pixel_type <- matrix("", n, n)
  pixel_type[in_cell] <- cells$type[label[in_cell]]

  signal <- array(0, dim = c(n, n, length(markers)), dimnames = list(NULL, NULL, markers))
  signal[,,"DNA"] <- compartment$nuc * brightness
  ki67_cell <- matrix(FALSE, n, n)
  ki67_cell[in_cell] <- cells$Ki67[label[in_cell]]
  signal[,,"Ki67"] <- compartment$nuc * ki67_cell * brightness
  for(ct in names(cell_markers)){
    m <- cell_markers[[ct]]
    for(marker in names(m)){
      sel <- compartment[[m[[marker]]]] & pixel_type == ct
      signal[,,marker] <- signal[,,marker] + sel * brightness
    }
  }

  # optical / ablation spot blur
  sigma_px <- blur_um / px_um
  if(sigma_px > 0.3){
    for(i in seq_along(markers)) signal[,,i] <- gblur(signal[,,i], sigma = sigma_px, boundary = 0)
  }

  type_label <- matrix(0L, n, n)
  type_label[in_cell] <- match(cells$type[label[in_cell]], cell_types$type)

  list(signal = signal, type_label = type_label)
}


# ---------------- File writers ----------------

u16 <- function(x) writeBin(as.integer(x), raw(), size = 2, endian = "little")
u32 <- function(x) writeBin(as.integer(x), raw(), size = 4, endian = "little")

# Minimal baseline TIFF writer, one uncompressed strip per page.
# planes is a list of [x, y] matrices, written as 16 bit unsigned or 32 bit float.
# Optional per page ImageDescription and NewSubfileType, and a Software tag,
# are needed to make a qptiff that Bio-Formats will recognise.
writeTiff <- function(filename, planes, bits = 16, px_um = 1,
                      descriptions = NULL, subfile_types = NULL, software = NULL){

  chunks <- list()
  pos <- 0
  add <- function(r){
    if(length(r) %% 2) r <- c(r, as.raw(0))   # keep word alignment
    chunks[[length(chunks) + 1]] <<- r
    pos <<- pos + length(r)
  }
  entry <- function(tag, type, count, value) c(u16(tag), u16(type), u32(count), value)
  short <- function(v) c(u16(v), u16(0))

  add(c(charToRaw("II"), u16(42), u32(0)))   # first IFD offset patched below
  ifd_offsets <- vector()
  next_pointer_positions <- vector()

  for(i in seq_along(planes)){
    p <- planes[[i]]
    width <- dim(p)[1]
    height <- dim(p)[2]

    data_offset <- pos
    if(bits == 16){
      data <- writeBin(as.integer(round(pmin(pmax(p, 0), 65535))), raw(), size = 2, endian = "little")
    } else {
      data <- writeBin(as.numeric(p), raw(), size = 4, endian = "little")
    }
    add(data)

    resolution_offset <- pos    # pixels per cm
    add(c(u32(round(1e7 / px_um)), u32(1000)))

    text_offset <- function(s){
      o <- pos
      add(c(charToRaw(s), as.raw(0)))
      o
    }
    if(!is.null(descriptions)) desc_offset <- text_offset(descriptions[i])
    if(!is.null(software)) software_offset <- text_offset(software)

    e <- list()
    if(!is.null(subfile_types)) e[[length(e)+1]] <- entry(254, 4, 1, u32(subfile_types[i]))
    e[[length(e)+1]] <- entry(256, 4, 1, u32(width))
    e[[length(e)+1]] <- entry(257, 4, 1, u32(height))
    e[[length(e)+1]] <- entry(258, 3, 1, short(bits))
    e[[length(e)+1]] <- entry(259, 3, 1, short(1))
    e[[length(e)+1]] <- entry(262, 3, 1, short(1))
    if(!is.null(descriptions)) e[[length(e)+1]] <- entry(270, 2, nchar(descriptions[i]) + 1, u32(desc_offset))
    e[[length(e)+1]] <- entry(273, 4, 1, u32(data_offset))
    e[[length(e)+1]] <- entry(277, 3, 1, short(1))
    e[[length(e)+1]] <- entry(278, 4, 1, u32(height))
    e[[length(e)+1]] <- entry(279, 4, 1, u32(length(data)))
    e[[length(e)+1]] <- entry(282, 5, 1, u32(resolution_offset))
    e[[length(e)+1]] <- entry(283, 5, 1, u32(resolution_offset))
    e[[length(e)+1]] <- entry(296, 3, 1, short(3))
    if(!is.null(software)) e[[length(e)+1]] <- entry(305, 2, nchar(software) + 1, u32(software_offset))
    e[[length(e)+1]] <- entry(339, 3, 1, short(ifelse(bits == 16, 1, 3)))

    ifd_offsets[i] <- pos
    next_pointer_positions[i] <- pos + 2 + 12 * length(e)
    add(c(u16(length(e)), unlist(e), u32(0)))
  }

  out <- unlist(chunks)
  out[5:8] <- u32(ifd_offsets[1])
  for(i in seq_along(planes)[-1]){
    out[next_pointer_positions[i-1] + 1:4] <- u32(ifd_offsets[i])
  }
  writeBin(out, filename)
}

# Fluidigm/Standard BioTools MCD viewer txt export
writeIMCtxt <- function(filename, counts, columns){
  n <- dim(counts)[1]
  xy <- expand.grid(X = 0:(n-1), Y = 0:(n-1))   # X fastest
  df <- data.frame(Start_push = 0:(nrow(xy)-1) * 400,
                   End_push = 0:(nrow(xy)-1) * 400 + 399,
                   Pushes_duration = 400,
                   X = xy$X, Y = xy$Y, Z = 0)
  for(i in seq_along(columns)) df[[columns[i]]] <- as.vector(counts[,,i])
  write.table(df, filename, sep = "\t", quote = F, row.names = F)
}

writeDatasetFiles <- function(folder, names_map){
  # names_map: marker -> channel name as it will appear in panel.csv
  # cell types that have no positive marker in this panel are left out
  ct <- data.frame(Marker = unname(names_map))
  colours <- vector()
  for(type in cell_types$type){
    e <- ct_matrix_entries[[type]]
    e <- e[names(e) %in% names(names_map)]
    if(!any(e == 1)) next
    v <- rep("", length(names_map))
    v[match(names(e), names(names_map))] <- e
    ct[[type]] <- v
    colours <- c(colours, cell_types$colour[cell_types$type == type])
  }
  write.csv(ct, paste0(folder, "/cell_type_matrix.csv"), row.names = F)
  writeLines(colours, paste0(folder, "/cell_type_colours.txt"))
}

writeGroundTruth <- function(folder, image_name, cells, type_label){
  gt <- paste0(folder, "/ground_truth")
  dir.create(gt, showWarnings = F)
  write.csv(cells, paste0(gt, "/", image_name, "_cells.csv"), row.names = F)
  writeTiff(paste0(gt, "/", image_name, "_celltype_labels.tif"), list(type_label))
  write.csv(data.frame(label = 1:nrow(cell_types), type = cell_types$type),
            paste0(gt, "/celltype_label_key.csv"), row.names = F)
}

newDataset <- function(name){
  folder <- paste0(out_root, "/", name)
  unlink(folder, recursive = T)
  dir.create(paste0(folder, "/raw"), recursive = T, showWarnings = F)
  folder
}


# ---------------- Make the datasets ----------------

dir.create(out_root, recursive = T, showWarnings = F)
tissues <- lapply(images_to_make, function(im) simulateTissue(im$seed, im$tumour_fraction))

# Channel amplitudes, so markers have different brightness like real stains
amplitude <- c(DNA = 1, CD45 = 0.5, CD3 = 0.6, CD4 = 0.3, CD8 = 0.5, CD20 = 0.4,
               PanCK = 0.8, Vimentin = 0.35, CD31 = 0.45, Ki67 = 0.6)


## IMC txt, 1 um pixels, Poisson counts, plus unlabelled channels
cat("IMC txt\n")
folder <- newDataset("imc_txt")
isotopes <- c(DNA = "Ir191", CD45 = "Y89", CD3 = "Er170", CD4 = "Gd156", CD8 = "Dy162",
              CD20 = "Dy161", PanCK = "Nd148", Vimentin = "Nd143", CD31 = "Eu151", Ki67 = "Er168")
unlabelled <- c("ArAr80", "Xe131", "Pb208", "Ir193")
mass <- function(iso) as.numeric(gsub("[A-Za-z]", "", iso))
element <- function(iso) gsub("[0-9]", "", iso)
all_iso <- c(isotopes, setNames(unlabelled, unlabelled))
all_iso <- all_iso[order(mass(all_iso))]
columns <- ifelse(names(all_iso) %in% markers,
                  paste0(mass(all_iso), element(all_iso), "-", names(all_iso), "(", all_iso, "Di)"),
                  paste0(all_iso, "(", all_iso, "Di)"))
for(i in seq_along(images_to_make)){
  r <- rasteriseTissue(tissues[[i]], px_um = 1, blur_um = 0.5)
  n <- dim(r$signal)[1]
  counts <- array(0, dim = c(n, n, length(all_iso)))
  for(j in seq_along(all_iso)){
    if(names(all_iso)[j] %in% markers){
      lambda <- 0.3 + 30 * amplitude[[names(all_iso)[j]]] * r$signal[,,names(all_iso)[j]]
    } else if(all_iso[j] == "Ir193"){
      lambda <- 0.3 + 50 * r$signal[,,"DNA"]
    } else {
      lambda <- matrix(ifelse(all_iso[j] == "ArAr80", 100, 0.05), n, n)
    }
    counts[,,j] <- rpois(n*n, lambda)
  }
  sample_folder <- paste0(folder, "/raw/", images_to_make[[i]]$name)
  dir.create(sample_folder, showWarnings = F)
  writeIMCtxt(paste0(sample_folder, "/", images_to_make[[i]]$name, "_ROI_001.txt"), counts, columns)
  writeGroundTruth(folder, paste0(images_to_make[[i]]$name, "_ROI_001"), tissues[[i]], r$type_label)
}
writeDatasetFiles(folder, setNames(markers, markers))


## CODEX montage tif, 0.75488 um pixels, 16 bit, with blank and repeated HOECHST channels
cat("CODEX tif\n")
folder <- newDataset("codex_tif")
px <- 0.75488
codex_channels <- c("HOECHST1", "blank", "blank", "blank", "HOECHST2",
                    "CD45 - leukocytes", "CD3 - T cells", "CD4 - T helper cells",
                    "CD8 - cytotoxic T cells", "CD20 - B cells", "PanCK - epithelium",
                    "Vimentin - mesenchymal", "CD31 - vasculature", "Ki67 - proliferation",
                    "empty", "DRAQ5")
writeLines(codex_channels, paste0(folder, "/channelNames.txt"))
codex_marker <- sub(" - .*", "", codex_channels)
codex_marker[codex_marker %in% c("HOECHST1", "HOECHST2", "DRAQ5")] <- "DNA"
for(i in seq_along(images_to_make)){
  r <- rasteriseTissue(tissues[[i]], px_um = px, blur_um = 0.4)
  n <- dim(r$signal)[1]
  autofluorescence <- gblur(1 * (r$type_label > 0), sigma = 3)
  planes <- lapply(codex_marker, function(m){
    s <- if(m %in% markers) 12000 * amplitude[[m]] * r$signal[,,m] else 0
    v <- 300 + 400 * autofluorescence + s
    v + rnorm(n*n, 0, sqrt(v) + 30)
  })
  writeTiff(paste0(folder, "/raw/", images_to_make[[i]]$name, "_reg001_montage.tif"), planes, 16, px)
  writeGroundTruth(folder, paste0(images_to_make[[i]]$name, "_reg001_montage"), tissues[[i]], r$type_label)
}
writeDatasetFiles(folder, setNames(c("HOECHST1", markers[-1]), markers))


## Single plane float tiffs (as from IMC denoising), 1 um pixels, one folder per image
cat("Single plane tifs\n")
folder <- newDataset("single_plane_tifs")
for(i in seq_along(images_to_make)){
  r <- rasteriseTissue(tissues[[i]], px_um = 1, blur_um = 0.5)
  n <- dim(r$signal)[1]
  image_folder <- paste0(folder, "/raw/", images_to_make[[i]]$name)
  dir.create(image_folder, showWarnings = F)
  for(m in markers){
    v <- 30 * amplitude[[m]] * r$signal[,,m] + abs(rnorm(n*n, 0, 0.3))
    writeTiff(paste0(image_folder, "/", m, ".tiff"), list(v), 32, 1)
  }
  writeGroundTruth(folder, images_to_make[[i]]$name, tissues[[i]], r$type_label)
}
writeDatasetFiles(folder, setNames(markers, markers))


## Akoya qptiff, 0.4988 um pixels, 8 fluorophore channels, 3 level pyramid
cat("qptiff\n")
folder <- newDataset("qptiff")
px <- 0.4988
qp_channels <- data.frame(
  name   = c("DAPI", "Opal 480", "Opal 520", "Opal 570", "Opal 620", "Opal 690", "Opal 780", "Sample AF"),
  marker = c("DNA", "Ki67", "CD3", "CD8", "CD20", "PanCK", "CD31", ""),
  colour = c("0,0,255", "0,255,255", "0,255,0", "255,255,0", "255,128,0", "255,0,0", "255,255,255", "0,0,0"))
qpDescription <- function(image_type, ch){
  paste0('<?xml version="1.0" encoding="utf-8"?>\n',
         '<PerkinElmer-QPI-ImageDescription>\n',
         '<DescriptionVersion>2</DescriptionVersion>\n',
         '<AcquisitionSoftware>PerkinElmer-QPI</AcquisitionSoftware>\n',
         '<ImageType>', image_type, '</ImageType>\n',
         '<Identifier>4,8,0</Identifier>\n',
         '<SlideID>Synthetic</SlideID>\n',
         '<IsUnmixedComponent>False</IsUnmixedComponent>\n',
         '<ExposureTime>10000</ExposureTime>\n',
         '<SignalUnits>64</SignalUnits>\n',
         '<Name>', qp_channels$name[ch], '</Name>\n',
         '<Color>', qp_channels$colour[ch], '</Color>\n',
         '<Objective>20x</Objective>\n',
         '</PerkinElmer-QPI-ImageDescription>')
}
for(i in seq_along(images_to_make)){
  r <- rasteriseTissue(tissues[[i]], px_um = px, blur_um = 0.4)
  n <- dim(r$signal)[1]
  autofluorescence <- gblur(1 * (r$type_label > 0), sigma = 4)
  full <- lapply(1:nrow(qp_channels), function(ch){
    m <- qp_channels$marker[ch]
    s <- if(m %in% markers) 3000 * amplitude[[m]] * r$signal[,,m] else 600 * autofluorescence
    v <- 40 + 150 * autofluorescence + s    # 12 bit range
    v + rnorm(n*n, 0, sqrt(v) + 5)
  })
  planes <- full; descriptions <- sapply(1:nrow(qp_channels), function(ch) qpDescription("FullResolution", ch))
  subfile <- rep(0, nrow(qp_channels))
  # Thumbnail (RGB in real files, a single grey plane here), then the reduced resolutions
  planes <- c(planes, list(resize(full[[1]], n/8)))
  descriptions <- c(descriptions, qpDescription("Thumbnail", 1))
  subfile <- c(subfile, 1)
  for(level in 1:2){
    planes <- c(planes, lapply(full, function(p) resize(p, n / 2^level)))
    descriptions <- c(descriptions, sapply(1:nrow(qp_channels), function(ch) qpDescription("ReducedResolution", ch)))
    subfile <- c(subfile, rep(1, nrow(qp_channels)))
  }
  writeTiff(paste0(folder, "/raw/", images_to_make[[i]]$name, "_Scan1.qptiff"), planes, 16, px,
            descriptions = descriptions, subfile_types = subfile, software = "PerkinElmer-QPI")
  writeGroundTruth(folder, paste0(images_to_make[[i]]$name, "_Scan1"), tissues[[i]], r$type_label)
}
# The qptiff import only knows fluorophore names, so supply the marker names separately.
qp_keep <- qp_channels$marker != ""
write.csv(data.frame(channel = qp_channels$name, name = ifelse(qp_keep, qp_channels$marker, qp_channels$name),
                     keep = as.integer(qp_keep)),
          paste0(folder, "/panel_with_markers.csv"), row.names = F)
qp_markers <- markers[markers %in% qp_channels$marker]
writeDatasetFiles(folder, setNames(qp_markers, qp_markers))

cat("Synthetic test data written to", out_root, "\n")
