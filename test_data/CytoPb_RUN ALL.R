# CytoPb run all script for the synthetic test data
# Run from the repository root, after making the data with
# "tests/Make Synthetic Test Data.R".
# NB results are written into the dataset folder, re-make the data to reset it.
# "tests/Import Tests.R" runs all the formats on temporary copies instead.

# Specify or select a working folder
working_folder <- normalizePath("test_data/synthetic/codex_tif", winslash = "/")
#working_folder <- normalizePath("test_data/synthetic/imc_txt", winslash = "/")
#working_folder <- normalizePath("test_data/synthetic/single_plane_tifs", winslash = "/")

# Run the matching import script, this sets image_scale_umperpixel
source("CytoPb_0 Import CODEX tif data.R")
#source("CytoPb_0 Import IMC txt data.R")
#source("CytoPb_0 Import Single plane tifs.R")

# Specify options
use_global_ranges = TRUE   # can use a global range for each channel or individual for each image, default is TRUE (in 2)
probability_threshold = 0.1   # Threshold for "high probability", default is 0.5 (in 3)

# Choose which processing to do
source("CytoPb_1 Determine Channel Ranges.R")
source("CytoPb_2 Channel Probabilities.R")
source("CytoPb_3 Cell Type Probabilities.R")

# Neighbourhood processing, the synthetic images are only 200 um across
neighbourhood_grid_size_um = 20   # default is 50
neighbourhood_number_of_clusters = 5   # default is 50, must be fewer than the number of regions
source("CytoPb_4 Cell Neighbourhoods.R")

# Cell type interaction processing, CD8 T cells are enriched at the tumour edge
cell_type_pairs <- list(c("CD8Tcell", "Tumour"), c("CD4Tcell", "Tumour"))
cell_present_probability_threshold = 0.5
source("CytoPb_4a Cell Type Proximity.R")


# Single channel optimisation
#TEST_specific_channel <- "CD8"
#TEST_specific_image <- "SynthA_reg001_montage"
#source("CytoPb_2 Channel Probabilities.R")
