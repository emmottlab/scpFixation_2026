# 00a_cellenone_hek_a549.R
#
# Single-cell proteomics of chemically fixed cells
# CELLENONE IMAGE ANNOTATION — HEK-293T / A549 arm (no figure)
#
# Applies the scpImaging pipeline for doublet identification and cell
# phenotyping, adding Diameter and Elongation columns to the scpAnnotator
# annotation file. Those columns are what panels G and H of the per-condition
# PCA figures (S6, S9, S12, S15) plot, so this must run before stage 02.
#
# Applies scpImaging: Loi, Holmes et al. (2025) bioRxiv.
#

library("scpImaging")
library(dplyr)

# Load the scpAnnotator file for the dataset
dat <- read.csv(PATH_ANNOT_TABLE_HEKA549)

# Clean up the filenames (remove ='HYPERLINK')
dat <- cleanFilenames(dat, 'ImageFile')
dat <- cleanFilenames(dat, 'Background')

# Crop the images to 37x37 pixels
cropImages(dat, pixel_offset = 37,output_dir = file.path(DIR_CELLENONE_HEKA549, "scpImg_croppedImages"),input_dir = file.path(DIR_CELLENONE_HEKA549, "scpImg_Initial"),create_dir = TRUE)

# (Using cellpose-SAM, cells segmented from cropped images)
# Not in script - see scpImaging vignette

# npyMasksToPng
npyMasksToPng(input_dir = file.path(DIR_CELLENONE_HEKA549, "scpImg_croppedImages"),output_dir = file.path(DIR_CELLENONE_HEKA549, "scpImg_masks"))

# Count cells
datCellCount <- countCells(path = file.path(DIR_CELLENONE_HEKA549, "scpImg_masks"), suffix = '_cp_masks.png') 

# Perform cellprofiler analysis
# Not in script - see scpImaging vignette

# Generate the image columns in dat
dat <- generateImageColumns(dat, source_column = 'ImageFile')

# read in Cellprofiler output as a data frame
cellProfilerDF <- read.csv(PATH_CELLPROF_HEKA549)

# add the cellprofiler attribues
datCP <- addCellProfilerAttributes(dat,cellProfilerDF, key1_col = 'Cropped', multiplet_handling = "takemaxarea")

# Merge together datCP and the cell counts
datFinal <- left_join(datCP, datCellCount, by = "CP_Mask")

# Generate overlayed images
overlayMask(image_input = file.path(DIR_CELLENONE_HEKA549, "scpImg_croppedImages"),mask_input = file.path(DIR_CELLENONE_HEKA549, "scpImg_masks"),output_target = file.path(DIR_CELLENONE_HEKA549, "scpImg_overlays"))
overlayMaskOnParent(parent_image_input = file.path(DIR_CELLENONE_HEKA549, "scpImg_Initial"),mask_input = file.path(DIR_CELLENONE_HEKA549, "scpImg_masks"),coord_df = dat,output_target = file.path(DIR_CELLENONE_HEKA549, "scpImg_overlayParent"))

# Now separate CellType into CellType and FixationMethod
datFinalFinal <- datFinal %>%
  tidyr::separate(CellType, into = c("CellType", "FixationMethod"), sep = "_")

# Write out the final annotation table
save_object("annot_hek_a549", datFinalFinal)
