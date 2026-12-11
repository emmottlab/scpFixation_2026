# 00b_cellenone_229e.R
#
# Single-cell proteomics of chemically fixed cells
# CELLENONE IMAGE ANNOTATION — HCoV-229E arm (no figure)
#
# As 00a, for the 229E infection dataset. Supplies the Diameter and Elongation
# columns plotted in panels G and H of Figure S20.
#
# Applies scpImaging: Loi, Holmes et al. (2025) bioRxiv.
#
library("scpImaging")
library(dplyr)

# Load the scpAnnotator file for the dataset
dat <- read.csv(PATH_ANNOT_TABLE_229E)

# Clean up the filenames (remove ='HYPERLINK')
dat <- cleanFilenames(dat, 'ImageFile')
dat <- cleanFilenames(dat, 'Background')

# Crop the images to 49x49 pixels - changed from default 37 due to larger cells
cropImages(dat, pixel_offset = 49,output_dir = file.path(DIR_CELLENONE_229E, "scpImg_croppedImages"),input_dir = file.path(DIR_CELLENONE_229E, "scpImg_Initial"),create_dir = TRUE)

# (Using cellpose-SAM, cells segmented from cropped images)
# Not in script - see vignette

# npyMasksToPng
npyMasksToPng(input_dir = file.path(DIR_CELLENONE_229E, "scpImg_croppedImages"),output_dir = file.path(DIR_CELLENONE_229E, "scpImg_masks"))

# Count cells
datCellCount <- countCells(path = file.path(DIR_CELLENONE_229E, "scpImg_masks"), suffix = '_cp_masks.png') 

# Perform cellprofiler analysis
# Not in script - see scpImaging vignette

# Generate the image columns in dat
dat <- generateImageColumns(dat, source_column = 'ImageFile')

# read in Cellprofiler output as a data frame
cellProfilerDF <- read.csv(PATH_CELLPROF_229E)

# add the cellprofiler attribues
datCP <- addCellProfilerAttributes(dat,cellProfilerDF, key1_col = 'Cropped', multiplet_handling = "takemaxarea")

# Merge together datCP and the cell counts
datFinal <- left_join(datCP, datCellCount, by = "CP_Mask")

# Generate overlayed images
overlayMask(image_input = file.path(DIR_CELLENONE_229E, "scpImg_croppedImages"),mask_input = file.path(DIR_CELLENONE_229E, "scpImg_masks"),output_target = file.path(DIR_CELLENONE_229E, "scpImg_overlays"))
overlayMaskOnParent(parent_image_input = file.path(DIR_CELLENONE_229E, "scpImg_Initial"),mask_input = file.path(DIR_CELLENONE_229E, "scpImg_masks"),coord_df = dat,output_target = file.path(DIR_CELLENONE_229E, "scpImg_overlayParent"))

# Write out the final annotation table
save_object("annot_229e", datFinal)
