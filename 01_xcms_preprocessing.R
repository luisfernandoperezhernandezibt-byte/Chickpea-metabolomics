## ---------------------------------------------------------------------
##  CHICKPEA RGB-LIGHT METABOLOMICS  –  COMPLETE IN-SILICO PIPELINE
##  Author:  Luis Fernando Pérez Hernández   Date:  06/06/2025
##  The code was based on the work Pre-processing and Analysis
## of Metabolomics Data with XCMS/R and XCMS Online†
### Please cite the work


#########################################################################
## INSTALL REQUIRED R LIBRARIES
#########################################################################
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}
BiocManager::install("MSnbase")
BiocManager::install("xcms")
install.packages(c('RColorBrewer', 'pander', 'magrittr', 'gplots', 'cluster', 'factoextra', 'impute'))

#########################################################################
## LOAD REQUIRED R LIBRARIES
#########################################################################

library(xcms)
library(RColorBrewer)
library(pander)
library(magrittr)
library(gplots)
library(cluster)
library(factoextra)
library(MSnbase)
library(impute)

#########################################################################
## LIST OF RAW DATA FILES
#########################################################################

msdataDir <- "C:/M/mzML"
msdataFiles <- list.files(msdataDir, pattern = "*.mzML", full.names = TRUE, recursive = TRUE)
print(msdataFiles)
summary(msdataFiles)

##############################################
## Set the new working directory
#############################
setwd("C:/M")
getwd()

#########################################################################
## ANNOTATE RAW FILES WITH GROUP INFORMATION
#########################################################################

sample_group = c("BH", "BL", "CD", "CS", "GH", "GL", "MEOH", "RH", "RL")
pd <- data.frame(
  sample_name = sub(
    basename(msdataFiles),
    pattern = ".mzML",
    replacement = "",
    fixed = TRUE
  ),
  sample_group = sample_group,
  stringsAsFactors = FALSE
)

print(pd)

#########################################################################
## DEFINE COLORS FOR DATA GROUPS
#########################################################################

group_colors <- brewer.pal(9, "Set1")
names(group_colors) <- sample_group  # Ensure order is consistent with sample_group, which is quite important in ANOVA and all statistical analysis
print (names(group_colors))

#########################################################################
## READ AND EVALUATE THE RAW DATA
#########################################################################

raw_data <- readMSData(files = msdataFiles, pdata = new("NAnnotatedDataFrame", pd), mode = "onDisk")

bpis <- chromatogram(raw_data, aggregationFun = "max")
length(bpis)
plot(bpis[[1]], col = group_colors[raw_data$sample_group][1])
plot(bpis, col = group_colors[raw_data$sample_group])
legend("topright", inset = .02, lty=c(1,1), legend=names(group_colors), col = group_colors)

pdf("1_all_base_peak_chromatograms.pdf")
plot(bpis, col = group_colors[raw_data$sample_group])
legend("topright", inset = .02, lty=c(1,1), legend=names(group_colors), col = group_colors)
dev.off()

tc <- split(tic(raw_data), f = fromFile(raw_data))

pdf("2_all_TICs_boxplots.pdf")
boxplot(tc, col = group_colors[raw_data$sample_group],
        ylab = "intensity", main = "Total ion current")
legend("topleft", inset = .02, legend=names(group_colors), fill = group_colors)
dev.off()
## TEST of a single FEATURE (you can use e.g. MZmine http://mzmine.github.io/ to find such a feature, which ideally occurs in all samples)
## Define the rt and m/z range of the peak area
rtr <- c(300, 400)
##rtr <- c(start_time, end_time)

mzr <- c(100, 600)
##mzr <- c(lower_mz, upper_mz)

## extract the chromatogram for that feature region
chr_raw <- chromatogram(raw_data, mz = mzr, rt = rtr)
pdf("3_plot_test_feature.pdf")
plot(chr_raw, col = group_colors[chr_raw$sample_group])
legend("topleft", inset = .02, lty=c(1,1),legend=names(group_colors),col = group_colors)
dev.off()

## PLOT extracted ion chromatograms
rtr_chunks <- list(c(0, 300), c(300, 600), c(600, 900))
for (rtr_chunk in rtr_chunks) {
  pdf(paste0("XIC_", rtr_chunk[1], "_", rtr_chunk[2], ".pdf"))
  raw_data %>%
    filterRt(rt = rtr_chunk) %>%
    filterMz(mz = mzr) %>%
    plot(type = "XIC")
  dev.off()
}

# Filter out empty spectra from the raw data
raw_data <- filterEmptySpectra(raw_data)

# Verify the number of spectra after filtering
cat("Number of spectra after filtering: ", length(raw_data), "\n")

# 2. Recortar el volumen muerto y el frente del solvente (Filtro Químico)
# Obliga a XCMS a ignorar el caos de los primeros 60 segundos
raw_data <- filterRt(raw_data, c(60, 900))

######
#########################################################################
## FEATURE DETECTION
#########################################################################

## **DISABLE PARALLEL PROCESSING AGAIN TO AVOID ISSUES**
BiocParallel::register(BiocParallel::SerialParam())

## MODIFICATION: Adjust parameters to match MZmine settings
pickingParam <- CentWaveParam(
  ppm = 350,
  peakwidth = c(7, 37),
  snthresh = 5,
  prefilter = c(3, 100),
  integrate = 1,
  mzdiff = 0.0089,
  fitgauss = FALSE,
  noise = 0
)
xdata <- findChromPeaks(raw_data, param = pickingParam)
# Filtrar picos que duran más de 60 segundos (limpieza post-procesamiento)
cp <- chromPeaks(xdata)
picos_limpios <- cp[(cp[, "rtmax"] - cp[, "rtmin"]) <= 60, ]
chromPeaks(xdata) <- picos_limpios

# Ahora vuelve a generar tu tabla T y verás que el rt.100% es máximo 60

print(head(chromPeaks(xdata)))

## SUMMARY STATISTICS OF DETECTED FEATURES

# Modified function to handle files with no detected peaks
summary_fun <- function(z) {
  if (nrow(z) > 0) {
    # If peaks are detected, compute summary statistics
    c(peak_count = nrow(z), rt = quantile(z[, "rtmax"] - z[, "rtmin"]))
  } else {
    # If no peaks are detected, return NA
    c(peak_count = 0, rt = rep(NA, 5))
  }
}

# Split data by sample and apply the summary function
T <- lapply(split.data.frame(chromPeaks(xdata), f = chromPeaks(xdata)[, "sample"]), FUN = summary_fun)
T <- do.call(rbind, T)

# Get the file names
file_names <- basename(fileNames(xdata))

# Print diagnostic information
cat("Number of rows in T: ", nrow(T), "\n")
cat("Number of files in xdata: ", length(file_names), "\n")

# Check for missing samples
detected_files <- unique(fileNames(xdata)[chromPeaks(xdata)[, "sample"]])
missing_files <- setdiff(file_names, detected_files)

cat("Detected files: ", detected_files, "\n")
cat("Missing files: ", missing_files, "\n")

# Adjust row names for T
if (nrow(T) != length(file_names)) {
  warning("Mismatch between number of detected samples and file names. Adjusting row names accordingly.")

  # Create placeholders for missing files with NA values
  missing_data <- matrix(NA, nrow = length(missing_files), ncol = ncol(T))
  colnames(missing_data) <- colnames(T)

  # Combine detected and missing data
  T <- rbind(T, missing_data)
  rownames(T) <- c(as.character(detected_files), as.character(missing_files))
} else {
  rownames(T) <- file_names
}

# Print the summary table
pandoc.table(T, caption = paste0("Summary statistics on identified chromatographic",
                                 " peaks. Shown are number of identified peaks per",
                                 " sample and widths/duration of chromatographic peaks."))

## VERIFICATION: Check detected peaks and feature metadata
# Print the summary of detected peaks
print(head(chromPeaks(xdata)))

# Verify retention time data and feature metadata
print(colnames(xdata@featureData@data))  # List available feature columns
print(head(xdata@featureData@data))     # Display first rows of feature metadata

# Example: Retention Time Range Check
cat("Retention Time range before correction: \n")
print(range(xdata@featureData@data$retentionTime, na.rm = TRUE))
print(colnames(xdata@featureData@data))  # List all columns in featureData
## **CHECK DATA BEFORE ADJUSTING RETENTION TIME**
cat("Retention Time range before correction: \n")
summary(xdata@featureData@data$retentionTime)
median_rts <- tapply(xdata@featureData@data$retentionTime, fromFile(xdata), median, na.rm = TRUE)
print(median_rts)

#########################################################################
## CORRECTION OF RETENTION TIME
#########################################################################
# Remove scans with retentionTime < 1 second (adjust as needed)
xdata <- filterRt(xdata, c(1, Inf))

# MEOH.mzML es la número 7 en tu vector de archivos, MEOH.mzML es el BLK
# Creamos un vector numérico con todas las muestras EXCEPTO la 7
muestras_biologicas <- c(1, 2, 3, 4, 5, 6, 8, 9)

obi_params <- ObiwarpParam(
  binSize = 0.5,
  centerSample = 5,
  subset = muestras_biologicas
)

xdata <- adjustRtime(xdata, param = obi_params)

####For MEOH.mzML (your blank), no anchors were detected because: A blank often lacks distinct chromatographic peaks. Without meaningful peaks, Obiwarp cannot match RT points between the blank and the center sample (GH.mzML). As a fallback, Obiwarp adjusts alignment without internal anchors (-1 indicates this adjustment).
## EVALUATE RETENTION TIME CORRECTION
bpis_adj <- chromatogram(xdata, aggregationFun = "max")

pdf("5_retention_time_correction.pdf")
par(mfrow = c(2, 1), mar = c(4.5, 4.2, 1, 0.5))
plot(bpis_adj, col = group_colors[bpis_adj$sample_group])
plotAdjustedRtime(xdata, col = group_colors[xdata$sample_group])
 #Agregamos la leyenda en la esquina inferior izquierda con texto pequeño
legend("bottomleft", legend = basename(fileNames(xdata)),
       col = group_colors[xdata$sample_group], lty = 1, cex = 0.5, ncol = 2)
dev.off()

# 2. EXTRAER LOS NOMBRES Y DESVIACIONES DIRECTO EN LA CONSOLA
# Esto calculará cuántos segundos exactos se desfasó cada archivo
diferencia_tiempo <- rtime(xdata, adjusted = TRUE) - rtime(xdata, adjusted = FALSE)
desviacion_por_muestra <- split(diferencia_tiempo, fromFile(xdata))
desviacion_maxima <- sapply(desviacion_por_muestra, function(x) max(abs(x), na.rm = TRUE))

#cat("\n--- DESVIACIÓN MÁXIMA POR MUESTRA (EN SEGUNDOS) ---\n")
print(data.frame(Muestra = basename(fileNames(xdata)),
                 Desviacion_Segundos = round(desviacion_maxima, 2)))

hasAdjustedRtime(xdata)

#########################################################################
## GROUPING/ BINNING FEATURES
#########################################################################

mzr <- c(200, 600)
rtt <- c(300,400)

# STEP 1: Extract chromatographic data FIRST, as 'chr_mzr'
chr_mzr <- chromatogram(xdata, mz = mzr, rt = rtt)

pdf("6_test_peak_picking_and_binning.pdf")
par(mfrow = c(3, 1), mar = c(1, 4, 1, 0.5))

# STEP 2: Plot the raw chromatogram
cols <- group_colors[chr_mzr$sample_group]
plot(chr_mzr, col = cols, xaxt = "n", xlab = "")
legend("topright", inset = .02, lty=c(1,1),legend=names(group_colors),col = group_colors)

# STEP 3: Highlight peaks on the extracted chromatogram
highlightChromPeaks(xdata, mz = mzr, col = cols, type = "point", pch = 16)

# STEP 4: Define PeakDensityParam
pdp <- PeakDensityParam(sampleGroups = xdata$sample_group,
                        minFraction = 0.2, bw = 0.7, binSize = 0.25)
par(mar = c(4, 4, 1, 0.5))

# STEP 5: Now apply 'plotChromPeakDensity()' to the extracted data
plotChromPeakDensity(xdata, mz = mzr, col = cols, param = pdp,
                     pch = 16, xlim = rtt)

# STEP 6: Adjust bandwidth and apply again
pdp <- PeakDensityParam(sampleGroups = xdata$sample_group,
                        minFraction = 0.2, bw = 0.7, binSize = 0.25)
plotChromPeakDensity(xdata, mz = mzr, col = cols, param = pdp,
                     pch = 16, xlim = rtt)
dev.off()

pdp <- PeakDensityParam(sampleGroups = xdata$sample_group,
                        minFraction = 0.2, bw = 0.7, binSize = 0.25)
xdata <- groupChromPeaks(xdata, param = pdp)

print(featureDefinitions(xdata))
print(head(featureValues(xdata, value = "into")))

#########################################################################
## FILLING DATA FOR MISSING PEAKS
#########################################################################

xdata <- fillChromPeaks(xdata)
print(head(featureValues(xdata, value = "into")))

apply(featureValues(xdata, filled = FALSE), MARGIN = 2, FUN = function(z) sum(is.na(z)))
apply(featureValues(xdata), MARGIN = 2, FUN = function(z) sum(is.na(z)))

featDefframe <- featureDefinitions(xdata)
featDef <- as.matrix(featDefframe[,1:6])

##REDIFINITION

featDef <- featureDefinitions(xdata)
colnames(featDef)  # Check the column names to verify presence of "mzmed" and "rtmed"
mzmed_values <- featDef[["mzmed"]]
rtmed_values <- featDef[["rtmed"]]

featSum <- featureSummary(xdata)
featData <-  cbind(featDef, featSum)
rownames(featData) <- paste(format(round(featData$mzmed, 2), nsmall = 2),
                            format(round(featData$rtmed, 2), nsmall = 2),
                            sep = ", ")
print(head(featData))

#########################################################################
## STATISTICAL EVALUATION OF FEATURES - HISTOGRAM
#########################################################################

pdf("7_histogram_of_features.pdf")
hist(featSum[,2], main = "summary of features", xlab = "occurrence of feature in samples [%]", col="darkgreen")
dev.off()

featVal <- featureValues(xdata, value = "into", filled = TRUE)

###############################################BLANK SUBSTRACTION##################################################################
## -- Perform blank subtraction if MEOH.mzML is present
if ("MEOH.mzML" %in% colnames(featVal)) {
  message("Subtracting blank (MEOH) from all other samples...")
  blank_col <- "MEOH.mzML"

  # Subtract MEOH intensities from each sample (except MEOH itself)
  for (colname in colnames(featVal)) {
    if (colname != blank_col) {
      featVal[, colname] <- featVal[, colname] - featVal[, blank_col]

      # Replace negative values with zero
      featVal[featVal[, colname] < 0, colname] <- NA  # Mark as missing instead of zero

    }
  }

  # Remove the MEOH column from the final dataset
  featVal <- featVal[, colnames(featVal) != blank_col]
} else {
  message("No MEOH.mzML column found. No blank subtraction performed.")
}

##featAll <- cbind(featData, featVal)
##featAll <- cbind(mzmed = mzmed_values, rtmed = rtmed_values, featVal)
featAll <- cbind(featData[, c("mzmed", "rtmed")], featVal)
rownames(featAll) <- rownames(featData)  # Apply the custom row names to featAll
colnames(featAll)
print(head(featAll))

write.csv(featAll, file = "xcms_all_features.csv")

##featAll <- as.data.frame(featAll)

featAll[["mzmed"]]
featAll[["rtmed"]]

#########################################################################
## STATISTICAL EVALUATION OF FEATURES - PRINCIPAL COMPONENT ANALYSIS
#########################################################################

row_names <- paste(format(round(featAll[["mzmed"]], 2), nsmall = 2),
                   format(round(featAll[["rtmed"]], 2), nsmall = 2),
                   sep = ", ")

## Extract relevant columns
featSubValues <- featAll[, colnames(featAll) %in% c("BH.mzML", "BL.mzML", "CD.mzML", "CS.mzML", "GH.mzML", "GL.mzML", "RH.mzML", "RL.mzML")]

## Fill missing values
featSubValues <- apply(featSubValues, 2, function(x) {
  x[is.na(x)] <- median(x, na.rm = TRUE)
  return(x)
})
#featSubValues <- impute.knn(featSubValues)$data  # Apply KNN imputation

## Normalize data consistently (optional)
featSubValues <- scale(featSubValues, center = TRUE, scale = TRUE)
colnames(featSubValues)

## Check column names and structure
colnames(featSubValues)
str(featSubValues)

# Define sample groups for ANOVA
sample_groups <- factor(c("Blue", "Blue", "Control", "Control",
                          "Green", "Green", "Red", "Red"))

#########################################################################
## PERFORM ANOVA AND SELECT TOP 50 FEATURES BY P-VALUE
#########################################################################

# Perform ANOVA for each feature and store p-values
p_values <- apply(featSubValues, 1, function(row) {
  anova_result <- aov(row ~ sample_groups)
  summary(anova_result)[[1]][["Pr(>F)"]][1]  # Extract p-value
})

# Add p-values as a new column in featAll and sort by p-value
featAll$p_value <- p_values
featAll <- featAll[order(featAll$p_value), ]

# Select the top 50 features based on p-value
top_50_features <- featAll[1:30, ]
# Print the features along with their m/z, rt, and p-values
print(top_50_features[, c("mzmed", "rtmed", "p_value")])

# Prepare heatmap data for the top 50 features
heatmap_data_top50 <- as.matrix(top_50_features[, colnames(top_50_features) %in% c("BH.mzML", "BL.mzML", "CD.mzML", "CS.mzML", "GH.mzML", "GL.mzML", "RH.mzML", "RL.mzML")])
rownames(heatmap_data_top50) <- rownames(top_50_features)

# Visualize p-values for the selected top features
pdf("p_values_plot.pdf")
plot(top_50_features$p_value, main = "Top 50 Features by P-Value", xlab = "Feature Index", ylab = "P-Value", col = "blue", pch = 19)
dev.off()

#########################################################################
## GENERATE PCA PLOT FOR TOP 50 FEATURES
#########################################################################

# Perform PCA on the top features
##pc <- prcomp(t(heatmap_data_top50), center = TRUE, scale. = TRUE)
# Define a small threshold for variance to remove near-constant columns
variance_threshold <- 1e-6

# Step 1: Fill NA values in each column with the column median
heatmap_data_top50 <- apply(heatmap_data_top50, 2, function(x) {
  x[is.na(x)] <- median(x, na.rm = TRUE)
  return(x)
})

# Step 2: Convert back to matrix to ensure compatibility for PCA
heatmap_data_top50 <- as.matrix(heatmap_data_top50)

# Step 3: Check for columns with zero variance or near-zero variance
zero_variance_check <- apply(heatmap_data_top50, 2, var) <= variance_threshold
if (any(zero_variance_check)) {
  heatmap_data_top50 <- heatmap_data_top50[, !zero_variance_check]
}

# Verify that no zero-variance columns remain
if (any(apply(heatmap_data_top50, 2, var) == 0)) {
  stop("Error: There are still columns with zero variance after filtering.")
}

# Confirm matrix structure to ensure no issues remain
str(heatmap_data_top50)

#########################################################################
########### Save of the table too look the data #########################
#########################################################################
#########################################################################
## PRINT heatmap_data_top50 AS A TABLE + SAVE TO EXCEL
#########################################################################

# Convert matrix -> data.frame (keeps numbers) and keep rownames as a column
heatmap_df_top50 <- as.data.frame(heatmap_data_top50, check.names = FALSE)
heatmap_df_top50 <- data.frame(
  Feature = rownames(heatmap_df_top50),
  heatmap_df_top50,
  check.names = FALSE
)
rownames(heatmap_df_top50) <- NULL

# Print as a table in the console (for RStudio you can also use: View(heatmap_df_top50))
print(heatmap_df_top50)

# Optional (nice table in RMarkdown/Quarto):
# knitr::kable(heatmap_df_top50, digits = 4)

# Save to Excel
if (!requireNamespace("openxlsx", quietly = TRUE)) install.packages("openxlsx")
openxlsx::write.xlsx(heatmap_df_top50, file = "heatmap_data_top50.xlsx", overwrite = TRUE)

#########################################################################
## PERFORM PCA ON FILTERED DATA
#########################################################################

# Perform PCA on the cleaned data
pc <- prcomp(t(heatmap_data_top50), center = TRUE, scale. = TRUE)

##heatmapdata <- featSubValues[order(featSubValues[,'RL.mzML'], decreasing = TRUE),]

##pc <- prcomp(t(heatmapdata[1:88,]), center = TRUE, scale. = TRUE)

pdf("8_PCA.pdf")
cols <- group_colors[xdata$sample_group]
pcSummary <- summary(pc)
plot(pc$x[,1], pc$x[,2], pch = 21, main = "",
     xlab = paste0("PC1: ", format(pcSummary$importance[2, 1] * 100, digits = 3), " % variance"),
     ylab = paste0("PC2: ", format(pcSummary$importance[2, 2] * 100, digits = 3), " % variance"), col = "darkgrey", bg = cols, cex = 2)
grid()
text(pc$x[, 1], pc$x[,2], labels = xdata$sample_name, col = "darkgrey", pos = 3, cex = 1)
legend("topright", inset = .02, legend=names(group_colors), fill = group_colors)
dev.off()

#########################################################################
## STATISTICAL EVALUATION OF FEATURES - HIERARCHICAL CLUSTER ANALYSIS
#########################################################################
# Assign custom column names for the heatmap
colnames(heatmap_data_top50) <- c("Blue High", "Blue Low",
                                  "Control Dark", "Control Sun",
                                  "Green High", "Green Low",
                                  "Red High", "Red Low")

pdf("9_heatmap-top50.pdf")
heatmap.2(heatmap_data_top50, cexCol = 0.5, cexRow = 0.5, col = "bluered", scale = "row")
dev.off()

##############################################################################
##FORMAT
##############################################################################
# Customize color palette and parameters for heatmap.2
color_list <- c(
  "darkred",      # Most negative values
  "firebrick",
  "red",
  "tomato",
  "orange",
  "yellow",
  "white",        # Zero value
  "lightblue",
  "skyblue",
  "deepskyblue",
  "dodgerblue",
  "blue",
  "mediumblue"          # Most positive values
)

# Use these colors to create a high-resolution palette
heatmap_colors <- colorRampPalette(color_list)(10000)

heatmap.2(heatmap_data_top50,
          col = heatmap_colors,  # Apply custom color palette
          scale = "row",  # Scale by row (Z-score normalization)
          cexCol = 1.0,   # Adjust font size for column labels
          cexRow = 0.5,   # Adjust font size for row labels
          dendrogram = "both",  # Cluster both rows and columns
          distfun = function(x) dist(x, method = "euclidean"),  # Use Euclidean distance
          hclustfun = function(x) hclust(x, method = "complete"),  # Complete linkage clustering
          trace = "none",  # Disable trace lines for cleaner visualization
          key = TRUE,  # Include color key
          density.info = "histogram",  # Add histogram for color distribution
          margins = c(10, 10))  # Set plot margins

dev.off()  # Close PDF device

# Optional: Display the heatmap on screen
heatmap.2(heatmap_data_top50,
          col = heatmap_colors,
          scale = "row",
          cexCol = 1.0,
          cexRow = 0.5,
          dendrogram = "both",
          distfun = function(x) dist(x, method = "euclidean"),
          hclustfun = function(x) hclust(x, method = "complete"),
          trace = "none",
          key = TRUE,
          density.info = "none",
          margins = c(10, 10))

#########################################################################
## STATISTICAL EVALUATION OF FEATURES - PAM CLUSTERING
#########################################################################

pam.res <- pam(t(heatmap_data_top50), 2)
pdf("10_PAM_cluster.pdf")
fviz_cluster(pam.res)
dev.off()

#########################################################################
## CREATE DATA TABLE FOR DATA MINING WITH RATTLE
#########################################################################
ncol(featAll)
str(pd$sample_group)
str(featRattle)

# Suppose we want only the 8 sample columns (BH, BL, CD, CS, GH, GL, RH, RL):
#featRattle <- featAll[, 3:10]

# Or, if you also want p_value:
featRattle <- featAll[, c(3:10, 11)]

#featRattle <- featAll[,11:19]
#featRattle <- t(featRattle)
#featRattleExp <- cbind(pd$sample_group,featRattle)
#write.csv(featRattleExp, file = "xcms_all_features_Rattle.csv")
# Convert featRattle to a proper data frame
featRattle <- as.data.frame(featRattle)

# Ensure sample group matches the number of rows
sample_group_repeated <- rep(pd$sample_group, length.out = nrow(featRattle))

# Combine data
featRattleExp <- cbind(Sample_Group = sample_group_repeated, featRattle)

# Export to CSV
write.csv(featRattleExp, file = "xcms_all_features_Rattle.csv", row.names = FALSE)

#########################################################################
## ADDITIONAL STATISTICAL ANALYSES
#########################################################################

# 1. Asegurar librerías
if(!require(qs)) install.packages("qs")
if(!require(jsonlite)) install.packages("jsonlite")

# 2. Leer tu librería de Garbanzo original
cam_data <- qs::qread("C:/M/cam.qs")

# 3. Construir la estructura exacta para Mummichog Python (Formato Azmuth)
# El error KeyError: 'id' ocurre porque faltaba este nivel superior.
mummichog_cam_model <- list(
  id = "cam",                            # Identificador que faltaba
  name = "Cicer arietinum (Chickpea)",   # Nombre común
  cpds = cam_data$cpd.lib,               # Diccionario de compuestos y masas
  pathways = cam_data$pathways,          # Lista de rutas metabólicas
  reactions = cam_data$reactions         # Red de reacciones (si existe)
)

# 4. Guardar con formato 'unboxed' (vital para que Python no lo lea como lista)
jsonlite::write_json(mummichog_cam_model, "C:/M/plant_cam.json", auto_unbox = TRUE)

message("¡ÉXITO! El archivo plant_cam.json ahora tiene el formato correcto.")

## Additional analyses can be performed as needed

#########################################################################
##  MUMMICHOG  v2   —  OFF-LINE  CHICK-PEA  ENRICHMENT ##################
#########################################################################

if (!requireNamespace("remotes", quietly = TRUE))
  install.packages("remotes", repos = "https://cloud.r-project.org")
remotes::install_github("xia-lab/MetaboAnalystR",
                        build_vignettes = FALSE,
                        upgrade         = "never",
                        force           = TRUE)

library(MetaboAnalystR)
mSet <- tryCatch(
  InitDataObjects("mass", "mummichog", FALSE),
  error=function(e) e
)
cat("Tipo de mSet:", class(mSet), "\n")

############################################################################
##  A.  (Sólo 1 vez) construir / actualizar cam.qs                        ##
############################################################################

# Ensure qs is installed
if (!requireNamespace("qs", quietly = TRUE))
  install.packages("qs", repos = "https://cloud.r-project.org")
library(qs)

# Set up directory
home_lib <- file.path(Sys.getenv("HOME"), ".R", "MetaboAnalystR")
dir.create(home_lib, showWarnings = FALSE, recursive = TRUE)

# Paths
rds_path <- file.path(home_lib, "mummichog_cam.rds")
csv_path <- "KEGG_Database.csv"          # columnas: KEGG_ID  EXACT_MASS
qs_path  <- file.path(home_lib, "cam.qs")

cat("\n### Rutas\n", rds_path, "\n", csv_path, "\n", qs_path, "\n\n")

## cargar lista y tabla KEGG ------------------------------------------------
cam     <- readRDS(rds_path)
kegg_df <- read.csv(csv_path, stringsAsFactors = FALSE)
names(kegg_df) <- toupper(names(kegg_df))      # KEGG_ID / EXACT_MASS
stopifnot(all(c("KEGG_ID","EXACT_MASS") %in% names(kegg_df)))

## filtrar sólo IDs presentes en cam ---------------------------------------
kegg_df$KEGG_ID <- sub("^cpd:", "", kegg_df$KEGG_ID)
kegg_df <- kegg_df[kegg_df$KEGG_ID %in% names(cam$cpd2pathways), ]
cat("Compuestos presentes en cam :", nrow(kegg_df), "\n")

compoundLib <- data.frame(
  mass     = as.numeric(kegg_df$EXACT_MASS),
  formula  = NA_character_,
  compound = kegg_df$KEGG_ID,
  stringsAsFactors = FALSE
)
compoundLib <- compoundLib[is.finite(compoundLib$mass), ]
cat("Filas finales en compoundLib :", nrow(compoundLib), "\n\n")

cam$compoundLib <- compoundLib
qsave(cam, qs_path)
cat("cam.qs (con compoundLib) escrito en", qs_path, "\n\n")

# TEST: Load MetaboAnalystR and check object creation (optional)
if (!requireNamespace("MetaboAnalystR", quietly = TRUE))
  install.packages("MetaboAnalystR", repos = "https://cloud.r-project.org")
library(MetaboAnalystR)

mSet <- tryCatch(
  InitDataObjects("mass", "mummichog", FALSE),
  error=function(e) e
)

cat("Tipo de mSet:", class(mSet), "\n")
print(mSet)

############################################################################
##  B.  Ejecutar Mummichog v2 OFF-LINE con la biblioteca “cam”            ##
############################################################################

#########################################################################
##  MUMMICHOG  v2   —  OFF-LINE  CHICK-PEA  ENRICHMENT ##################
#########################################################################

# 1. Apunta siempre al path correcto de librerías
library(MetaboAnalystR, lib.loc="C:/Users/Luis Fer/R-libs")
find.package("MetaboAnalystR", lib.loc="C:/Users/Luis Fer/R-libs")

# 2. Carga MetaboAnalystR (tras definir .libPaths)
library(MetaboAnalystR)

# 3. Define tu working directory (ajústalo a tu carpeta de trabajo real)
##############################################
## Set the new working directory
#############################
setwd("C:/M")
getwd()

# 4. Asegúrate de tener cam.qs y el peaklist en el working dir
stopifnot(file.exists("cam.qs"))
stopifnot(file.exists("peaklist_for_mummichog.txt"))
getwd()                         # Asegúrate de estar en el directorio correcto
list.files(pattern = "cam.qs")  # Debe aparecer "cam.qs"

library(MetaboAnalystR)
mSet <- InitDataObjects("conc", "stat", FALSE)
print(class(mSet))
str(mSet)

# 5. Inicializa el objeto para mummichog
mSet <- InitDataObjects("mass", "mummichog", FALSE)
mSet$dataSet$mode <- "positive"  # O "negative" según tus datos
print(class(mSet))
str(mSet)

# 6. Lee el archivo de picos
tab <- read.table("peaklist_for_mummichog.txt", header=TRUE, sep="\t")
head(tab)
str(tab)

mSet <- Read.PeakListData(mSet, "peaklist_for_mummichog.txt")
cat("Dim peaklist :", paste(dim(mSet$dataSet$peaklist), collapse = " x "), "\n")
print(class(mSet))
str(mSet)

# 7. Declara el FORMATO y chequea
mSet <- SetPeakFormat(mSet, "mp")
mSet <- SanityCheckData(mSet)
print(class(mSet))
str(mSet)

# 8. Ajusta parámetros
mSet$dataSet$peaklist$p.value <- as.numeric(mSet$dataSet$peaklist$p.value)
mSet$paramSet$pCutoff  <- 0.05
mSet$paramSet$mass_tol <- 100
print(class(mSet))
str(mSet)

sig_n <- sum(mSet$dataSet$peaklist$p.value <= mSet$paramSet$pCutoff, na.rm = TRUE)
cat("Picos con p ≤", mSet$paramSet$pCutoff, ":", sig_n, "\n\n")
stopifnot(sig_n > 0)

# 9. Usa tu base cam.qs y ejecuta análisis
mSet <- SetOrganism(mSet, "cam")
cat("Masas en compoundLib :", nrow(mSet$lib$compoundLib), "\n\n")
print(class(mSet))
str(mSet)

mSet <- PerformPSEA(mSet, permNum = 1000, lib = "cam")
print(class(mSet))
str(mSet)

# 10. Resultados
hit.tab <- mSet$analSet$mummichog$resTable
cat("Pathways significativos :", if (is.null(hit.tab)) 0 else nrow(hit.tab), "\n")

write.csv(hit.tab, "mummichog_pathway_hits.csv", row.names = FALSE)

if (!is.null(hit.tab) && nrow(hit.tab) > 0) {
  pdf("mummichog_pathway_enrichment.pdf", 7, 4)
  barplot(-log10(hit.tab$P.value)[1:min(10, nrow(hit.tab))],
          names.arg = substr(hit.tab$Pathway, 1, 35),
          las = 2, ylab = "-log10(p)")
  dev.off()
  message("Mummichog terminado – revisa CSV y PDF.")
} else {
  warning("No significant pathways found by Mummichog.")
}
