###############################################################################
# MetaboAnalystR - Batch Functional Analysis (Mummichog v2 + GSEA Integration)
# -----------------------------------------------------------------------------
# Organism: Cicer arietinum L. (chickpea)
# Library:  Glycine max (soybean) [KEGG] — closest available legume proxy
#           in the Fabaceae family (Cicer arietinum is not in MetaboAnalyst)
# Permutations: 100,000

###############################################################################

# ==============================================================================
# SECTION 0: GLOBAL CONFIGURATION
# ==============================================================================

WORKING_DIR     <- "D:/Mummichog/Peaklist"
ORGANISM_LIB    <- "gmx_kegg"
LIB_VERSION     <- "current"
MASS_TOL_PPM    <- 500.0
ION_MODE        <- "positive"
ENFORCE_PRIMARY <- "yes"
RT_FRAC         <- 0.02
PVAL_CUTOFF     <- 0.05
MIN_PATHWAY     <- 5
PERMUTATIONS    <- 1000000
DPI             <- 150
FILE_PATTERN    <- "^peaklist_(.+)\\.txt$"

# ==============================================================================
# SECTION 1: DEPENDENCY CHECK
# ==============================================================================

cat("=== PRE-FLIGHT DEPENDENCY CHECK ===\n")

required_cran <- c("RJSONIO", "data.table")
missing_cran  <- required_cran[!sapply(required_cran, requireNamespace, quietly = TRUE)]

if (length(missing_cran) > 0) {
  cat(sprintf("  Installing: %s\n", paste(missing_cran, collapse = ", ")))
  install.packages(missing_cran, repos = "https://cloud.r-project.org", quiet = TRUE)
}

# Verify critical dependency (RJSONIO)
stopifnot("RJSONIO must be installed" = requireNamespace("RJSONIO", quietly = TRUE))
cat("  [OK] RJSONIO", paste(packageVersion("RJSONIO")), "\n")

stopifnot("MetaboAnalystR must be installed" = requireNamespace("MetaboAnalystR", quietly = TRUE))
cat("  [OK] MetaboAnalystR", paste(packageVersion("MetaboAnalystR")), "\n")
cat("  [OK] All dependencies satisfied\n\n")

# ==============================================================================
# SECTION 2: LOAD LIBRARIES AND SET THREADING
# ==============================================================================

library(MetaboAnalystR)
library(RJSONIO)
library(data.table)

# Maximize within-process thread usage for fgsea, data.table, etc.
n_cores <- parallel::detectCores(logical = TRUE)
setDTthreads(n_cores)
cat(sprintf("  CPU threads available: %d (all used by data.table/fgsea)\n", n_cores))

# Configure BiocParallel to use multiple workers within each analysis
# fgsea (used by GSEA) respects BiocParallel's registered backend
if (requireNamespace("BiocParallel", quietly = TRUE)) {
  BiocParallel::register(BiocParallel::MulticoreParam(
    workers = max(n_cores - 1, 1),
    tasks   = 0L
  ))
  cat(sprintf("  BiocParallel workers: %d\n", max(n_cores - 1, 1)))
}

cat("  NOTE: GPU (RTX 3050) is not used — mummichog/GSEA are CPU-only.\n\n")

# ==============================================================================
# SECTION 3: PRE-CACHE ORGANISM LIBRARY
# ==============================================================================

setwd(WORKING_DIR)

cache_dir <- file.path(WORKING_DIR, ".lib_cache")
dir.create(cache_dir, showWarnings = FALSE)

lib_file <- file.path(cache_dir, paste0(ORGANISM_LIB, ".qs"))
lib_url  <- paste0("https://www.metaboanalyst.ca/resources/libs/mummichog/",
                   ORGANISM_LIB, ".qs")

if (!file.exists(lib_file)) {
  cat(sprintf("  Downloading organism library: %s ...\n", ORGANISM_LIB))
  tryCatch({
    download.file(lib_url, lib_file, mode = "wb", quiet = FALSE)
    cat("  [OK] Library cached\n")
  }, error = function(e) {
    cat(sprintf("  [WARN] Pre-cache failed: %s\n", e$message))
    if (file.exists(lib_file)) file.remove(lib_file)
  })
} else {
  cat(sprintf("  [OK] Library cached: %s\n", basename(lib_file)))
}
cat("\n")

# ==============================================================================
# SECTION 4: DISCOVER INPUT FILES
# ==============================================================================

all_files <- list.files(WORKING_DIR, pattern = FILE_PATTERN, full.names = FALSE)

if (length(all_files) == 0) {
  stop("No files matching '", FILE_PATTERN, "' found in:\n  ", WORKING_DIR)
}

suffixes <- sub(FILE_PATTERN, "\\1", all_files)

cat("###############################################################\n")
cat("#  MetaboAnalystR Batch — Mummichog v2 + GSEA (Sequential)   #\n")
cat("###############################################################\n\n")
cat("  Directory:      ", WORKING_DIR, "\n")
cat("  Organism:       ", ORGANISM_LIB, " (Glycine max / soybean [KEGG])\n")
cat("  Ion mode:       ", ION_MODE, "\n")
cat("  Mass tolerance: ", MASS_TOL_PPM, " ppm\n")
cat("  P-value cutoff: ", PVAL_CUTOFF, "\n")
cat("  Min pathway:    ", MIN_PATHWAY, "\n")
cat("  Permutations:   ", format(PERMUTATIONS, big.mark = ","), "\n")
cat("  Execution:       Sequential (MetaboAnalystR is not parallel-safe)\n")
cat("  Threading:       All ", n_cores, " threads used per run (fgsea/data.table)\n\n")

cat("  Files (", length(all_files), "):\n", sep = "")
for (i in seq_along(all_files)) {
  cat(sprintf("    [%d] %s  ->  %s\n", i, all_files[i], suffixes[i]))
}

cat("\n  NOTE: Cicer arietinum is NOT in MetaboAnalyst.\n")
cat("        Using Glycine max (soybean) as closest Fabaceae proxy.\n")
cat("###############################################################\n\n")

# ==============================================================================
# SECTION 5: SEQUENTIAL BATCH PROCESSING
# ==============================================================================

batch_start <- Sys.time()

results_log <- data.frame(
  File        = character(),
  Suffix      = character(),
  Status      = character(),
  Features    = integer(),
  Pathways    = integer(),
  Elapsed_min = numeric(),
  Error       = character(),
  stringsAsFactors = FALSE
)

for (i in seq_along(all_files)) {

  input_file <- all_files[i]
  suffix     <- suffixes[i]
  run_start  <- Sys.time()

  cat("=============================================================\n")
  cat(sprintf("  [%d/%d] %s  (suffix: %s)\n",
              i, length(all_files), input_file, suffix))
  cat("=============================================================\n")

  # --- Create isolated temp directory ---
  tmp_dir <- file.path(WORKING_DIR, paste0(".tmp_", suffix))
  if (dir.exists(tmp_dir)) unlink(tmp_dir, recursive = TRUE, force = TRUE)
  dir.create(tmp_dir, showWarnings = FALSE, recursive = TRUE)

  # Copy input file to temp directory (no concurrent access issue now)
  file.copy(file.path(WORKING_DIR, input_file), tmp_dir, overwrite = TRUE)

  # Copy cached organism library so MetaboAnalystR doesn't re-download
  lib_cached <- file.path(cache_dir, paste0(ORGANISM_LIB, ".qs"))
  if (file.exists(lib_cached)) {
    file.copy(lib_cached, tmp_dir, overwrite = TRUE)
  }

  # Output directory for this suffix
  output_dir <- file.path(WORKING_DIR, paste0(suffix, "_MummichogGSEA_Output"))
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # Set working directory to isolated temp folder
  setwd(tmp_dir)

  # --- Run analysis in tryCatch ---
  analysis_ok <- tryCatch({

    cat("  [1/8] Initializing...\n")
    mSet <- InitDataObjects("mass_all", "mummichog", FALSE, DPI)

    cat("  [2/8] Setting peak format (rmp)...\n")
    mSet <- SetPeakFormat(mSet, "rmp")

    cat(sprintf("  [3/8] Instrument parameters (%s, %g ppm)...\n", ION_MODE, MASS_TOL_PPM))
    mSet <- UpdateInstrumentParameters(mSet, MASS_TOL_PPM, ION_MODE,
                                       ENFORCE_PRIMARY, RT_FRAC)

    cat(sprintf("  [4/8] Reading: %s ...\n", input_file))
    mSet <- Read.PeakListData(mSet, file.path(tmp_dir, input_file))

    cat("  [5/8] Sanity check...\n")
    mSet <- SanityCheckMummichogData(mSet)

    cat("  [6/8] Configuring Mummichog v2 + GSEA...\n")
    mSet <- SetPeakEnrichMethod(mSet, "integ", "v2")
    mSet <- SetMummichogPval(mSet, PVAL_CUTOFF)

    cat(sprintf("  [7/8] Running PSEA (%s permutations)...\n",
                format(PERMUTATIONS, big.mark = ",")))
    mSet <- PerformPSEA(mSet, ORGANISM_LIB, LIB_VERSION,
                        MIN_PATHWAY, PERMUTATIONS)

    cat("  [8/8] Generating scatter plot...\n")
    mSet <- PlotPSEAIntegPaths(mSet, "integ_peaks_0_", "png", DPI, width = NA)

    TRUE
  },
  error = function(e) {
    cat(sprintf("\n  *** ANALYSIS ERROR: %s ***\n", conditionMessage(e)))
    FALSE
  })

  # --- Collect output files regardless of analysis outcome ---
  # (the analysis might complete permutations then fail at plotting)
  cat("  Collecting output files...\n")

  # List of known MetaboAnalystR output files
  expected_files <- c(
    "mummichog_pathway_enrichment.csv",
    "mummichog_pathway_enrichment_integ.csv",
    "mummichog_matched_compound_all.csv",
    "mummichog_query_integ.json",
    "data_original.csv",
    "data_processed.csv",
    "raw_dataview.csv"
  )

  # Add any plot files
  plot_files <- list.files(tmp_dir,
                           pattern = "^(integ_peaks|peaks_to_paths|mum_).*\\.(png|pdf|svg)$",
                           full.names = FALSE)
  all_to_collect <- unique(c(expected_files, plot_files))

  n_collected <- 0
  for (fname in all_to_collect) {
    src <- file.path(tmp_dir, fname)
    if (file.exists(src)) {
      dest <- file.path(output_dir, paste0(suffix, "_", fname))
      file.copy(src, dest, overwrite = TRUE)
      n_collected <- n_collected + 1
      cat(sprintf("    [OK] %s_%s\n", suffix, fname))
    }
  }

  # Save mSet if it exists
  if (exists("mSet") && !is.null(mSet)) {
    tryCatch({
      save(mSet, file = file.path(output_dir, paste0(suffix, "_mSet_object.RData")))
      cat(sprintf("    [OK] %s_mSet_object.RData\n", suffix))
    }, error = function(e) {
      cat(sprintf("    [--] Could not save mSet: %s\n", e$message))
    })
  }

  # --- Count features and pathways (with safe read) ---
  n_features <- NA_integer_
  n_pathways <- NA_integer_

  # MetaboAnalystR CSVs have pathway names in column 1 which may contain
  # duplicates; row.names = NULL prevents R from using them as row names.
  tryCatch({
    proc_file <- file.path(tmp_dir, "data_processed.csv")
    if (file.exists(proc_file)) {
      n_features <- nrow(read.csv(proc_file, row.names = NULL))
    }
  }, error = function(e) {
    cat(sprintf("    [WARN] Could not count features: %s\n", e$message))
  })

  tryCatch({
    # Try the detailed enrichment file first, then the summary
    enrich_file <- file.path(tmp_dir, "mummichog_pathway_enrichment.csv")
    if (!file.exists(enrich_file)) {
      enrich_file <- file.path(tmp_dir, "mummichog_pathway_enrichment_integ.csv")
    }
    if (file.exists(enrich_file)) {
      n_pathways <- nrow(read.csv(enrich_file, row.names = NULL))
    }
  }, error = function(e) {
    cat(sprintf("    [WARN] Could not count pathways: %s\n", e$message))
  })

  # --- Determine final status ---
  # If analysis failed but we still collected output files, mark as PARTIAL
  run_error <- ""
  if (analysis_ok) {
    run_status <- "SUCCESS"
  } else if (n_collected > 0) {
    run_status <- "PARTIAL"
    run_error  <- "Analysis errored but output files were recovered"
  } else {
    run_status <- "FAILED"
    # Capture the error from the tryCatch scope
    run_error <- tryCatch({
      # Re-read any error that was printed
      "See console output above"
    }, error = function(e) conditionMessage(e))
  }

  run_elapsed <- as.numeric(difftime(Sys.time(), run_start, units = "mins"))

  # Log result
  results_log <- rbind(results_log, data.frame(
    File        = input_file,
    Suffix      = suffix,
    Status      = run_status,
    Features    = ifelse(is.null(n_features), NA, n_features),
    Pathways    = ifelse(is.null(n_pathways), NA, n_pathways),
    Elapsed_min = round(run_elapsed, 2),
    Error       = run_error,
    stringsAsFactors = FALSE
  ))

  cat(sprintf("\n  >> %s: %s | %d files collected | %.1f min\n",
              suffix, run_status, n_collected, run_elapsed))

  # --- Cleanup ---
  setwd(WORKING_DIR)
  unlink(tmp_dir, recursive = TRUE, force = TRUE)

  # Free memory between runs
  if (exists("mSet")) { rm(mSet); gc(verbose = FALSE) }

  cat("\n")
}

# ==============================================================================
# SECTION 6: BATCH SUMMARY
# ==============================================================================

batch_elapsed <- as.numeric(difftime(Sys.time(), batch_start, units = "mins"))
setwd(WORKING_DIR)

cat("###############################################################\n")
cat("#  BATCH COMPLETE                                             #\n")
cat("###############################################################\n\n")
cat(sprintf("  Total: %.1f min (%.2f hours)\n\n", batch_elapsed, batch_elapsed / 60))

cat("  -------------------------------------------------------------\n")
cat(sprintf("  %-6s %-9s %8s %8s %9s  %s\n",
            "Suffix", "Status", "Features", "Pathways", "Time(min)", "Error"))
cat("  -------------------------------------------------------------\n")
for (j in seq_len(nrow(results_log))) {
  r <- results_log[j, ]
  err_msg <- if (!is.na(r$Error) && nchar(r$Error) > 0) substr(r$Error, 1, 35) else ""
  cat(sprintf("  %-6s %-9s %8s %8s %9.1f  %s\n",
              r$Suffix, r$Status,
              ifelse(is.na(r$Features), "N/A", as.character(r$Features)),
              ifelse(is.na(r$Pathways), "N/A", as.character(r$Pathways)),
              r$Elapsed_min, err_msg))
}
cat("  -------------------------------------------------------------\n")

n_ok      <- sum(results_log$Status == "SUCCESS")
n_partial <- sum(results_log$Status == "PARTIAL")
n_fail    <- sum(results_log$Status == "FAILED")
cat(sprintf("\n  %d SUCCESS", n_ok))
if (n_partial > 0) cat(sprintf(", %d PARTIAL", n_partial))
if (n_fail > 0)    cat(sprintf(", %d FAILED", n_fail))
cat(sprintf(" out of %d total\n", nrow(results_log)))

# Save logs
write.csv(results_log, "batch_processing_log.csv", row.names = FALSE)
writeLines(capture.output(sessionInfo()), "session_info.txt")
cat("  Saved: batch_processing_log.csv, session_info.txt\n")

# Show output structure for successful runs
cat("\n  Output folders:\n")
for (j in seq_len(nrow(results_log))) {
  r <- results_log[j, ]
  s <- r$Suffix
  odir <- paste0(s, "_MummichogGSEA_Output/")
  if (r$Status %in% c("SUCCESS", "PARTIAL")) {
    cat(sprintf("    %s\n", odir))
    # List actual files in the output folder
    out_path <- file.path(WORKING_DIR, odir)
    if (dir.exists(out_path)) {
      actual_files <- list.files(out_path, full.names = FALSE)
      for (af in actual_files) {
        cat(sprintf("      %s\n", af))
      }
    }
  } else {
    cat(sprintf("    [FAILED] %s — %s\n", s, r$Error))
  }
}

cat("\n###############################################################\n")
cat("#  CAVEATS                                                    #\n")
cat("#  1. Glycine max (soybean) used as proxy for Cicer arietinum #\n")
cat("#  2. 100k permutations => p-value resolution 1e-5            #\n")
cat("#  3. CSV columns/order match MetaboAnalyst web server        #\n")
cat("#  4. Sequential execution — MetaboAnalystR not parallel-safe #\n")
cat("###############################################################\n")
