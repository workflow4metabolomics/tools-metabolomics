#' Install required packages
# install.packages("BiocManager")

#!/usr/bin/env Rscript
## xcms_to_mztabm.R -- convert the three W4M/xcms tabular outputs into one
## mzTab-M 2.1 file (profile M+F: metadata + small molecule features).
##
# Requires R >= 4.5, Bioconductor 3.24:
# BiocManager::install(c("SummarizedExperiment", "RmzTabM"))

## Usage:
##   Rscript xcms_to_mztabm.R \
##     --variable_metadata variableMetadata.tsv \
##     --data_matrix       dataMatrix.tsv \
##     --sample_metadata   sampleMetadata.tsv \
##     --output            result.mztab \
##     [--mztab_id xcms-export] [--xcms_version 4.4.0] \
##     [--factor_col class] [--polarity positive] \
##     [--ms_run_col "Raw file"] [--validate FALSE]

suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(RmzTabM)
})

## ---------------------------------------------------------------------------
## Helpers
## ---------------------------------------------------------------------------

parse_args <- function(argv, defaults = list()) {
    out <- defaults
    if (length(argv)) {
        if (length(argv) %% 2L != 0L)
            stop("Arguments must come as --key value pairs.")
        keys <- sub("^--", "", argv[seq(1, length(argv), by = 2)])
        vals <- argv[seq(2, length(argv), by = 2)]
        out[keys] <- vals
    }
    out
}

## mzTab-M forbids scientific notation; as.character() would produce it for
## small/large doubles, so format all numbers as plain decimals ourselves.
## NA stays NA (RmzTabM encodes it as "null"), NaN is preserved as "NaN".
fmt_plain <- function(x) {
    vapply(as.numeric(x), function(v) {
        if (is.nan(v)) "NaN"
        else if (is.na(v)) NA_character_
        else format(v, scientific = FALSE, digits = 15, trim = TRUE)
    }, character(1), USE.NAMES = FALSE)
}

read_w4m_table <- function(path) {
    read.delim(path, check.names = FALSE, quote = "", stringsAsFactors = FALSE)
}

## ---------------------------------------------------------------------------
## 1. Arguments
## ---------------------------------------------------------------------------

args <- parse_args(commandArgs(trailingOnly = TRUE), defaults = list(
    mztab_id = "xcms-export", xcms_version = "", factor_col = "class",
    polarity = "positive", ms_run_col = "", validate = "FALSE"))

required <- c("variable_metadata", "data_matrix", "sample_metadata", "output")
miss <- setdiff(required, names(args))
if (length(miss))
    stop("Missing required arguments: ", paste0("--", miss, collapse = ", "))
if (!args$polarity %in% c("positive", "negative"))
    stop("--polarity must be 'positive' or 'negative' ",
         "(mzTab-M expects one file per polarity).")

## ---------------------------------------------------------------------------
## 2. Read and cross-validate the W4M tables
## ---------------------------------------------------------------------------

vm <- read_w4m_table(args$variable_metadata)  # rows = features
dm <- read_w4m_table(args$data_matrix)       # rows = features, cols = samples
sm <- read_w4m_table(args$sample_metadata)   # rows = samples

if (!"name" %in% colnames(vm))
    stop("variableMetadata: no 'name' (feature ID) column.")
if (!all(c("mz", "rt") %in% colnames(vm)))
    stop("variableMetadata: 'mz' and 'rt' columns are required.")
if (!"sample_name" %in% colnames(sm))
    stop("sampleMetadata: no 'sample_name' column.")
if (ncol(dm) < 2L)
    stop("dataMatrix: expected feature ID column plus >= 1 sample column.")

feat_vm <- vm$name
feat_dm <- as.character(dm[[1]])
if (anyDuplicated(feat_vm)) stop("variableMetadata: duplicated feature names.")
if (anyDuplicated(feat_dm)) stop("dataMatrix: duplicated feature names.")
if (!setequal(feat_vm, feat_dm))
    stop("Feature IDs differ between variableMetadata and dataMatrix.")
dm <- dm[match(feat_vm, feat_dm), , drop = FALSE]  # align rows to vm order

samples <- as.character(sm$sample_name)
if (!setequal(colnames(dm)[-1], samples))
    stop("Sample names differ between dataMatrix and sampleMetadata.")
dm <- dm[, c(1, match(samples, colnames(dm)[-1]) + 1), drop = FALSE]

num_ok <- vapply(dm[, -1, drop = FALSE],
                 function(z) is.numeric(z) || is.logical(z), logical(1))
if (!all(num_ok))
    stop("dataMatrix: non-numeric abundance values in: ",
         paste(colnames(dm)[-1][!num_ok], collapse = ", "))

## Study variable group: the requested factor column, or a fallback
factor_col <- args$factor_col
if (!factor_col %in% colnames(sm)) {
    alternatives <- setdiff(colnames(sm), "sample_name")
    factor_col <- if (length(alternatives)) alternatives[1] else ""
    if (nzchar(args$factor_col))
        message("sampleMetadata column '", args$factor_col,
                "' not found; falling back to '",
                if (nzchar(factor_col)) factor_col else "<none>", "'.")
}
groups_arg <- if (nzchar(factor_col)) factor_col else character()

## ---------------------------------------------------------------------------
## 3. Build the SummarizedExperiment
## ---------------------------------------------------------------------------

cd <- sm
if (nzchar(args$ms_run_col) && args$ms_run_col %in% colnames(cd)) {
    cd$derived_spectra_data_file <- cd[[args$ms_run_col]]
} else {
    ## W4M tables carry no raw file locations; mzTab-M requires ms_run
    ## locations, so use a placeholder URI ("null" is also spec-allowed).
    cd$derived_spectra_data_file <- paste0("file://", samples, ".mzML")
}
cd$scan_polarity <- args$polarity

rd <- vm
rd$mz <- fmt_plain(vm$mz)   # -> exp_mass_to_charge
rd$rt <- fmt_plain(vm$rt)   # -> retention_time_in_seconds
for (col in c("rtmin", "rtmax", "mzmin", "mzmax"))
    if (col %in% colnames(vm)) rd[[col]] <- fmt_plain(vm[[col]])
for (col in c("npeaks", "ms_level"))
    if (col %in% colnames(vm)) rd[[col]] <- as.character(vm[[col]])
rd$feature_id <- feat_vm

abund <- as.matrix(dm[, -1, drop = FALSE])
abund[] <- fmt_plain(abund)  # character matrix with plain decimals
rownames(abund) <- feat_vm

se <- SummarizedExperiment(
    assays = list(raw_filled = abund),
    rowData = rd,
    colData = cd)

## Mappings to rowData columns that don't exist are dropped automatically,
## so the charge/adduct/isotopomer mappings are future-proof for
## CAMERA-annotated variableMetadata files.
smf_cols <- smfCols(
    exp_mass_to_charge = "mz",
    retention_time_in_seconds = "rt",
    retention_time_in_seconds_start = "rtmin",
    retention_time_in_seconds_end = "rtmax",
    charge = "charge",
    adduct_ion = "adduct",
    isotopomer = "isotopes",
    feature_id = "feature_id",
    mzmin = "mzmin", mzmax = "mzmax",
    npeaks = "npeaks", ms_level = "ms_level")

## ---------------------------------------------------------------------------
## 4. Compile and complete the MzTabM object
## ---------------------------------------------------------------------------

mzt <- MzTabM(se,
              id = args$mztab_id,
              sampleCols. = sampleCols(sample = "sample_name"),
              msRunCols. = msRunCols(location = "derived_spectra_data_file",
                                     scan_polarity = "scan_polarity"),
              assayCols. = assayCols(assay = "sample_name"),
              groups = groups_arg,
              smfCols. = smf_cols,
              assayName = "raw_filled")

if (nzchar(args$xcms_version))
    mzt <- setMtdField(mzt, field = "software",
                       value = sprintf("[MS, MS:1001582, XCMS, %s]",
                                       args$xcms_version))

## small_molecule_feature-quantification_unit is required for profile M+F;
## only set it if MzTabM() did not already populate it.
qunit <- tryCatch(
    getMtdField(mzt, field = "small_molecule_feature-quantification_unit")[1],
    error = function(e) NA_character_)
if (is.na(qunit))
    mzt <- setMtdField(
        mzt, field = "small_molecule_feature-quantification_unit",
        value = "[PRIDE, PRIDE:0000330, Arbitrary quantification unit, ]")

## ---------------------------------------------------------------------------
## 5. Write the file
## ---------------------------------------------------------------------------

comments <- c(
    "Created by xcms_to_mztabm.R from W4M/xcms tabular outputs",
    paste("XCMS version:",
          if (nzchar(args$xcms_version)) args$xcms_version else "not reported"))

out_path <- args$output
## writeMzTabM() appends ".mztab" to paths not ending with it; make sure the
## file lands exactly at the requested path (matters for Galaxy).
tmp_path <- if (grepl("\\.mztab$", out_path, ignore.case = TRUE)) out_path else paste0(out_path, ".mztab")

writeMzTabM(mzt, path = tmp_path, comments = comments, validate = FALSE)
if (!identical(tmp_path, out_path) && !file.rename(tmp_path, out_path))
    stop("Failed to move ", tmp_path, " to ", out_path)

## ---------------------------------------------------------------------------
## 6. Optional validation with the official jmztabm validator
##    (binary is downloaded and cached on first use -> needs internet)
## ---------------------------------------------------------------------------

if (isTRUE(as.logical(args$validate))) {
    report <- mzTabMValidator(out_path)
    print(report$messages)
    if (report$n_errors > 0)
        stop("mzTab-M validation found ", report$n_errors, " error(s).")
    message("mzTab-M validation: ", report$n_errors, " error(s), ",
            report$n_warnings, " warning(s), ", report$n_info, " info(s).")
}

message("Wrote mzTab-M 2.1 (profile M+F): ", nrow(smf(mzt)),
        " features x ", length(samples), " assays -> ", out_path)
        
# Example run on the W4M test data:
# Rscript converter.R \
#   --variable_metadata test-data/faahKO-single-class.xset.group.retcor.group.fillPeaks.variableMetadata.tsv \
#   --data_matrix       test-data/faahKO-single-class.xset.group.retcor.group.fillPeaks.dataMatrix.NAless.tsv \
#   --sample_metadata   test-data/sampleMetadata.tsv \
#   --output            test-data/faahKO.mztab \
#   --mztab_id faahKO-W4M --xcms_version 3.12.0 --factor_col class --validate TRUE