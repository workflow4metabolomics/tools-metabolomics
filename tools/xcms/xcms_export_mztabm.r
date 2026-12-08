#!/usr/bin/env Rscript

# ----- xcms_export_mztabm.r -----
# Export an XCMS result object (XCMSnExp, as created by the xcms_* Galaxy
# tools and stored in image.RData files) to a mzTab-M file.
#
# The export uses the SummarizedExperiment infrastructure: the XCMS result
# object is converted into a SummarizedExperiment (abundance matrix, feature
# metadata and sample metadata) which is then converted into an mzTab-M
# (MTD + SMF sections) object with the RmzTabM package and written to disk
# (optionally validated with the official jmztabm validator).
#
# Usage (Galaxy passes arguments as 'name value' pairs, parsed by
# batch::parseCommandArgs through lib.r):
#
#   Rscript xcms_export_mztabm.r image <input.RData> [outputFile <file>] ...
#
# Parameters:
#   image       : input RData containing the XCMSnExp object (required)
#   outputFile  : name of the generated mzTab-M file (default: result.mzTab-m)
#   intval      : intensity value used for the abundance matrix:
#                 into, maxo or intb (default: into)
#   studyId     : project/study identifier written to the MTD section
#   title       : study title written to the MTD section
#   email       : contact email written to the MTD section
#   contact     : contact person written to the MTD section
#   affiliation : contact affiliation written to the MTD section
#   orcid       : contact ORCID (dddd-dddd-dddd-dddd) written to the MTD
#                 section. The contact information (contact, email, orcid) is
#                 optional but has to be provided as a whole.
#   polarity    : scan polarity of the MS runs: positive or negative
#                 (default: positive). The polarity is not stored inside the
#                 XCMSnExp object and can therefore not be derived from it.
#   validate    : validate the generated file with the official mzTab-M
#                 validator: TRUE/FALSE (default: TRUE). The first validation
#                 downloads the validator (needs internet connectivity).
#
# Environment:
#   The script requires xcms, SummarizedExperiment and RmzTabM. RmzTabM is
#   the Bioconductor reference implementation for mzTab-M import/export; it
#   requires R >= 4.6 and is not (yet) available as conda package, therefore
#   the R environment is built with micromamba + BiocManager:
#
#     micromamba create -y -n xcms_mztabm_export -c conda-forge \
#         "r-base=4.6.*" gcc_linux-64 gxx_linux-64 gfortran_linux-64 \
#         make cmake libnetcdf hdf5 libxml2 libxml2-devel bzip2 zlib pkg-config
#     P=/home/$USER/micromamba/envs/xcms_mztabm_export
#     CC=x86_64-conda-linux-gnu-cc CXX=x86_64-conda-linux-gnu-c++ \
#     FC=x86_64-conda-linux-gnu-gfortran PATH=$P/bin:$PATH \
#     $P/bin/Rscript -e 'install.packages("BiocManager", repos="https://cloud.r-project.org")
#       BiocManager::install(c("RmzTabM", "xcms"), update=FALSE, ask=FALSE, Ncpus=8)'
#
#   The batch package (needed by parseCommandArgs in lib.r) can be added
#   with install.packages("batch"). Verified with R 4.6.2, xcms 4.12.0,
#   MSnbase 2.40.0, RmzTabM 1.0.0.
#
#   Note on versions: macros_xcms.xml pins bioconductor-xcms 3.12.0 (R 4.1),
#   but RmzTabM requires R >= 4.6, so current xcms/R releases are used here.
#   Old (xcms 3.12) XCMSnExp objects are still readable by current xcms
#   versions.

# Import the different functions
source_local <- function(fname) {
    argv <- commandArgs(trailingOnly = FALSE)
    base_dir <- dirname(substring(argv[grep("--file=", argv)], 8))
    source(paste(base_dir, fname, sep = "/"))
}
source_local("lib.r")

pkgs <- c("xcms", "SummarizedExperiment", "RmzTabM", "methods")
loadAndDisplayPackages(pkgs)
cat("\n\n")

args <- parseCommandArgs(evaluate = FALSE)
if (is.null(args$image))
    stop("ERROR: no input file provided. Usage: xcms_export_mztabm.r image <input.RData> [outputFile <file>]", call. = FALSE)
outputFile <- if (is.null(args$outputFile)) "result.mzTab-m" else args$outputFile
intval <- if (is.null(args$intval)) "into" else args$intval
studyId <- if (is.null(args$studyId)) "XCMS-EXPORT" else args$studyId
title <- if (is.null(args$title)) "xcms preprocessing results exported to mzTab-M" else args$title
email <- if (is.null(args$email)) "" else args$email
contact <- if (is.null(args$contact)) "" else args$contact
affiliation <- if (is.null(args$affiliation)) "" else args$affiliation
orcid <- if (is.null(args$orcid)) "" else args$orcid
polarity <- if (is.null(args$polarity)) "positive" else args$polarity
validate <- if (is.null(args$validate)) TRUE else as.logical(args$validate)

cat("\tLOAD INPUT\n")
loadedObjects <- load(args$image)
# Retrieve the XCMS result object from the loaded image
xobj <- NULL
for (name in c("xdata", "raw_data")) {
    if (exists(name) && is(get(name), "MSnExp")) {
        xobj <- get(name)
        break
    }
}
if (is.null(xobj)) {
    candidates <- loadedObjects[sapply(loadedObjects, function(n) is(get(n), "MSnExp"))]
    if (length(candidates) == 0)
        stop("ERROR: the RData doesn't contain any MSnExp/XCMSnExp object.", call. = FALSE)
    xobj <- get(candidates[1])
}
xdata <- xobj
cat("Input object:", class(xdata), "-", length(xdata), "spectra\n")

cat("\tBUILD SUMMARIZED EXPERIMENT\n")
# Abundance matrix: feature intensities per sample, with gap-filled values
# when available.
fv <- featureValues(xdata, value = intval, fill = TRUE)
# As in the other peak list outputs of these tools, NA values (peaks not
# found and not gap-filled in a sample) are replaced by 0.
nNA <- sum(is.na(fv))
if (nNA > 0) {
    cat("Replace", nNA, "NA values by 0 in the abundance matrix\n")
    fv[is.na(fv)] <- 0
}
# Feature (row) metadata.
fd <- as.data.frame(featureDefinitions(xdata))
# Older xcms versions report 'mz'/'rt' instead of 'mzmed'/'rtmed'.
if (!("mzmed" %in% colnames(fd)) && ("mz" %in% colnames(fd))) fd$mzmed <- fd$mz
if (!("rtmed" %in% colnames(fd)) && ("rt" %in% colnames(fd))) fd$rtmed <- fd$rt
fd$feature_id <- rownames(fd)
keepCols <- c("feature_id", "mzmed", "rtmed", "mzmin", "mzmax", "rtmin", "rtmax",
              "npeaks", "adduct", "ion")
fd <- fd[, intersect(keepCols, colnames(fd)), drop = FALSE]
# Sample (column) metadata: sample names and groups from the object's
# phenoData, raw file names from the object's file list.
pheno <- as.data.frame(xdata@phenoData@data)
meta <- NULL
if (nrow(pheno) > 0) {
    idx <- match(colnames(fv), basename(rownames(pheno)))
    if (any(is.na(idx)) && nrow(pheno) == ncol(fv)) idx <- seq_len(nrow(pheno))
    if (!any(is.na(idx)))
        meta <- pheno[idx, setdiff(colnames(pheno), "sample_name"), drop = FALSE]
}
colData <- data.frame(sample_name = colnames(fv),
                      derived_spectra_data_file = colnames(fv),
                      polarity = rep(polarity, ncol(fv)),
                      stringsAsFactors = FALSE)
if (!is.null(meta)) {
    rownames(meta) <- NULL
    colData <- cbind(colData, meta)
}
rownames(colData) <- colnames(fv)
# Study variable groups: all phenoData columns (e.g. sample_group or class).
groupCols <- if (is.null(meta)) character(0) else colnames(meta)
se <- SummarizedExperiment(assays = list(filled = fv),
                           rowData = DataFrame(fd, row.names = rownames(fd)),
                           colData = DataFrame(colData, row.names = rownames(colData)))
cat("Features:", nrow(se), "- samples:", ncol(se),
    "- study variable groups:", paste(groupCols, collapse = ", "), "\n")

cat("\tBUILD MZTAB-M\n")
# Mapping of mzTab-M fields to SummarizedExperiment metadata columns.
scols <- sampleCols(sample = "sample_name")
mscols <- msRunCols(location = "derived_spectra_data_file", scan_polarity = "polarity")
acols <- assayCols(assay = "derived_spectra_data_file")
smf_map <- c(exp_mass_to_charge = "mzmed",
             retention_time_in_seconds = "rtmed",
             retention_time_in_seconds_start = "rtmin",
             retention_time_in_seconds_end = "rtmax",
             min_mass_to_charge = "mzmin",
             max_mass_to_charge = "mzmax",
             feature_id = "feature_id")
if ("adduct" %in% colnames(fd)) smf_map["adduct_ion"] <- "adduct"
smf_cols <- do.call(smfCols, as.list(smf_map))
mzt <- MzTabM(se, id = studyId,
              sampleCols = scols, msRunCols = mscols, assayCols = acols,
              groups = groupCols, smfCols. = smf_cols, assayName = "filled")
# Metadata which cannot be derived from the XCMS result object.
mzt <- setMtdField(mzt, "title", title)
mzt <- setMtdField(mzt, "software",
                   paste0("[MS, MS:1001582, xcms, ", as.character(packageVersion("xcms")), "]"))
if (nchar(email) > 0 || nchar(contact) > 0 || nchar(orcid) > 0) {
    if (!(nchar(email) > 0 && nchar(contact) > 0 && nchar(orcid) > 0))
        stop("ERROR: the parameters contact, email and orcid have to be provided together.", call. = FALSE)
    mzt <- setMtdContact(mzt, name = contact, affiliation = affiliation,
                         email = email, orcid = orcid)
}

cat("\tEXPORT\n")
# writeMzTabM() appends '.mztab' to file names not ending on '.mztab'/'.mzTab'
# - make sure the file is eventually written as requested by outputFile.
writtenFile <- outputFile
if (!grepl(".mztab$|.mzTab$", outputFile)) writtenFile <- paste0(outputFile, ".mztab")
res <- writeMzTabM(mzt, path = outputFile, validate = validate)
if (writtenFile != outputFile) file.rename(writtenFile, outputFile)
cat("mzTab-M file written:", outputFile, "\n")
if (!is.null(res)) print(res)
