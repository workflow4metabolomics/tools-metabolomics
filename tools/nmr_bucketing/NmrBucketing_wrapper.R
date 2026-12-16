#!/usr/bin/env Rscript

parse_cli_args <- function(args) {
    opts <- list()
    i <- 1
    while (i <= length(args)) {
        key <- sub("^--", "", args[[i]])
        if (i == length(args) || grepl("^--", args[[i + 1]])) {
            opts[[key]] <- c(opts[[key]], TRUE)
            i <- i + 1
        } else {
            opts[[key]] <- c(opts[[key]], args[[i + 1]])
            i <- i + 2
        }
    }
    opts
}

source_local <- function(fname) {
    argv <- commandArgs(trailingOnly = FALSE)
    base_dir <- dirname(substring(argv[grep("--file=", argv)], 8))
    source(file.path(base_dir, fname))
}

source_local("NmrBucketing_script.R")
source_local("DrawSpec.R")

opts <- parse_cli_args(commandArgs(trailingOnly = TRUE))

input_type <- if (!is.null(opts$zipfile)) "zip" else "tsv"
input_file <- if (input_type == "zip") opts$zipfile[[1]] else opts$tsvfile[[1]]

exclusion_zones_borders <- NULL
if (!is.null(opts$zone_exclusion_left)) {
    exclusion_zones_borders <- Map(
        function(left, right) c(as.numeric(left), as.numeric(right)),
        opts$zone_exclusion_left, opts$zone_exclusion_right
    )
}

run_nmr_bucketing(
    input_file = input_file, input_type = input_type, bucket_width = as.numeric(opts$bucket_width[[1]]),
    left_border = as.numeric(opts$left_border[[1]]), right_border = as.numeric(opts$right_border[[1]]),
    exclusion_zones_borders = exclusion_zones_borders, graph_type = opts$graphType[[1]],
    ppm_precision = if (is.null(opts$ppm_precision)) 2L else as.integer(opts$ppm_precision[[1]]),
    output_data_matrix = opts$dataMatrixOut[[1]], output_sample_metadata = opts$sampleOut[[1]],
    output_variable_metadata = opts$variableOut[[1]], output_graph = opts$graphOut[[1]],
    output_log = opts$logOut[[1]]
)
