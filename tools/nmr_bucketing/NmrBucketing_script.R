# NMR spectra bucketing and integration functions for the NMR_Bucketing Galaxy
# tool.

round_ppm <- function(x, digits = 3) {
    factor <- 10^digits
    sign(x) * floor(abs(x) * factor + 0.5 + 1e-9) / factor
}

bruker_get_param <- function(acq_lines, param) {
    pattern <- paste0("^...", param, "=")
    matches <- acq_lines[which(simplify2array(regexpr(pattern, acq_lines)) > 0)]
    as.numeric(gsub("^[^=]+= ", "", matches))
}

read_bruker_spectrum <- function(sample_dir) {
    acq_file <- file.path(sample_dir, "acqus")
    proc_dir <- file.path(sample_dir, "pdata", "1")
    spec_file <- file.path(proc_dir, "1r")
    proc_file <- file.path(proc_dir, "procs")

    acq <- readLines(acq_file)
    td <- bruker_get_param(acq, "TD")
    sw <- bruker_get_param(acq, "SW")
    dtypa <- bruker_get_param(acq, "DTYPA")
    byte_order <- "little"
    size <- ifelse(dtypa == 0, 4, 8)

    proc <- readLines(proc_file)
    offset <- bruker_get_param(proc, "OFFSET")
    si <- bruker_get_param(proc, "SI")

    to_read <- file(spec_file, "rb")
    on.exit(close(to_read), add = TRUE)
    max_td_si <- max(td, si)
    signal <- rev(readBin(to_read,
        what = "int", size = size, n = max_td_si, signed = TRUE,
        endian = byte_order
    ))

    n_points <- length(signal)
    dppm <- sw / (n_points - 1)
    ppm_seq <- seq(from = offset - sw, to = offset, by = dppm)
    signal <- 100 * signal / max(signal)
    cbind(ppm_seq, signal)
}

bucket_spectrum <- function(
  spectrum, bucket_size, exclusion_zone_matrix = NULL,
  sample_name = "Bucket"
) {
    b <- 1
    j <- 1
    n_buckets <- round((spectrum[1, 1] - spectrum[dim(spectrum)[1], 1]) / bucket_size)
    f_bucket <- matrix(rep(0, n_buckets * 2), ncol = 2)
    colnames(f_bucket) <- c("Bucket", sample_name)

    while (j < dim(spectrum)[1]) {
        bub <- spectrum[j, 1]

        exclusion_in <- FALSE
        if (!is.null(exclusion_zone_matrix)) {
            for (k in seq_len(nrow(exclusion_zone_matrix))) {
                if (bub <= exclusion_zone_matrix[k, 1] && exclusion_zone_matrix[
                    k,
                    2
                ] < bub) {
                    exclusion_in <- TRUE
                }
            }
        }

        blb <- bub - bucket_size
        bucket <- spectrum[j, ]
        while (j < dim(spectrum)[1] && spectrum[j, 1] > blb) {
            j <- j + 1
            if (spectrum[j, 1] > blb) {
                bucket <- rbind(bucket, spectrum[j, ])
            }
        }

        if (exclusion_in) {
            integral <- 0
        } else {
            s <- pracma::cumtrapz(bucket[, 1], bucket[, 2])
            integral <- abs(s[length(s)][[1]])
        }
        f_bucket[b, ] <- c(round_ppm(mean(bucket[, 1]), 3), integral)
        b <- b + 1
    }
    f_bucket
}

process_bruker_zip <- function(zipfile, left_border, right_border, bucket_size, exclusion_zone_matrix = NULL) {
    extraction_dir <- tempfile("nmr_bucketing_")
    dir.create(extraction_dir, recursive = TRUE)
    on.exit(unlink(extraction_dir, recursive = TRUE), add = TRUE)

    unzip(zipfile, exdir = extraction_dir)
    top_dirs <- list.dirs(extraction_dir, recursive = FALSE, full.names = TRUE)
    root_dir <- if (length(top_dirs) == 1) {
        top_dirs[[1]]
    } else {
        extraction_dir
    }
    entries <- list.files(root_dir, full.names = FALSE)
    sample_names <- entries[dir.exists(file.path(root_dir, entries))]

    bucketed_spectra <- NULL
    ppm <- NULL
    for (i in seq_along(sample_names)) {
        sample_dir <- file.path(root_dir, sample_names[[i]], "1")
        raw_spectrum <- read_bruker_spectrum(sample_dir)
        ordered_spectrum <- raw_spectrum[order(raw_spectrum[, 1], decreasing = TRUE), ,
            drop = FALSE
        ]
        truncated_spectrum <- ordered_spectrum[ordered_spectrum[, 1] < left_border &
            ordered_spectrum[, 1] > right_border, , drop = FALSE]
        truncated_spectrum[, 1] <- round_ppm(truncated_spectrum[, 1], 3)
        spectrum_bucket <- bucket_spectrum(
            truncated_spectrum, bucket_size, exclusion_zone_matrix,
            sample_names[[i]]
        )
        ppm <- spectrum_bucket[, 1]
        if (i == 1) {
            bucketed_spectra <- spectrum_bucket
        } else {
            bucketed_spectra <- cbind(bucketed_spectra, spectrum_bucket[, 2])
        }
        colnames(bucketed_spectra)[i + 1] <- sample_names[[i]]
    }
    list(bucketedSpectra = bucketed_spectra, ppm = ppm)
}

process_tsv_spectra <- function(
  tsvfile, left_border, right_border, bucket_size,
  exclusion_zone_matrix = NULL
) {
    spectra <- read.table(tsvfile, check.names = FALSE, header = TRUE, sep = "\t")
    sample_names <- colnames(spectra)
    bucketed_spectra <- NULL
    ppm <- NULL
    for (i in seq_len(ncol(spectra))) {
        ordered_spectrum <- cbind(as.numeric(rownames(spectra)), spectra[, i])
        ordered_spectrum <- ordered_spectrum[order(ordered_spectrum[, 1], decreasing = TRUE), ,
            drop = FALSE
        ]
        truncated_spectrum <- ordered_spectrum[ordered_spectrum[, 1] < left_border &
            ordered_spectrum[, 1] > right_border, , drop = FALSE]
        truncated_spectrum[, 1] <- round_ppm(truncated_spectrum[, 1], 3)
        spectrum_bucket <- bucket_spectrum(
            truncated_spectrum, bucket_size, exclusion_zone_matrix,
            sample_names[[i]]
        )
        ppm <- spectrum_bucket[, 1]
        if (i == 1) {
            bucketed_spectra <- spectrum_bucket
        } else {
            bucketed_spectra <- cbind(bucketed_spectra, spectrum_bucket[, 2])
        }
        colnames(bucketed_spectra)[i + 1] <- sample_names[[i]]
    }
    list(bucketedSpectra = bucketed_spectra, ppm = ppm)
}

NmrBucketing <- function(
  input_file, input_type = c("zip", "tsv"), left_border = 10,
  right_border = 0.5, bucket_size = 0.04, exclusion_zones_borders = NULL
) {
    input_type <- match.arg(input_type)

    exclusion_zone_matrix <- NULL
    if (!is.null(exclusion_zones_borders)) {
        exclusion_zone_matrix <- do.call(rbind, lapply(exclusion_zones_borders, function(x) {
            matrix(as.numeric(x),
                nrow = 1
            )
        }))
    }

    if (input_type == "zip") {
        result <- process_bruker_zip(
            input_file, left_border, right_border, bucket_size,
            exclusion_zone_matrix
        )
    } else {
        result <- process_tsv_spectra(
            input_file, left_border, right_border, bucket_size,
            exclusion_zone_matrix
        )
    }

    bucketed_spectra <- result$bucketedSpectra
    ppm <- result$ppm

    identifiers <- gsub("([- , * { } | \\[ ])", "_", colnames(bucketed_spectra)[-1])
    colnames(bucketed_spectra) <- c(colnames(bucketed_spectra)[1], identifiers)

    nonzero_buckets <- bucketed_spectra[, 1] != 0
    bucketed_spectra <- bucketed_spectra[nonzero_buckets, , drop = FALSE]
    ppm <- ppm[nonzero_buckets]
    rownames(bucketed_spectra) <- paste("B", bucketed_spectra[, 1], sep = "")
    bucketed_spectra <- bucketed_spectra[, -1, drop = FALSE]

    if (nrow(bucketed_spectra) > 0) {
        row_sums <- apply(bucketed_spectra, 1, sum)
        nonzero_rows <- row_sums != 0
        bucketed_spectra <- bucketed_spectra[nonzero_rows, , drop = FALSE]
        ppm <- ppm[nonzero_rows]
    }

    sample_metadata <- data.frame(SampleOrder = seq_len(ncol(bucketed_spectra)))
    rownames(sample_metadata) <- colnames(bucketed_spectra)
    variable_metadata <- data.frame(VariableOrder = seq_len(nrow(bucketed_spectra)))
    rownames(variable_metadata) <- rownames(bucketed_spectra)

    list(
        bucketedSpectra = bucketed_spectra, sampleMetadata = sample_metadata, variableMetadata = variable_metadata,
        ppm = ppm
    )
}

run_nmr_bucketing <- function(
  input_file, input_type = c("zip", "tsv"), bucket_width = 0.04,
  left_border = 10, right_border = 0.5, exclusion_zones_borders = NULL, graph_type = c(
      "None",
      "Overlay", "One_per_individual"
  ), ppm_precision = 2, output_data_matrix,
  output_sample_metadata, output_variable_metadata, output_graph, output_log = NULL
) {
    input_type <- match.arg(input_type)
    graph_type <- match.arg(graph_type)

    if (!is.null(output_log)) {
        sink(output_log)
        on.exit(sink(), add = TRUE)
        cat("\t PACKAGE INFO \n")
        cat("pracma\t", as.character(packageVersion("pracma")), "\n", sep = "")
        cat("\n")
    }

    outputs <- NmrBucketing(
        input_file = input_file, input_type = input_type, left_border = left_border,
        right_border = right_border, bucket_size = bucket_width, exclusion_zones_borders = exclusion_zones_borders
    )
    data_bucket <- outputs$bucketedSpectra
    data_sample <- outputs$sampleMetadata
    data_variable <- outputs$variableMetadata
    ppm <- outputs$ppm

    if (graph_type != "None") {
        plot_bucketed_spectra(
            data_bucket = data_bucket, ppm = ppm, exclusion_zones_borders = exclusion_zones_borders,
            graph_type = graph_type, output_graph = output_graph, ppm_precision = ppm_precision
        )
    }

    data_bucket_out <- cbind(rownames(data_bucket), data_bucket)
    colnames(data_bucket_out) <- c("Bucket", colnames(data_bucket_out)[-1])
    write.table(data_bucket_out,
        file = output_data_matrix, quote = FALSE, row.names = FALSE,
        sep = "\t"
    )

    data_sample_out <- cbind(rownames(data_sample), data_sample)
    colnames(data_sample_out) <- c("Sample", colnames(data_sample_out)[-1])
    write.table(data_sample_out,
        file = output_sample_metadata, quote = FALSE, row.names = FALSE,
        sep = "\t"
    )

    data_variable_out <- cbind(rownames(data_variable), data_variable)
    colnames(data_variable_out) <- c("Bucket", colnames(data_variable_out)[-1])
    write.table(data_variable_out,
        file = output_variable_metadata, quote = FALSE,
        row.names = FALSE, sep = "\t"
    )

    cat("\nEnd of 'NMR bucketing' Galaxy module call: ", as.character(Sys.time()),
        sep = ""
    )
}
