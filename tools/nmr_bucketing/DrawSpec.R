drawSpec <- function(
  X, startP = -1, endP = -1, groupLabel = NULL, useLog = -1, highBound = Inf,
  lowBound = -Inf, xlab = "index", ylab = "intensity", main = NULL, nAxisPos = 4,
  offside = 0
) {
    group_label_name <- groupLabel
    X <- as.data.frame(X)
    X <- as.matrix(X)

    if (is.finite(highBound)) {
        X[X > highBound] <- highBound
    }
    if (is.finite(lowBound)) {
        X[X < lowBound] <- lowBound
    }

    if (is.null(groupLabel)) {
        groupLabel <- factor(seq_len(nrow(X)))
    } else {
        groupLabel <- factor(groupLabel)
        group_label_name <- levels(groupLabel)
        levels(groupLabel) <- as.character(seq_along(levels(groupLabel)))
    }

    if (startP == -1) {
        startP <- 1
    }
    if (endP == -1) {
        endP <- ncol(X)
    }
    if (is.null(main)) {
        main <- paste(" ", startP + offside, "-", endP + offside)
    }

    GraphRange <- c(startP:endP)
    yn <- X[, GraphRange]
    if (useLog != -1) {
        yn <- log(yn)
    }
    if (length(yn) > ncol(X)) {
        plot(yn[1, ],
            ylim = c(min(yn), max(yn)), type = "n", ylab = ylab, xlab = xlab,
            main = main, xaxt = "n"
        )
        tempVal <- trunc(length(GraphRange) / nAxisPos)
        xPos <- c(0:nAxisPos) * tempVal
        axis(1, at = xPos, labels = colnames(X)[xPos + startP + offside])
        for (i in seq_len(length(levels(groupLabel)))) {
            groupLabelIdx <- which(groupLabel == levels(groupLabel)[i])
            color <- palette(rainbow(length(levels(groupLabel))))
            for (j in seq_along(groupLabelIdx)) {
                lines(yn[groupLabelIdx[j], ], col = color[i])
            }
        }
        if (!is.null(group_label_name)) {
            legendPos <- "topleft"
            legend(legendPos, group_label_name,
                col = seq_along(levels(groupLabel)),
                text.col = "black", pch = c(19, 19), bg = "gray90"
            )
        }
    }
    if (length(yn) == ncol(X)) {
        plot(yn,
            ylim = c(min(yn), max(yn)), type = "n", ylab = ylab, xlab = xlab,
            main = main, xaxt = "n"
        )
        tempVal <- trunc(length(GraphRange) / nAxisPos)
        xPos <- c(0:nAxisPos) * tempVal
        axis(1, at = xPos, labels = colnames(X)[xPos + startP + offside])
        lines(yn)
    }
}

get_zoom_windows <- function(data_bucket, ppm, exclusion_zones_borders = NULL, ppm_precision = 2) {
    ppm <- round(ppm, ppm_precision)
    windows <- list(seq_len(nrow(data_bucket)))
    if (is.null(exclusion_zones_borders) || length(exclusion_zones_borders) == 0) {
        return(windows)
    }

    excluded_zone <- sort(unlist(exclusion_zones_borders))
    nb_zones <- length(excluded_zone) / 2
    n <- length(excluded_zone)

    match_ppm <- function(value) {
        idx <- which(ppm == value)
        if (length(idx) == 0) {
            idx <- which.min(abs(ppm - value))
        }
        idx[[1]]
    }

    b_inf <- excluded_zone[n]
    if (round(b_inf, 1) == b_inf) {
        b_inf <- b_inf + 0.01
    }
    windows[[length(windows) + 1]] <- seq_len(match_ppm(b_inf))
    n <- n - 1

    while (n >= nb_zones && nb_zones > 1) {
        b_inf <- excluded_zone[n - 1]
        if (round(b_inf, 1) > b_inf) {
            b_inf <- b_inf + 0.01
        }
        windows[[length(windows) + 1]] <- match_ppm(excluded_zone[n]):match_ppm(b_inf)
        n <- n - 2
    }

    b_inf <- excluded_zone[1]
    if (round(b_inf, 1) <= b_inf) {
        b_inf <- b_inf + 0.01
    }
    windows[[length(windows) + 1]] <- match_ppm(b_inf):nrow(data_bucket)
    windows
}

plot_bucketed_spectra <- function(
  data_bucket, ppm, exclusion_zones_borders = NULL,
  graph_type = c("None", "Overlay", "One_per_individual"), output_graph, ppm_precision = 2
) {
    graph_type <- match.arg(graph_type)
    if (graph_type == "None") {
        return(invisible(NULL))
    }

    windows <- get_zoom_windows(data_bucket, ppm,
        exclusion_zones_borders = exclusion_zones_borders,
        ppm_precision = ppm_precision
    )

    pdf(output_graph, onefile = TRUE)
    on.exit(dev.off(), add = TRUE)

    if (graph_type == "Overlay") {
        for (window_rows in windows) {
            spectra <- data.frame(t(data_bucket[window_rows, , drop = FALSE]))
            drawSpec(spectra, xlab = "", ylab = "Intensity", main = "")
        }
    } else {
        for (i in seq_len(ncol(data_bucket))) {
            par(mfrow = c(length(windows), 1))
            for (w in seq_along(windows)) {
                window_rows <- windows[[w]]
                spectra <- data.frame(t(data_bucket[window_rows, i, drop = FALSE]))
                colnames(spectra) <- rownames(data_bucket)[window_rows]
                drawSpec(spectra, xlab = "", ylab = "Intensity", main = if (w ==
                    1) {
                    colnames(data_bucket)[i]
                } else {
                    ""
                })
            }
        }
    }
    invisible(NULL)
}
