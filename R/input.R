check_name <- function(value, argument) {
    if (!is.character(value) || length(value) != 1L ||
        is.na(value) || !nzchar(trimws(value))) {
        stop("'", argument, "' must be a single non-empty name.", call. = FALSE)
    }
}

check_unique_names <- function(value, argument) {
    if (is.null(value) || anyNA(value) || any(!nzchar(trimws(value))) ||
        anyDuplicated(value)) {
        stop(argument, " must be present, non-empty and unique.", call. = FALSE)
    }
}

cluster_column <- function(metadata, name) {
    if (!name %in% colnames(metadata)) {
        stop("Cluster metadata column '", name, "' was not found.", call. = FALSE)
    }
    labels <- metadata[[name]]
    names(labels) <- rownames(metadata)
    labels
}

read_expression <- function(x, clusters, assay, layer) {
    source <- list(class = "matrix", assay = NULL, layer = NULL)
    if (inherits(x, "Seurat")) {
        if (!requireNamespace("SeuratObject", quietly = TRUE)) {
            stop("Install SeuratObject (>= 5.0.0) to read a Seurat object.",
                 call. = FALSE)
        }
        assay_name <- if (is.null(assay)) "RNA" else assay
        layer_name <- if (is.null(layer)) "data" else layer
        check_name(assay_name, "assay")
        check_name(layer_name, "layer")
        if (assay_name %in% c("integrated", "SCT") || layer_name == "scale.data") {
            stop("Choose an RNA assay with counts or non-negative RNA data.",
                 call. = FALSE)
        }
        if (!assay_name %in% SeuratObject::Assays(x)) {
            stop("Seurat assay '", assay_name, "' was not found.", call. = FALSE)
        }
        assay_object <- x[[assay_name]]
        layers <- SeuratObject::Layers(assay_object, search = NA)
        if (!layer_name %in% layers) {
            if (any(startsWith(layers, paste0(layer_name, ".")))) {
                stop("Seurat layer '", layer_name,
                     "' is split. Use SeuratObject::JoinLayers() or specify one exact layer.",
                     call. = FALSE)
            }
            stop("Seurat layer '", layer_name,
                 "' was not found. Use normalized RNA data or layer = 'counts'.",
                 call. = FALSE)
        }
        if (is.null(clusters)) {
            clusters <- SeuratObject::Idents(x)
        } else if (is.character(clusters) && length(clusters) == 1L &&
                   is.null(names(clusters))) {
            check_name(clusters, "clusters")
            clusters <- cluster_column(x[[]], clusters)
        }
        source <- list(class = "Seurat", assay = assay_name, layer = layer_name)
        x <- SeuratObject::LayerData(assay_object, layer = layer_name)
    } else if (inherits(x, "SingleCellExperiment")) {
        if (!requireNamespace("SingleCellExperiment", quietly = TRUE) ||
            !requireNamespace("SummarizedExperiment", quietly = TRUE)) {
            stop("Install SingleCellExperiment to read this object.", call. = FALSE)
        }
        if (!is.null(layer)) {
            stop("Use 'assay' to select an assay in a SingleCellExperiment.",
                 call. = FALSE)
        }
        assay_name <- if (is.null(assay)) "logcounts" else assay
        check_name(assay_name, "assay")
        if (!assay_name %in% SummarizedExperiment::assayNames(x)) {
            stop("SingleCellExperiment assay '", assay_name,
                 "' was not found. Use logcounts or assay = 'counts'.",
                 call. = FALSE)
        }
        if (is.null(clusters)) {
            clusters <- SingleCellExperiment::colLabels(x)
        } else if (is.character(clusters) && length(clusters) == 1L &&
                   is.null(names(clusters))) {
            check_name(clusters, "clusters")
            clusters <- cluster_column(SummarizedExperiment::colData(x), clusters)
        }
        source <- list(class = "SingleCellExperiment", assay = assay_name, layer = NULL)
        x <- SummarizedExperiment::assay(x, assay_name)
    } else if (!is.null(assay) || !is.null(layer)) {
        stop("'assay' and 'layer' apply to expression objects.", call. = FALSE)
    }

    if (methods::is(x, "dMatrix")) {
        values <- methods::slot(x, "x")
    } else if (is.matrix(x) && typeof(x) %in% c("double", "integer")) {
        values <- x
    } else {
        stop("Supply a numeric matrix or a numeric Matrix object with genes in rows.",
             call. = FALSE)
    }
    if (any(dim(x) < 1L) || any(!is.finite(values)) || any(values < 0)) {
        stop("The RNA expression matrix must be non-empty, finite and non-negative.",
             call. = FALSE)
    }
    check_unique_names(rownames(x), "Feature names")
    check_unique_names(colnames(x), "Cell names")

    if (is.null(clusters) || !is.null(dim(clusters)) ||
        !(is.character(clusters) || is.factor(clusters) || is.numeric(clusters))) {
        stop("Supply cluster labels per cell or an available cluster metadata column.",
             call. = FALSE)
    }
    if (!is.null(names(clusters))) {
        check_unique_names(names(clusters), "Cell names on 'clusters'")
        clusters <- clusters[match(colnames(x), names(clusters))]
    }
    clusters <- as.character(clusters)
    if (length(clusters) != ncol(x) || anyNA(clusters) ||
        any(!nzchar(trimws(clusters)))) {
        stop("Cluster labels must cover every selected cell with a non-empty label.",
             call. = FALSE)
    }
    list(expression = x, clusters = clusters, source = source)
}

select_features <- function(expression, catalog, legacy, gene_symbols) {
    features <- rownames(expression)
    symbols <- features
    mapping <- rep("symbol", length(features))
    if (!is.null(gene_symbols)) {
        if (!is.character(gene_symbols) || anyNA(gene_symbols) ||
            any(!nzchar(trimws(gene_symbols)))) {
            stop("'gene_symbols' must be a named character vector of gene symbols.",
                 call. = FALSE)
        }
        check_unique_names(names(gene_symbols), "Feature keys on 'gene_symbols'")
        provided <- match(features, names(gene_symbols))
        if (all(is.na(provided))) {
            stop("No 'gene_symbols' keys match input feature names.", call. = FALSE)
        }
        mapped <- !is.na(provided)
        symbols[mapped] <- unname(gene_symbols[provided[mapped]])
        mapping[mapped] <- "provided"
    }
    automatic <- mapping == "symbol" & features %in% names(legacy)
    symbols[automatic] <- unname(legacy[features[automatic]])
    mapping[automatic] <- "legacy_alias"

    panel <- unique(unlist(c(catalog$positive, catalog$auxiliary,
                             catalog$negative, catalog$anchors), use.names = FALSE))
    relevant <- which(symbols %in% panel)
    direct <- relevant[!automatic[relevant]]
    duplicates <- unique(symbols[direct][duplicated(symbols[direct])])
    if (length(duplicates)) {
        stop("Several features map to the same reference symbol: ",
             paste(utils::head(duplicates), collapse = ", "),
             ". Resolve these using the reference GTF before annotation.",
             call. = FALSE)
    }
    aliases <- relevant[automatic[relevant] & !symbols[relevant] %in% symbols[direct]]
    selected <- sort(c(direct, aliases))
    core <- unique(unlist(catalog$positive, use.names = FALSE))
    if (sum(core %in% symbols[selected]) < 2L) {
        stop("Fewer than two core reference genes match. Check the species, ",
             "tissue, and gene symbols (or supply 'gene_symbols' for feature IDs).",
             call. = FALSE)
    }

    detected <- expression[selected, , drop = FALSE] > 0
    rownames(detected) <- symbols[selected]
    list(
        detected = detected,
        map = data.frame(feature = features[relevant], symbol = symbols[relevant],
                         mapping = mapping[relevant],
                         used = relevant %in% selected, stringsAsFactors = FALSE),
        unresolved_symbols = features[features == "MPP6" & mapping == "symbol" &
                                      attr(catalog, "reference") == "human_whole_blood"]
    )
}
