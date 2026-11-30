check_threshold <- function(value, name, lower, upper, integer = FALSE) {
    if (!is.numeric(value) || is.complex(value) || length(value) != 1L ||
        !is.finite(value) || value < lower || value > upper ||
        (integer && value != floor(value))) {
        stop("'", name, "' must be ", if (integer) "an integer" else "a number",
             " between ", lower, " and ", upper, ".", call. = FALSE)
    }
}

annotate_asthma <- function(x, reference, clusters = NULL, assay = NULL,
                            layer = NULL, gene_symbols = NULL, min_cells = 5L,
                            min_detection = 0.15, min_coverage = 0.5,
                            min_score = 0.12, min_margin = 0.05) {
    settings <- list(
        min_cells = min_cells, min_detection = min_detection,
        min_coverage = min_coverage, min_score = min_score, min_margin = min_margin
    )
    check_threshold(min_cells, "min_cells", 2, Inf, integer = TRUE)
    for (name in c("min_detection", "min_coverage", "min_score", "min_margin")) {
        lower <- if (name %in% c("min_detection", "min_coverage")) .Machine$double.eps else 0
        check_threshold(settings[[name]], name, lower, 1)
    }
    settings$exclusion_detection <- max(0.25, min_detection)

    catalog <- asthma_reference(reference)
    input <- read_expression(x, clusters, assay, layer)
    features <- select_features(input$expression, catalog,
                                reference_spec(reference)$legacy, gene_symbols)
    groups <- split(seq_along(input$clusters),
                    factor(input$clusters, levels = unique(input$clusters)))
    scored <- lapply(names(groups), function(cluster) {
        cells <- groups[[cluster]]
        score_cluster(features$detected[, cells, drop = FALSE], cluster,
                      catalog, settings)
    })
    cluster_table <- do.call(rbind, lapply(scored, `[[`, "cluster"))
    candidate_table <- do.call(rbind, lapply(scored, `[[`, "candidates"))
    marker_detection <- do.call(cbind, lapply(scored, `[[`, "prevalence"))
    colnames(marker_detection) <- names(groups)
    rownames(cluster_table) <- rownames(candidate_table) <- NULL

    cell_table <- cluster_table[match(input$clusters, cluster_table$cluster),
                                c("cluster", "label", "status", "lineage",
                                  "reference_id", "cell_ontology_id"), drop = FALSE]
    cell_table <- data.frame(cell = colnames(features$detected), cell_table,
                             row.names = NULL, stringsAsFactors = FALSE)
    list(
        clusters = cluster_table,
        candidates = candidate_table,
        cells = cell_table,
        marker_detection = marker_detection,
        feature_map = features$map,
        unresolved_symbols = features$unresolved_symbols,
        input = input$source,
        parameters = c(
            list(reference = reference,
                 reference_version = attr(catalog, "reference_version"),
                 reference_sha256 = attr(catalog, "source_sha256"),
                 package_version = as.character(utils::packageVersion("AsthmaCellAtlas"))),
            settings
        )
    )
}
