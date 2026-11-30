measure_panel <- function(panels, prevalence, min_detection) {
    available <- lapply(panels, intersect, y = names(prevalence))
    detected_genes <- names(prevalence)[prevalence >= min_detection]
    hits <- lapply(available, intersect, y = detected_genes)
    panel_sizes <- lengths(panels)
    scores <- vapply(hits, function(genes) sum(prevalence[genes]), numeric(1L))
    list(
        hits = hits,
        available = lengths(available),
        coverage = ifelse(panel_sizes > 0L, lengths(available) / panel_sizes, 1),
        score = scores / pmax(1L, panel_sizes)
    )
}

collapse_genes <- function(hits) {
    vapply(hits, paste, "", collapse = ", ")
}

score_cluster <- function(detected, cluster, catalog, settings) {
    n_cells <- ncol(detected)
    prevalence <- Matrix::rowSums(detected) / n_cells
    positive <- measure_panel(catalog$positive, prevalence, settings$min_detection)
    auxiliary <- measure_panel(catalog$auxiliary, prevalence, settings$min_detection)
    negative <- measure_panel(catalog$negative, prevalence, settings$min_detection)
    anchors <- measure_panel(catalog$anchors, prevalence, settings$min_detection)
    score <- 0.75 * positive$score + 0.25 * auxiliary$score - 0.50 * negative$score
    exclusion <- names(prevalence)[prevalence >= settings$exclusion_detection]
    exclusion_hits <- lapply(negative$hits, intersect, y = exclusion)
    eligible <- lengths(positive$hits) >= 2L &
        positive$coverage >= settings$min_coverage & score >= settings$min_score

    same_cell_count <- rep(NA_integer_, nrow(catalog))
    for (i in which(eligible)) {
        core <- detected[positive$hits[[i]], , drop = FALSE]
        support <- Matrix::colSums(core) >= 2L
        if (length(catalog$anchors[[i]]) > 0L) {
            marker_rows <- detected[anchors$hits[[i]], , drop = FALSE]
            support <- support & Matrix::colSums(marker_rows) >= 2L
        }
        same_cell_count[i] <- sum(support)
    }
    same_cell_fraction <- same_cell_count / n_cells
    passes_co_detection <- same_cell_count >= 2L &
        same_cell_fraction >= settings$min_detection

    candidates <- data.frame(
        cluster = cluster,
        catalog[c("reference_id", "label", "label_zh", "lineage",
                  "cell_ontology_id", "evidence_grade", "literature_evidence",
                  "review_reason")],
        score = score,
        positive_score = positive$score,
        auxiliary_score = auxiliary$score,
        negative_score = negative$score,
        positive_available = positive$available,
        auxiliary_available = auxiliary$available,
        negative_available = negative$available,
        positive_coverage = positive$coverage,
        negative_coverage = negative$coverage,
        positive_detected_count = lengths(positive$hits),
        positive_detected = collapse_genes(positive$hits),
        auxiliary_detected = collapse_genes(auxiliary$hits),
        negative_detected = collapse_genes(negative$hits),
        strong_exclusion = collapse_genes(exclusion_hits),
        anchors_detected = collapse_genes(anchors$hits),
        same_cell_count = same_cell_count,
        same_cell_fraction = same_cell_fraction,
        passes_panel_thresholds = eligible,
        passes_co_detection = passes_co_detection,
        stringsAsFactors = FALSE
    )
    ordered <- order(!eligible, -round(score, 12L), candidates$reference_id)
    candidates <- candidates[ordered, , drop = FALSE]
    candidates$rank <- seq_len(nrow(candidates))
    list(
        cluster = summarize_cluster(candidates, cluster, n_cells, settings),
        candidates = candidates,
        prevalence = prevalence
    )
}

summarize_cluster <- function(candidates, cluster, n_cells, settings) {
    summary <- data.frame(
        cluster = cluster,
        n_cells = n_cells,
        status = "unassigned",
        reason = "insufficient_marker_support",
        label = "Unassigned",
        lineage = NA_character_,
        reference_id = NA_character_,
        cell_ontology_id = NA_character_,
        best_candidate_id = NA_character_,
        best_candidate_label = NA_character_,
        best_score = NA_real_,
        score_gap = NA_real_,
        lineage_gap = NA_real_,
        stringsAsFactors = FALSE
    )
    supported <- candidates[candidates$positive_detected_count > 0L, , drop = FALSE]
    if (nrow(supported) > 0L) {
        summary$best_candidate_id <- supported$reference_id[1L]
        summary$best_candidate_label <- supported$label[1L]
        summary$best_score <- supported$score[1L]
    }
    if (n_cells < settings$min_cells) {
        summary$reason <- "small_cluster"
        return(summary)
    }
    eligible <- candidates[candidates$passes_panel_thresholds, , drop = FALSE]
    if (nrow(eligible) == 0L) {
        return(summary)
    }
    best <- eligible[1L, , drop = FALSE]
    rivals <- eligible[eligible$lineage != best$lineage, , drop = FALSE]
    if (nrow(eligible) > 1L) {
        summary$score_gap <- max(0, best$score - eligible$score[2L])
    }
    if (nrow(rivals) > 0L) {
        summary$lineage_gap <- max(0, best$score - rivals$score[1L])
    }
    close <- settings$min_margin + 1e-12
    if (!is.na(summary$lineage_gap) && summary$lineage_gap <= close) {
        summary$reason <- "close_lineage_scores"
        return(summary)
    }

    blockers <- c(
        insufficient_same_cell_support = !best$passes_co_detection,
        incomplete_exclusion_panel = best$negative_coverage < settings$min_coverage,
        exclusion_markers_detected = nzchar(best$strong_exclusion)
    )
    if (any(blockers)) {
        summary$status <- "review_required"
        summary$reason <- paste(names(blockers)[blockers], collapse = ", ")
        return(summary)
    }

    summary$lineage <- best$lineage
    summary$label <- best$lineage
    if (!is.na(best$review_reason)) {
        summary$status <- "review_required"
        summary$reason <- "reference_requires_review"
    } else if (!is.na(summary$score_gap) && summary$score_gap <= close) {
        summary$status <- "lineage_only"
        summary$reason <- "close_subtype_scores"
    } else {
        summary$status <- "subtype_candidate"
        summary$reason <- "marker_support"
        summary$label <- best$label
        summary$reference_id <- best$reference_id
        summary$cell_ontology_id <- best$cell_ontology_id
    }
    summary
}
