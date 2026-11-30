library(AsthmaCellAtlas)

expect_error <- function(expr, pattern) {
    outcome <- tryCatch(expr, error = identity)
    stopifnot(inherits(outcome, "error"), grepl(pattern, conditionMessage(outcome),
                                               fixed = TRUE))
}

marker_symbols <- function(reference) {
    unique(unlist(c(reference$positive, reference$auxiliary,
                    reference$negative, reference$anchors), use.names = FALSE))
}

profile <- function(reference, id) {
    row <- match(id, reference$reference_id)
    unique(c(reference$positive[[row]], reference$auxiliary[[row]],
             reference$anchors[[row]]))
}

make_example <- function(reference, groups, n_cells = 8L) {
    labels <- rep(names(groups), each = n_cells)
    symbols <- marker_symbols(reference)
    cells <- paste0("cell", seq_along(labels))
    counts <- matrix(0, length(symbols), length(cells),
                     dimnames = list(symbols, cells))
    for (group in names(groups)) {
        counts[groups[[group]], labels == group] <- 1
    }
    list(counts = counts, clusters = stats::setNames(labels, cells))
}

assigned_id <- function(fit, cluster) {
    fit$clusters$reference_id[match(cluster, fit$clusters$cluster)]
}

human <- asthma_reference("human_whole_blood")
mouse <- asthma_reference("mouse_lung")
stopifnot(
    identical(human$reference_id, sprintf("HWB-%02d", seq_len(64))),
    identical(mouse$reference_id, sprintf("MLB-%02d", seq_len(70))),
    identical(attr(human, "reference_version"), "1.0.4"),
    length(unique(unlist(c(human$positive, human$auxiliary, human$negative)))) == 498,
    length(unique(unlist(c(mouse$positive, mouse$auxiliary, mouse$negative)))) == 650,
    mouse$cell_ontology_id[mouse$reference_id == "MLB-46"] == "CL:4033044",
    human$cell_ontology_id[human$reference_id == "HWB-46"] == "CL:0000542"
)
expect_error(asthma_reference("mouse_lung_balf"), "mouse_lung")
for (ref in list(human, mouse)) {
    atlas_symbols <- unique(unlist(c(ref$positive, ref$auxiliary, ref$negative)))
    stopifnot(all(unlist(ref$anchors) %in% atlas_symbols))
    for (i in seq_len(nrow(ref))) {
        stopifnot(length(intersect(ref$anchors[[i]], ref$negative[[i]])) == 0L)
    }
}

blood <- make_example(human, list(
    eos = profile(human, "HWB-08"), b = profile(human, "HWB-54"),
    neut4 = profile(human, "HWB-05"), eos3 = profile(human, "HWB-10"),
    isg_without_lineage = c("ISG15", "IFIT1", "IFIT2", "IFIT3", "RSAD2", "MX1"),
    blank = character()
))
blood_fit <- annotate_asthma(blood$counts, "human_whole_blood", rev(blood$clusters))
stopifnot(
    assigned_id(blood_fit, "eos") == "HWB-08",
    assigned_id(blood_fit, "b") == "HWB-54",
    identical(blood_fit$cells$cell, colnames(blood$counts)),
    identical(blood_fit$cells$cluster, unname(blood$clusters)),
    nrow(blood_fit$candidates) == 6L * 64L,
    blood_fit$marker_detection["CLC", "eos"] == 1,
    blood_fit$marker_detection["CLC", "blank"] == 0,
    all(is.na(blood_fit$clusters$reference_id[3:6])),
    identical(blood_fit$clusters$best_candidate_id[3:4], c("HWB-05", "HWB-10")),
    all(blood_fit$clusters$status[3:4] == "review_required"),
    all(grepl("nasal lavage", human$review_reason[human$reference_id %in%
                                                   c("HWB-05", "HWB-10")])),
    blood_fit$clusters$status[6] == "unassigned"
)

sparse <- Matrix::Matrix(blood$counts, sparse = TRUE)
fit_sparse <- annotate_asthma(sparse, "human_whole_blood", blood$clusters)
stopifnot(identical(fit_sparse, blood_fit))
expect_error(annotate_asthma(sparse, "human_whole_blood", blood$clusters[-1]),
             "cover every selected cell")
bad <- blood$counts
bad[1L, 1L] <- -1
expect_error(annotate_asthma(bad, "human_whole_blood", blood$clusters),
             "finite and non-negative")
expect_error(annotate_asthma(blood$counts, "human_whole_blood", blood$clusters,
                             min_detection = 0), "min_detection")

lung <- make_example(mouse, list(
    am = profile(mouse, "MLB-01"), eos = profile(mouse, "MLB-09"),
    nk = profile(mouse, "MLB-33"), at2 = profile(mouse, "MLB-39"),
    siglecf_only = "Siglecf", conflict = c(profile(mouse, "MLB-09"), "Itgax"),
    from_human_lung = profile(mouse, "MLB-46")
))
lung_fit <- annotate_asthma(lung$counts, "mouse_lung", lung$clusters)
stopifnot(
    identical(lung_fit$clusters$reference_id[1:4],
              c("MLB-01", "MLB-09", "MLB-33", "MLB-39")),
    !"Klrb1c" %in% mouse$anchors[[match("MLB-33", mouse$reference_id)]],
    nrow(lung_fit$candidates) == 7L * 70L,
    lung_fit$clusters$status[5] == "unassigned",
    lung_fit$clusters$status[6] == "review_required",
    grepl("exclusion_markers_detected", lung_fit$clusters$reason[6]),
    lung_fit$clusters$best_candidate_id[7] == "MLB-46",
    is.na(lung_fit$clusters$reference_id[7]),
    grepl("verify in mouse lung", mouse$review_reason[mouse$reference_id == "MLB-46"])
)

nk <- lung$counts[, lung$clusters == "nk", drop = FALSE]
nk[c("Ncr1", "Klrd1", "Eomes"), ] <- 0
effector_only <- annotate_asthma(nk, "mouse_lung", rep("cytotoxic", ncol(nk)))
nk_candidate <- subset(effector_only$candidates, reference_id == "MLB-33")
stopifnot(nk_candidate$passes_panel_thresholds, !nk_candidate$passes_co_detection,
          is.na(effector_only$clusters$reference_id))

am <- lung$counts[, lung$clusters == "am", drop = FALSE]
am_fit <- annotate_asthma(am, "mouse_lung", rep("am", ncol(am)))
ca4 <- match("Ca4", rownames(am))
legacy <- am
rownames(legacy)[ca4] <- "Car4"
legacy_fit <- annotate_asthma(legacy, "mouse_lung", rep("am", ncol(am)))
stopifnot(identical(am_fit$clusters, legacy_fit$clusters),
          legacy_fit$feature_map$mapping[legacy_fit$feature_map$feature == "Car4"] ==
              "legacy_alias")
duplicate <- rbind(am, Car4 = rep(0, ncol(am)))
dup_fit <- annotate_asthma(duplicate, "mouse_lung", rep("am", ncol(am)))
stopifnot(identical(am_fit$clusters, dup_fit$clusters),
          !dup_fit$feature_map$used[dup_fit$feature_map$feature == "Car4"])
by_id <- am
rownames(by_id)[ca4] <- "gene_stable_id"
mapped <- annotate_asthma(by_id, "mouse_lung", rep("am", ncol(am)),
                          gene_symbols = c(gene_stable_id = "Ca4"))
stopifnot(identical(am_fit$clusters, mapped$clusters))
expect_error(annotate_asthma(duplicate, "mouse_lung", rep("am", ncol(am)),
                             gene_symbols = c(Car4 = "Ca4")),
             "Several features map to the same reference symbol")

am_ref <- mouse[mouse$reference_id == "MLB-01", ]
without_negative <- am[!rownames(am) %in% am_ref$negative[[1]], , drop = FALSE]
needs_negative <- annotate_asthma(without_negative, "mouse_lung", rep("am", ncol(am)))
stopifnot(needs_negative$clusters$status == "review_required",
          grepl("incomplete_exclusion_panel", needs_negative$clusters$reason))

early <- make_example(human, list(early = character()))
early$counts["MPO", 1:4] <- 1
early$counts["AZU1", 5:8] <- 1
split_signal <- annotate_asthma(early$counts, "human_whole_blood", early$clusters,
                                min_score = 0.05)
stopifnot(split_signal$clusters$status == "review_required",
          grepl("insufficient_same_cell_support", split_signal$clusters$reason))

b_only <- blood$counts[, blood$clusters == "b", drop = FALSE]
close <- annotate_asthma(b_only, "human_whole_blood", rep("b", ncol(b_only)),
                         min_margin = 1)
stopifnot(close$clusters$status == "lineage_only", is.na(close$clusters$reference_id))

mix <- cbind(b_only, blood$counts[, blood$clusters == "eos", drop = FALSE])
ambiguous <- annotate_asthma(mix, "human_whole_blood", rep("mixed", ncol(mix)),
                             min_margin = 1)
stopifnot(ambiguous$clusters$status == "unassigned",
          ambiguous$clusters$reason == "close_lineage_scores")

tiny <- annotate_asthma(b_only[, seq_len(3), drop = FALSE], "human_whole_blood",
                        rep("tiny", 3))
stopifnot(tiny$clusters$reason == "small_cluster", tiny$clusters$status == "unassigned")

if (requireNamespace("SeuratObject", quietly = TRUE)) {
    seurat <- SeuratObject::CreateSeuratObject(sparse, min.cells = 0, min.features = 0)
    seurat$cluster_tag <- unname(blood$clusters[colnames(seurat)])
    SeuratObject::LayerData(seurat, assay = "RNA", layer = "data") <- log1p(sparse)
    via_seurat <- annotate_asthma(seurat, "human_whole_blood", clusters = "cluster_tag")
    stopifnot(identical(blood_fit$clusters, via_seurat$clusters),
              identical(blood_fit$cells, via_seurat$cells))
    SeuratObject::Idents(seurat) <- "cluster_tag"
    stopifnot(identical(
        blood_fit$clusters, annotate_asthma(seurat, "human_whole_blood")$clusters
    ))

    seurat[["RNA"]] <- split(seurat[["RNA"]], f = seurat$cluster_tag)
    expect_error(annotate_asthma(seurat, "human_whole_blood"), "'data' is split")
    layer_fit <- annotate_asthma(seurat, "human_whole_blood", layer = "data.eos",
                                 clusters = "cluster_tag")
    stopifnot(nrow(layer_fit$clusters) == 1L, assigned_id(layer_fit, "eos") == "HWB-08")
    joined <- SeuratObject::JoinLayers(seurat, assay = "RNA")
    joined_fit <- annotate_asthma(joined, "human_whole_blood",
                                  clusters = "cluster_tag")
    stopifnot(identical(blood_fit$cells, joined_fit$cells))
}

if (requireNamespace("SingleCellExperiment", quietly = TRUE) &&
    requireNamespace("SummarizedExperiment", quietly = TRUE)) {
    sce <- SingleCellExperiment::SingleCellExperiment(assays = list(logcounts = log1p(sparse)))
    SummarizedExperiment::colData(sce)$cluster_tag <- unname(blood$clusters)
    via_sce <- annotate_asthma(sce, "human_whole_blood", clusters = "cluster_tag")
    stopifnot(identical(blood_fit$clusters, via_sce$clusters),
              identical(blood_fit$cells, via_sce$cells))
    SingleCellExperiment::colLabels(sce) <- unname(blood$clusters)
    stopifnot(identical(
        blood_fit$clusters, annotate_asthma(sce, "human_whole_blood")$clusters
    ))
}
