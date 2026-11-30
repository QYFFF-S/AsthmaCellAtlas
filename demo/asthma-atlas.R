library(AsthmaCellAtlas)

show_demo <- function(reference, programs) {
    catalog <- asthma_reference(reference)
    genes <- unique(unlist(c(catalog$positive, catalog$auxiliary,
                             catalog$negative, catalog$anchors), use.names = FALSE))
    groups <- rep(names(programs), each = 8L)
    cell_ids <- paste0("cell_", seq_along(groups))
    counts <- matrix(0, nrow = length(genes), ncol = length(groups),
                     dimnames = list(genes, cell_ids))

    for (group in names(programs)) {
        row <- match(programs[[group]], catalog$reference_id)
        support <- c(catalog$positive[[row]], catalog$auxiliary[[row]],
                     catalog$anchors[[row]])
        counts[unique(support), groups == group] <- 1
    }

    fit <- annotate_asthma(counts, reference, clusters = groups)
    columns <- c("cluster", "status", "reference_id", "best_candidate_id", "reason")
    print(fit$clusters[, columns], row.names = FALSE)
    invisible(fit)
}

cat("\nSynthetic pediatric whole blood\n")
human_demo <- show_demo("human_whole_blood", c(
    eosinophil = "HWB-08", naive_b = "HWB-54", eos3_like = "HWB-10"
))

cat("\nSynthetic mouse lung\n")
mouse_demo <- show_demo("mouse_lung", c(
    alveolar_macrophage = "MLB-01", eosinophil = "MLB-09", nk = "MLB-33"
))
