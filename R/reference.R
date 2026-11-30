reference_spec <- function(reference) {
    supported <- c("human_whole_blood", "mouse_lung")
    if (!is.character(reference) || length(reference) != 1L ||
        is.na(reference) || !reference %in% supported) {
        stop("'reference' must be 'human_whole_blood' or 'mouse_lung'.",
             call. = FALSE)
    }

    if (reference == "human_whole_blood") {
        return(list(
            file = "human_pediatric_wholeblood_markers.json",
            sha256 = "41eb5d60dc1be7645a768b3cc8da224226547f079798ce7ea695d7bdd436f8ae",
            grouping = "lineage_L1",
            abundance = "expected_abundance",
            legacy = c(C15orf48 = "COXFA4L3", WARS = "WARS1", IL1RL1 = "IL33R")
        ))
    }
    list(
        file = "mouse_asthma_lung_balf_markers.json",
        sha256 = "6670c3b2e112623fc0076d46b0dbb8779e8742a46a1698a9daea9dc7a5d588c2",
        grouping = "compartment",
        abundance = "lung_expected",
        legacy = c(Car2 = "Ca2", Car4 = "Ca4", Ccdc153 = "Drc12",
                   Ndufa4l2 = "Coxfa4l2")
    )
}

anchor_panels <- function(ids, negative) {
    panels <- list(
        list(ids = sprintf("HWB-%02d", 4:7),
             genes = c("CSF3R", "FCGR3B", "CEACAM8", "CXCR2", "LTF", "MMP8",
                       "S100A12", "CD177", "OLFM4", "LCN2")),
        list(ids = c("HWB-08", "HWB-09"),
             genes = c("PRG2", "EPX", "SIGLEC8", "ALOX15", "SYNE1")),
        list(ids = "HWB-10", genes = c("CLC", "SYNE1", "CCR3", "EPX", "PRG2")),
        list(ids = c("HWB-13", "HWB-14", "HWB-15"),
             genes = c("CD14", "FCN1", "CCR2", "LYZ", "VCAN", "LST1", "CSF1R")),
        list(ids = "HWB-41", genes = c("CD3D", "CD3E", "CD3G", "TRAC")),
        list(ids = c("MLB-01", "MLB-02", "MLB-03"),
             genes = c("Itgax", "Marco", "Pparg")),
        list(ids = c("MLB-09", "MLB-10"),
             genes = c("Ccr3", "Epx", "Prg2", "Il5ra")),
        list(ids = c("MLB-13", "MLB-14"),
             genes = c("Ly6g", "Csf3r", "Retnlg", "Ngp", "Ltf", "Clec4d", "Camp")),
        list(ids = "MLB-28", genes = c("Cd3d", "Cd3e", "Cd4")),
        list(ids = "MLB-33", genes = c("Ncr1", "Klrd1", "Eomes")),
        list(ids = c("MLB-40", "MLB-41"),
             genes = c("Epcam", "Krt8", "Krt19", "Cldn4", "Sftpc", "Scgb1a1", "Krt5")),
        list(ids = "MLB-57",
             genes = c("Pecam1", "Cdh5", "Cldn5", "Kdr", "Vwf", "Gpihbp1"))
    )
    result <- rep(list(character()), length(ids))
    for (panel in panels) {
        rows <- which(ids %in% panel$ids)
        result[rows] <- lapply(rows, function(row) setdiff(panel$genes, negative[[row]]))
    }
    result
}

review_reasons <- function(ids) {
    reasons <- c(
        "HWB-05" = "Neut4-like evidence is from pediatric nasal lavage.",
        "HWB-10" = "Eos3-like evidence is from pediatric nasal lavage; inspect mixed lineage and doublets.",
        "HWB-36" = "Verify circulating CD4 cytotoxic identity separately from adult BAL evidence.",
        "HWB-46" = "Resolve T versus NK identity in this combined proliferation panel.",
        "HWB-59" = "Resolve plasmablast versus mature plasma cell before applying a Cell Ontology code.",
        "HWB-60" = "Resolve platelet versus megakaryocyte identity and check platelet RNA contamination.",
        "HWB-61" = "Review platelet identity and possible platelet RNA contamination.",
        "HWB-62" = "Check ambient globin and distinguish erythrocyte, reticulocyte, and erythroblast.",
        "MLB-05" = "Verify tissue and model time point before interpreting a resolving macrophage state.",
        "MLB-36" = "Resolve B versus plasma cell before applying a Cell Ontology code.",
        "MLB-37" = "Resolve parent immune identity in this combined proliferation panel.",
        "MLB-69" = "Review residual platelets and possible platelet RNA contamination.",
        "MLB-70" = "Review residual erythrocytes and possible ambient globin."
    )
    cross_species <- c("MLB-45", "MLB-46", "MLB-50", "MLB-55", "MLB-67", "MLB-68")
    reasons[cross_species] <- "Source evidence is from human lung or airway; verify in mouse lung."
    unname(reasons[ids])
}

asthma_reference <- function(reference) {
    spec <- reference_spec(reference)
    path <- system.file("extdata", spec$file, package = "AsthmaCellAtlas",
                        mustWork = TRUE)
    records <- jsonlite::fromJSON(path, simplifyVector = FALSE)

    text_column <- function(field) {
        vapply(records, function(record) record[[field]], "", USE.NAMES = FALSE)
    }
    gene_column <- function(field) {
        lapply(unname(records), function(record) as.character(unlist(record[[field]])))
    }
    ids <- text_column("id")
    result <- data.frame(
        reference_id = ids,
        label = names(records),
        label_zh = text_column("name_cn"),
        lineage = text_column(spec$grouping),
        cell_ontology_id = sub("^CL_", "CL:", text_column("cell_ontology_id")),
        expected_abundance = text_column(spec$abundance),
        evidence_grade = text_column("evidence_level"),
        literature_evidence = text_column("literature_evidence"),
        database_evidence = text_column("cm3_evidence"),
        annotation_notes = text_column("annotation_notes"),
        review_reason = review_reasons(ids),
        stringsAsFactors = FALSE
    )
    result$positive <- I(gene_column("positive_markers"))
    result$auxiliary <- I(gene_column("auxiliary_markers"))
    result$negative <- I(gene_column("negative_markers"))
    result$anchors <- I(anchor_panels(ids, result$negative))
    attr(result, "reference") <- reference
    attr(result, "reference_version") <- "1.0.4"
    attr(result, "source_file") <- spec$file
    attr(result, "source_sha256") <- spec$sha256
    result
}
