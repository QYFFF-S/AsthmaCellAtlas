\name{annotate_asthma}
\alias{annotate_asthma}
\title{Rank Asthma Marker Panels for Single-Cell Clusters}
\usage{
annotate_asthma(x, reference, clusters = NULL, assay = NULL,
  layer = NULL, gene_symbols = NULL, min_cells = 5L,
  min_detection = 0.15, min_coverage = 0.5, min_score = 0.12,
  min_margin = 0.05)
}
\arguments{
  \item{x}{A numeric dense or Matrix gene-by-cell RNA expression matrix
  with unique gene and cell names, or a Seurat or SingleCellExperiment
  object yielding such a matrix. Use observed non-negative counts or
  zero-preserving normalized values.}
  \item{reference}{\code{"human_whole_blood"} for lysed pediatric whole blood
  or \code{"mouse_lung"} for mouse lung tissue.}
  \item{clusters}{One cluster label per expression column. Named vectors
  are aligned by cell name. For a Seurat or SingleCellExperiment object,
  a single string selects a metadata column. The default uses Seurat
  identities or SingleCellExperiment column labels, respectively.}
  \item{assay}{Assay name. Defaults to \code{"RNA"} for Seurat and
  \code{"logcounts"} for SingleCellExperiment.}
  \item{layer}{Exact Seurat layer name. Defaults to \code{"data"}. Join
  split layers for a combined analysis or select an explicit layer for
  a subset of cells.}
  \item{gene_symbols}{Optional named character vector mapping input feature
  IDs to approved symbols from the matching species and GTF. Names are the
  input feature IDs. Unmapped rows keep their input symbols.}
  \item{min_cells}{Minimum number of cells for a cluster to receive a label,
  at least two.}
  \item{min_detection}{Minimum fraction of cells with a nonzero value for a
  gene to count as detected. Also the minimum fraction of cells that must
  simultaneously detect the requisite core and anchor genes.}
  \item{min_coverage}{Minimum fraction of the reference core panel measured
  in the input. The same minimum applies to the exclusion panel before a
  subtype can be suggested.}
  \item{min_score}{Minimum marker score for a subtype to be considered.}
  \item{min_margin}{Maximum score gap treated as a close match between
  eligible candidates.}
}
\details{
  A gene is detected in a cell when its value is greater than zero. Each
  panel score averages these fractions across the full panel, with values
  below \code{min_detection} and unavailable genes contributing zero.
  Ranking uses 0.75 times the core panel score plus 0.25 times the auxiliary
  score minus 0.50 times the exclusion score. The score is a heuristic
  ranking statistic. It has no probability calibration.

  To suggest a subtype, at least two core genes must be detected together
  in at least two cells and the specified fraction of cells. Where a
  reference entry has anchors, those cells must also detect at least two
  anchor genes. A strong exclusion signal is a negative marker detected in
  at least the greater of 0.25 and \code{min_detection} of the cells.
  Candidate ranks place entries passing the initial positive-panel thresholds
  first, followed by the remaining entries, each ordered by score.

  A close score across lineages leaves the cluster unassigned. A close
  subtype score within one lineage can retain the broader label.
  Instances of incomplete exclusion evidence, conflicting markers, and
  predefined scope or QC notes are returned for review. All cell-level
  labels are inherited from clusters by cell identifier.
}
\value{
  A list with \code{clusters} (one row per cluster), \code{candidates}
  (one row per cluster and reference entry), \code{cells} (cluster labels
  mapped to input cells), \code{marker_detection} (measured reference gene
  by cluster detection fractions), \code{feature_map}, \code{unresolved_symbols},
  \code{input}, and \code{parameters}. A subtype label, reference ID, and
  Cell Ontology ID appear in the cluster output for status
  \code{"subtype_candidate"}. Other states retain a broader label where
  supported or return \code{"Unassigned"}.
}
\description{
  Compares cluster-level marker detection with a tissue-specific catalog
  and returns candidate labels with the genes and source evidence for review.
}
\seealso{\code{\link{asthma_reference}}}
\examples{
ref <- asthma_reference("mouse_lung")
at2 <- ref[ref$reference_id == "MLB-39", ]
genes <- unique(unlist(c(at2$positive, at2$auxiliary, at2$negative)))
expr <- matrix(0, nrow = length(genes), ncol = 8,
               dimnames = list(genes, paste0("cell", seq_len(8))))
expr[at2$positive[[1]], ] <- 1
fit <- annotate_asthma(expr, "mouse_lung", rep("cluster_0", ncol(expr)))
fit$clusters
}
