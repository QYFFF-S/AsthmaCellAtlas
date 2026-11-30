\name{asthma_reference}
\alias{asthma_reference}
\title{Inspect a Tissue-Specific Asthma Marker Reference}
\usage{
asthma_reference(reference)
}
\arguments{
  \item{reference}{\code{"human_whole_blood"} for red-cell-lysed pediatric
  whole blood or \code{"mouse_lung"} for mouse lung tissue.}
}
\value{
  A data frame with one row per reference entry. It includes the atlas ID,
  labels, lineage, Cell Ontology code, expected abundance, evidence grade,
  literature and database evidence, source notes, and any required review
  reason. The \code{positive}, \code{auxiliary}, \code{negative}, and
  \code{anchors} list columns contain uncollapsed gene symbols.

  Attributes record the reference version and source file name and checksum.
  Cell Ontology codes reproduce the source's scope. See \code{annotation_notes}
  for the codes of the individual populations in a combined entry.
}
\description{
  Loads the bundled marker catalog derived from reference v1.0.4. The
  expected-abundance text and evidence grades are available for review.
  Annotation scores use marker detection and the stated decision rules.
}
\seealso{\code{\link{annotate_asthma}}}
\examples{
ref <- asthma_reference("human_whole_blood")
cols <- c("reference_id", "label", "literature_evidence")
ref[ref$reference_id == "HWB-08", cols]
}
