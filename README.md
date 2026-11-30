# AsthmaCellAtlas

[简体中文](inst/guide/README.zh-CN.md)

AsthmaCellAtlas ranks marker-based cell-type candidates for scRNA-seq clusters
from red-cell-lysed pediatric whole blood and mouse lung tissue. It bundles
64 human whole-blood and 70 mouse lung reference entries derived from the
v1.0.4 atlas, with marker sets, Cell Ontology IDs, literature citations and
assay context. The reference includes English and Chinese labels.
[Reference provenance](inst/extdata/README.md)

## Install and run

Install the source archive with R 4.1 or later and the `Matrix` and `jsonlite`
packages. Run these commands from the directory containing the archive.

```r
# Install any missing dependencies first.
# install.packages(c("Matrix", "jsonlite"))
install.packages("AsthmaCellAtlas_0.1.2.tar.gz", repos = NULL, type = "source")
library(AsthmaCellAtlas)
demo("asthma-atlas", package = "AsthmaCellAtlas", ask = FALSE)
```

The demo runs offline with synthetic human and mouse RNA matrices. It shows
subtype candidates and the review outcome for an Eos3-like signature.

```r
# Seurat 5 with RNA expression and a cluster metadata column.
human <- annotate_asthma(seurat_obj, "human_whole_blood",
                         clusters = "seurat_clusters")
human$clusters

# Use a gene-by-cell numeric or sparse RNA matrix with a vector of cluster IDs.
mouse <- annotate_asthma(mouse_matrix, "mouse_lung", clusters = mouse_clusters)
head(mouse$candidates)

# Look up the marker sets and source evidence for a reference entry.
ref <- asthma_reference("mouse_lung")
ref[ref$reference_id == "MLB-09", ]
```

The Seurat adapter defaults to `RNA/data` and the SingleCellExperiment adapter
defaults to `logcounts`. A named cluster vector is aligned by cell identifier.
Row names should use species-specific gene symbols. For feature IDs, supply
an explicit symbol map from the corresponding genome annotation.

## Read the results

- `clusters` gives the cluster label, leading candidate, review status, and
  reason. A subtype candidate includes its reference ID and Cell Ontology ID.
- `candidates` gives the ranked panels, detected genes, coverage, same-cell
  support, exclusion signals, and literature evidence for each cluster.
- `cells` maps cluster results by barcode. `marker_detection` contains the
  observed fraction of cells detecting each measured marker.
- `feature_map` and `parameters` record feature mapping, thresholds, package
  version and the bundled reference checksum.

The score combines core, auxiliary and exclusion marker detection. Subtype
candidates require support from markers detected in the same cells. Close
matches can retain a lineage label or remain unassigned. Source-specific
rules flag candidates for review when the reference studies used a different
tissue or species.

## Validation and citation

The package checks include synthetic marker discordance, low marker coverage,
the mouse `Siglecf` overlap, and tissue-specific candidate review. Performance
in independent pediatric whole-blood and asthma-model mouse lung datasets
remains to be established. The atlas scope is red-cell-lysed whole blood
and mouse lung tissue. Candidate states from nasal lavage, BALF and human
lung carry their source context.

Cite the exact tagged release and its version-specific DOI after archival. [Citation metadata](CITATION.cff)

The code is available under the MIT license. The project-curated catalogs carry CC BY 4.0 terms. [Catalog license](inst/extdata/LICENSE.md)
