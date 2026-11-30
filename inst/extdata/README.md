# Bundled reference

These JSON files contain the curated marker and evidence tables derived from
the 2026-11-30 SSS reference v1.0.4.

| Bundled file | Entries | SHA-256 |
| --- | --- | --- |
| human_pediatric_wholeblood_markers.json | 64 | 41eb5d60dc1be7645a768b3cc8da224226547f079798ce7ea695d7bdd436f8ae |
| mouse_asthma_lung_balf_markers.json | 70 | 6670c3b2e112623fc0076d46b0dbb8779e8742a46a1698a9daea9dc7a5d588c2 |

The human publication copy generalizes cohort-specific phrasing in the notes
for HWB-05, HWB-10, HWB-25, and HWB-53. Its source export SHA-256 is
`70a3b303702fbb7cde81499e50e31bd2c7c15be072472435f7f247c7daa041ad`.
All IDs, marker panels, ontologies, evidence grades, and source citations
derive from the reference export.

The mouse catalog preserves its original lung and BALF source notes. The R
package exposes the mouse whole-lung workflow and uses the lung abundance field
for context. Package-specific priority rules and cell-level co-detection
requirements are defined in the R code. Reference IDs identify source entries
across package versions.
