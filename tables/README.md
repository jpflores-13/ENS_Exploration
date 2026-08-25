# tables/

All from the Xenium overlay workstream; produced by scripts in
`../scripts/` (see `../scripts/README.md`).

| File | Produced by | What it contains |
|---|---|---|
| `xenium_panel_top_markers_per_ENS_subtype.csv` | `analysis/assessXeniumPanelFeasibility.R` | Top marker genes per `invivoENS.rds` subtype, restricted to genes present in Johnson et al.'s 292-gene Xenium panel - the feasibility check run before attempting label transfer. |
| `xenium_adult_ENS_subtype_transfer_counts.csv` | `processing/transferENSsubtypesToXenium.R` | Cell counts per transferred subtype among the adult Xenium sample's 455 ENS cells. |
| `xenium_adult_ENS_subtype_transfer_scores.csv` | `processing/transferENSsubtypesToXenium.R` | Median Seurat prediction confidence score per transferred subtype. |
| `xenium_adult_ENS_subtype_transfer_vs_johnson_annotation.csv` | `processing/transferENSsubtypesToXenium.R` | Cross-tab of our transferred subtypes against Johnson et al.'s own coarser ENS annotation of the same cells - the basis for `plots/xenium_adult_ENS_subtype_concordance_heatmap.png`. |
