# plots/

All Xenium-overlay-workstream figures below; produced by the scripts in
`../scripts/analysis/` (see `../scripts/README.md`). The `bmfm/` pilot keeps
its own plots under `../bmfm/output/` instead of here.

| File | Produced by | What it shows |
|---|---|---|
| `invivoENS_annotated_umap.png` | `plotInvivoENSumap.R` | Standalone UMAP of `invivoENS.rds`, colored + directly labeled by `new_celltype` (18 ENS subtypes). |
| `xenium_adult_ENS_subtype_composition.png` | `plotXeniumENSsubtypeOverlay.R` | Bar chart: composition of the 18 transferred subtypes among the adult Xenium sample's 455 ENS cells. |
| `xenium_adult_ENS_subtype_spatial_overlay.png` | `plotXeniumENSsubtypeOverlay.R` | Transferred subtype labels plotted on the Xenium tissue's actual spatial coordinates. |
| `xenium_adult_ENS_subtype_concordance_heatmap.png` | `plotXeniumENSsubtypeOverlay.R` | Heatmap comparing our transferred subtypes against Johnson et al.'s own coarser (neuron/glia/ICC/ICC-low) annotation of the same cells. |
