# scripts/

R scripts for the Xenium spatial overlay workstream (see top-level README).
The `bmfm/` foundation-model pilot has its own separate `bmfm/scripts/` -
not listed here.

Convention (inherited from `project-template`): `processing/` takes raw/
external data and produces a `data/` object; `analysis/` takes a `data/`
object and produces `plots/`/`tables/`; `utils/` holds shared functions.
Nothing here is wired into the `Makefile` - each script runs standalone,
e.g. `Rscript scripts/processing/transferENSsubtypesToXenium.R` from the
repo root (all paths inside are relative to repo root).

## `processing/`

- **`transferENSsubtypesToXenium.R`** - The core pipeline. Restricts
  `data/invivoENS.rds` (mouse) to genes with a human ortholog present in
  Johnson et al.'s adult Xenium panel (naive uppercase symbol match), then
  runs Seurat `FindTransferAnchors`/`TransferData` to transfer the 18
  `new_celltype` labels onto the adult Xenium sample's 455 ENS cells.
  Required workarounds for a Seurat v5 `TransferData` bug - see inline
  comments. Produces `data/xenium_adult_ENS_subtype_transfer.rds` and the
  three `tables/xenium_adult_ENS_subtype_transfer*.csv` files.
- `makeGreeting.R` - unused template placeholder, see top-level README.

## `analysis/`

- **`assessXeniumPanelFeasibility.R`** - Run this *before* the transfer
  pipeline. Checks how many of Johnson et al.'s 292 Xenium panel genes have
  a mouse ortholog in `invivoENS.rds`, and whether each of the 18
  `new_celltype` subtypes has a significant marker gene within that shared
  set - i.e. whether label transfer is even worth attempting given the
  panel's limited gene coverage. Produces
  `tables/xenium_panel_top_markers_per_ENS_subtype.csv`.
- **`plotXeniumENSsubtypeOverlay.R`** - Visualizes
  `data/xenium_adult_ENS_subtype_transfer.rds`: subtype composition bar
  chart, spatial overlay on the Xenium tissue coordinates, and a
  concordance heatmap against Johnson et al.'s own (coarser) ENS
  annotation. Produces the three `plots/xenium_adult_ENS_subtype_*.png`
  files.
- **`plotInvivoENSumap.R`** - Standalone: publication-style UMAP of
  `invivoENS.rds` on its own (not the Xenium data), colored + directly
  labeled by `new_celltype`. This is the script the `bmfm/` pilot's own
  UMAP styling (`bmfm/scripts/plotPublicationStyleUmap.R`) was modeled
  after - both use the same "no gridlines, small arrow axis, on-cluster
  text" convention. Produces `plots/invivoENS_annotated_umap.png`.
- `example.R` - unused template placeholder, see top-level README.

## `utils/`

- `sayHello.R` - unused template placeholder, see top-level README.

## Suggested run order (from scratch)

1. `assessXeniumPanelFeasibility.R` - confirm the overlay is worth doing
2. `transferENSsubtypesToXenium.R` - run the actual label transfer
3. `plotXeniumENSsubtypeOverlay.R` - visualize the result
4. `plotInvivoENSumap.R` - independent, can run any time
