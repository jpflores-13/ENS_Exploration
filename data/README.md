# data/

Not tracked by git except this file and `raw/` (see `.gitignore` in this
directory and `raw/.gitignore`) - everything here is either an external
source file or reproducible from a script.

## `invivoENS.rds`

The core dataset for this repo. A `Seurat` object: **mouse** enteric nervous
system scRNA-seq, 4,986 cells, merging three studies (`study`/`dataset`
metadata columns: Scavuzzo duodenum, Drokhlyansky/Regev ileum+colon, Letai
colon). Two assays (`RNA` raw, `SCT` normalized), reductions `pca`->
`harmony`->`umap` (harmony integrates across the three studies; only the
first 17 of its 50 dims are actually used downstream - see
`Command(obj, "RunUMAP.SCT.harmony")`). Cell-type annotations live in several
metadata columns at different resolutions - coarse `new_ENStype`
(Glia/Neurons), mid `new_celltype` (18 groups: Glia1-7, Neuron1-11), fine
`Idents()`/`labels` (22 subtypes, includes the `hub` population). See
[[scavuzzo-letai-2023-hub-cells]] (JP's memory) for the source paper - v2 of
that paper added Visium HD validation of the hub-cell population that this
object's `EGChub_Score1` metadata column and `hub` label derive from.

Not obtained via a script in this repo - provided directly, provenance
predates this repo.

## `xenium_adult_ENS_subtype_transfer.rds`

Output of the Xenium overlay workstream, NOT raw data - produced by
`scripts/processing/transferENSsubtypesToXenium.R`, which runs Seurat label
transfer (`FindTransferAnchors`/`TransferData`) from `invivoENS.rds` onto
the 455 ENS cells in Johnson et al.'s adult Xenium sample (see below). See
`scripts/README.md` for the pipeline and `tables/README.md` /
`plots/README.md` for what it produced downstream.

## `raw/johnson2026_zenodo/`

External data, not produced here - Xenium spatial + scRNA-seq R objects from
Johnson et al. 2026 (*Nat Cell Biol*, "Mapping mesenchymal diversity in the
human small intestine and organoids"), pulled from their Zenodo deposit for
the Xenium overlay workstream. Human, mostly fetal timepoints (54-142 DPC)
plus one 44yo adult duodenum sample; Johnson et al.'s own ENS annotation in
this data is coarse (neuron/glia/ICC/ICC-low only) - that's the gap
`transferENSsubtypesToXenium.R` fills in with `invivoENS.rds`'s finer
subtypes. ~14.5GB uncompressed; kept on disk but gitignored (`raw/.gitignore`
excludes everything except itself). Only the adult Xenium object
(`Xenium_Robjects/Figure6A_Adult_Xenium_object.rds`) has been used so far;
the fetal timepoints are downloaded but not yet analyzed - a natural next
step if the adult feasibility demo gets a green light to extend (see
`scripts/README.md`).
