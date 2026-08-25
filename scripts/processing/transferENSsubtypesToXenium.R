library(Seurat)
library(dplyr)

set.seed(42)

# ---- Reference: mouse invivoENS.rds, restricted to genes with a human ortholog
#      present in the Johnson et al. Xenium panel ----
ens <- readRDS("data/invivoENS.rds")
xenium_full <- readRDS("data/raw/johnson2026_zenodo/Xenium_Robjects/Figure6A_Adult_Xenium_object.rds")
xenium_full <- UpdateSeuratObject(xenium_full)
panel_genes <- rownames(xenium_full[["Xenium"]])

mouse_genes <- rownames(ens[["RNA"]])
ortholog_map <- setNames(mouse_genes, toupper(mouse_genes))
shared_human_genes <- intersect(names(ortholog_map), panel_genes)
shared_mouse_genes <- unname(ortholog_map[shared_human_genes])
cat("Shared ortholog genes used for transfer:", length(shared_human_genes), "\n")

ref_counts <- GetAssayData(ens, assay = "RNA", layer = "counts")[shared_mouse_genes, ]
rownames(ref_counts) <- shared_human_genes  # relabel to human symbols
reference <- CreateSeuratObject(counts = ref_counts, meta.data = ens@meta.data)
reference <- SCTransform(reference, verbose = FALSE)
reference <- RunPCA(reference, npcs = 30, verbose = FALSE)
reference <- UpdateSeuratObject(reference)  # normalizes Assay5 layer state; without
                                             # this, freshly-built (never saved/reloaded)
                                             # objects intermittently break TransferData's
                                             # internal cell-name bookkeeping downstream

# ---- Query: adult human Xenium ENS-annotated cells ----
# Index directly rather than Seurat::subset() to avoid touching the FOV/image
# slot (older Xenium object, unrelated to the counts we need here).
ens_cells <- colnames(xenium_full)[xenium_full$genpop_annotation == "ENS"]
query_counts <- GetAssayData(xenium_full, assay = "Xenium", layer = "counts")[shared_human_genes, ens_cells]
query <- CreateSeuratObject(counts = query_counts, meta.data = xenium_full@meta.data[ens_cells, ])
query <- SCTransform(query, verbose = FALSE)
query <- UpdateSeuratObject(query)

# ---- Label transfer ----
anchors <- FindTransferAnchors(
  reference = reference,
  query = query,
  normalization.method = "SCT",
  dims = 1:30,
  reduction = "pcaproject"
)

# Passing `query` explicitly avoids a Seurat v5 bug where TransferData's
# internal cell bookkeeping uses "_query"/"_reference"-suffixed names from the
# anchor set and fails to match them back against the real query object.
query <- TransferData(
  anchorset = anchors,
  refdata = reference$new_celltype,
  query = query,
  dims = 1:30
)

# ---- Reattach spatial coordinates and save ----
coords <- GetTissueCoordinates(xenium_full, image = "fov")
rownames(coords) <- coords$cell
query$x <- coords[colnames(query), "x"]
query$y <- coords[colnames(query), "y"]

dir.create("data", showWarnings = FALSE)
saveRDS(query, "data/xenium_adult_ENS_subtype_transfer.rds")

summary_tab <- query@meta.data %>%
  count(predicted.id, name = "n_cells") %>%
  mutate(pct = round(100 * n_cells / sum(n_cells), 1)) %>%
  arrange(desc(n_cells))

score_summary <- query@meta.data %>%
  group_by(predicted.id) %>%
  summarise(median_prediction_score = median(predicted.id.score), n = n(), .groups = "drop") %>%
  arrange(desc(n))

dir.create("tables", showWarnings = FALSE)
write.csv(summary_tab, "tables/xenium_adult_ENS_subtype_transfer_counts.csv", row.names = FALSE)
write.csv(score_summary, "tables/xenium_adult_ENS_subtype_transfer_scores.csv", row.names = FALSE)

cat("\n=== Predicted subtype composition of Xenium adult ENS cells ===\n")
print(as.data.frame(summary_tab))
cat("\n=== Median prediction confidence per subtype ===\n")
print(as.data.frame(score_summary))

cat("\n=== Sanity check: our predicted subtype vs Johnson et al.'s own coarse ENS annotation ===\n")
crosstab <- table(
  our_predicted_subtype = query$predicted.id,
  johnson_annotation_lvl2 = query$annotation_lvl2
)
print(crosstab)
write.csv(as.data.frame(crosstab), "tables/xenium_adult_ENS_subtype_transfer_vs_johnson_annotation.csv", row.names = FALSE)
