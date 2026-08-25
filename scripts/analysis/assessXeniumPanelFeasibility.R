library(Seurat)
library(dplyr)

ens <- readRDS("data/invivoENS.rds")
xenium_genes <- rownames(readRDS("data/raw/johnson2026_zenodo/Xenium_Robjects/Figure6A_Adult_Xenium_object.rds")[["Xenium"]])

# invivoENS.rds is mouse; Johnson et al. Xenium panel is human. Map via naive
# uppercase 1:1 ortholog matching (holds for the large majority of genes).
mouse_genes <- rownames(ens)
ortholog_map <- setNames(mouse_genes, toupper(mouse_genes))
shared_genes <- ortholog_map[intersect(names(ortholog_map), xenium_genes)]
cat("Xenium panel genes:", length(xenium_genes), "\n")
cat("Shared with invivoENS.rds (via mouse->human ortholog symbol match):", length(shared_genes), "\n\n")

DefaultAssay(ens) <- "RNA"
ens <- NormalizeData(ens, verbose = FALSE)
Idents(ens) <- "new_celltype"

markers_panel_only <- FindAllMarkers(
  ens,
  features = shared_genes,
  only.pos = TRUE,
  logfc.threshold = 0.5,
  min.pct = 0.1,
  verbose = FALSE
)

top_markers <- markers_panel_only %>%
  filter(p_val_adj < 0.05) %>%
  group_by(cluster) %>%
  slice_max(order_by = avg_log2FC, n = 5)

write.csv(top_markers, "tables/xenium_panel_top_markers_per_ENS_subtype.csv", row.names = FALSE)

n_sig_clusters <- length(unique(top_markers$cluster))
cat("Subtypes (of", length(unique(ens$new_celltype)), ") with >=1 significant panel-gene marker:", n_sig_clusters, "\n\n")

cat("=== Panel genes present in invivoENS.rds ===\n")
print(sort(shared_genes))

cat("\n=== Top panel-gene markers per subtype ===\n")
print(as.data.frame(top_markers[, c("cluster", "gene", "avg_log2FC", "p_val_adj", "pct.1", "pct.2")]))
