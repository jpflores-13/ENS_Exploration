#!/usr/bin/env Rscript
# Quantitatively compares the BMFM-RNA zero-shot embedding against the lab's
# existing SCTransform->PCA->Harmony pipeline, on the SAME cells, using the
# SAME clustering algorithm (k-means, matched k) so neither embedding gets an
# algorithm-choice advantage. Two axes:
#   1. How well does each embedding's clustering recover known ENS subtypes
#      (new_ENStype: Glia/Neurons; new_celltype: Glia1-7/Neuron1-11; fine
#      subtypes from Idents)?
#   2. How well-separated are `hub` cells specifically, via silhouette width
#      of the hub/non-hub binary partition, in each embedding's own distance
#      geometry?
# Also produces matched-parameter UMAPs of both embeddings for visual
# comparison.

suppressPackageStartupMessages({
  library(aricode)   # ARI, NMI
  library(cluster)   # silhouette
  library(uwot)
  library(ggplot2)
  library(patchwork)
})

repo_root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), ".."))
full_export_dir <- file.path(repo_root, "data", "full_export")
bmfm_dir <- file.path(repo_root, "output", "full_run1")
out_dir <- bmfm_dir

metadata <- read.csv(file.path(full_export_dir, "metadata.csv"), row.names = "cell_id")
harmony <- read.csv(file.path(full_export_dir, "harmony_embedding.csv"), row.names = 1)
idents <- read.csv(file.path(full_export_dir, "idents.csv"), row.names = "cell_id")
bmfm <- read.csv(file.path(bmfm_dir, "embeddings.csv"), header = FALSE, row.names = 1)

cat("metadata:", nrow(metadata), "cells\n")
cat("harmony embedding:", nrow(harmony), "x", ncol(harmony), "\n")
cat("bmfm embedding:", nrow(bmfm), "x", ncol(bmfm), "\n")

common_cells <- Reduce(intersect, list(rownames(metadata), rownames(harmony), rownames(idents), rownames(bmfm)))
cat("cells common to all four inputs:", length(common_cells), "\n")
stopifnot(length(common_cells) > 0)

metadata <- metadata[common_cells, , drop = FALSE]
harmony <- as.matrix(harmony[common_cells, , drop = FALSE])
idents <- idents[common_cells, , drop = FALSE]
bmfm <- as.matrix(bmfm[common_cells, , drop = FALSE])

# The current pipeline only ever CLUSTERED/UMAP'd on the first 17 of the 50
# stored harmony dims (Command(obj, "RunUMAP.SCT.harmony")/"FindNeighbors...":
# dims = 1:17, i.e. min.pc). Using all 50 here would compare BMFM against a
# harmony representation the lab's own pipeline never actually used downstream.
harmony <- harmony[, 1:17, drop = FALSE]

metadata$fine_subtype <- idents$fine_subtype
metadata$is_hub <- metadata$celltype == "hub"

harmony_z <- scale(harmony)
bmfm_z <- scale(bmfm)

kmeans_ari_nmi <- function(mat, labels, k, seed = 42) {
  set.seed(seed)
  km <- kmeans(mat, centers = k, nstart = 25, iter.max = 100)
  labels_int <- as.integer(factor(labels))
  data.frame(
    ARI = ARI(km$cluster, labels_int),
    NMI = NMI(km$cluster, labels_int)
  )
}

label_sets <- list(
  new_ENStype = metadata$new_ENStype,
  new_celltype = metadata$new_celltype,
  fine_subtype = metadata$fine_subtype
)

results <- do.call(rbind, lapply(names(label_sets), function(label_name) {
  labels <- label_sets[[label_name]]
  k <- length(unique(labels))
  harmony_res <- kmeans_ari_nmi(harmony_z, labels, k)
  bmfm_res <- kmeans_ari_nmi(bmfm_z, labels, k)
  rbind(
    data.frame(label = label_name, k = k, embedding = "harmony (current pipeline)", harmony_res),
    data.frame(label = label_name, k = k, embedding = "BMFM-RNA (zero-shot)", bmfm_res)
  )
}))

cat("\n=== Clustering recovery of known annotations (k-means, matched k) ===\n")
print(results, row.names = FALSE)

# Hub-cell separation: silhouette width of the hub/non-hub binary partition,
# in each embedding's own scaled Euclidean geometry.
hub_silhouette <- function(mat, is_hub) {
  d <- dist(mat)
  sil <- silhouette(as.integer(is_hub) + 1L, d)
  mean(sil[is_hub, "sil_width"])
}

hub_results <- data.frame(
  embedding = c("harmony (current pipeline)", "BMFM-RNA (zero-shot)"),
  mean_hub_silhouette = c(
    hub_silhouette(harmony_z, metadata$is_hub),
    hub_silhouette(bmfm_z, metadata$is_hub)
  ),
  n_hub_cells = sum(metadata$is_hub)
)

cat("\n=== Hub-cell separation (mean silhouette width of hub cells vs rest) ===\n")
cat("(higher = hub cells sit more distinctly apart from everything else)\n")
print(hub_results, row.names = FALSE)

write.csv(results, file.path(out_dir, "clustering_recovery_metrics.csv"), row.names = FALSE)
write.csv(hub_results, file.path(out_dir, "hub_silhouette_metrics.csv"), row.names = FALSE)
cat("\nWrote clustering_recovery_metrics.csv and hub_silhouette_metrics.csv to", out_dir, "\n")

# Matched-parameter UMAPs for visual comparison
set.seed(42)
um_bmfm <- umap(bmfm, n_neighbors = 15, min_dist = 0.3, metric = "cosine")
set.seed(42)
um_harmony <- umap(harmony, n_neighbors = 15, min_dist = 0.3, metric = "cosine")

plot_df <- function(um) {
  data.frame(
    umap_1 = um[, 1], umap_2 = um[, 2],
    new_celltype = metadata$new_celltype,
    is_hub = metadata$is_hub
  )
}

make_plot <- function(um, title) {
  ggplot(plot_df(um), aes(umap_1, umap_2, color = new_celltype, shape = is_hub, size = is_hub)) +
    geom_point(alpha = 0.7) +
    scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 17)) +
    scale_size_manual(values = c(`FALSE` = 0.8, `TRUE` = 2)) +
    theme_minimal() +
    labs(title = title, color = "new_celltype", shape = "hub cell", size = "hub cell") +
    theme(legend.position = "none")
}

p_bmfm <- make_plot(um_bmfm, "BMFM-RNA (zero-shot)")
p_harmony <- make_plot(um_harmony, "Harmony (current pipeline)")

combined <- (p_harmony + (p_bmfm + theme(legend.position = "right", legend.key.size = unit(0.3, "cm")))) +
  plot_annotation(
    title = "Full dataset (n=4986): current pipeline vs. zero-shot BMFM-RNA",
    subtitle = "Triangles = hub cells. Same UMAP params (cosine, n_neighbors=15, min_dist=0.3) for both."
  )

out_plot <- file.path(out_dir, "full_embedding_comparison_umap.png")
ggsave(out_plot, combined, width = 14, height = 6, dpi = 150)
cat("Wrote", out_plot, "\n")
