#!/usr/bin/env Rscript
# Recreates the harmony-vs-BMFM UMAP comparison in the visual style of
# Figure 1G/H (JP-supplied reference: `in vivo ENS atlas` / `EGC primary
# culture` panels) - no gridlines/axis box/tick labels, a small L-shaped
# arrow axis in the bottom-left labeled UMAP1/UMAP2, and cluster identity
# shown either as text directly on the plot (when clusters are spatially
# distinct, as in the reference's panel G) or as a legend (when categories
# overlap/blend across one continuous manifold, as in the reference's panel
# H). Both panels use the SAME color mapping for new_celltype, so colors
# are directly comparable between the two embeddings - only the labeling
# style differs, matching which panel actually has spatially separable
# clusters (harmony does; BMFM zero-shot mostly doesn't, per
# evaluateFullEmbeddingVsHarmony.R's ARI/NMI results).
#
# Harmony here is OUR recompute (n_neighbors=15, matched to the BMFM panel
# for a fair visual comparison) of the harmony embedding already stored in
# invivoENS.rds, not the object's own stored UMAP coordinates (those use
# n_neighbors=30) - the two are nearly identical in structure (see
# NOTES.md), which is the point: it confirms this recompute is a faithful
# stand-in for the real published pipeline result.

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(uwot)
  library(scales)
})

repo_root <- normalizePath(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE))), ".."))
full_export_dir <- file.path(repo_root, "data", "full_export")
bmfm_dir <- file.path(repo_root, "output", "full_run1")
out_path <- file.path(bmfm_dir, "full_embedding_publication_style_umap.png")

metadata <- read.csv(file.path(full_export_dir, "metadata.csv"), row.names = "cell_id")
harmony <- as.matrix(read.csv(file.path(full_export_dir, "harmony_embedding.csv"), row.names = 1))
bmfm <- as.matrix(read.csv(file.path(bmfm_dir, "embeddings.csv"), header = FALSE, row.names = 1))

common_cells <- Reduce(intersect, list(rownames(metadata), rownames(harmony), rownames(bmfm)))
metadata <- metadata[common_cells, , drop = FALSE]
harmony <- harmony[common_cells, 1:17, drop = FALSE]  # same 17 dims the lab's own pipeline uses
bmfm <- bmfm[common_cells, , drop = FALSE]
metadata$is_hub <- metadata$celltype == "hub"

set.seed(42)
um_harmony <- umap(harmony, n_neighbors = 15, min_dist = 0.3, metric = "cosine")
set.seed(42)
um_bmfm <- umap(bmfm, n_neighbors = 15, min_dist = 0.3, metric = "cosine")

# Shared color palette across both panels, keyed by new_celltype, so the
# same biological label is always the same color regardless of which
# embedding's UMAP it's plotted on.
celltype_levels <- sort(unique(metadata$new_celltype))
celltype_colors <- setNames(hue_pal()(length(celltype_levels)), celltype_levels)

make_df <- function(um) {
  data.frame(
    umap_1 = um[, 1], umap_2 = um[, 2],
    new_celltype = metadata$new_celltype,
    is_hub = metadata$is_hub
  )
}

# Publication-style theme: blank canvas, no axis lines/ticks/text/grid,
# plain left-aligned title (mirrors the reference figure's panel titles).
theme_umap_pub <- function() {
  theme_void(base_size = 13) +
    theme(
      plot.title = element_text(size = 17, hjust = 0, margin = margin(b = 6)),
      legend.title = element_blank(),
      legend.text = element_text(size = 10),
      legend.key.height = unit(0.4, "cm"),
      plot.margin = margin(12, 16, 22, 22)
    )
}

# Adds a small L-shaped arrow "axis" in the bottom-left corner, outside the
# data range, labeled UMAP1 (horizontal) / UMAP2 (vertical) - the minimal
# axis convention used in the reference figure instead of a full axis box.
add_umap_axis <- function(p, df, frac = 0.16) {
  xr <- range(df$umap_1); yr <- range(df$umap_2)
  x0 <- xr[1] - diff(xr) * 0.04
  y0 <- yr[1] - diff(yr) * 0.04
  xlen <- diff(xr) * frac
  ylen <- diff(yr) * frac
  p +
    annotate("segment", x = x0, xend = x0 + xlen, y = y0, yend = y0,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.5) +
    annotate("segment", x = x0, xend = x0, y = y0, yend = y0 + ylen,
             arrow = arrow(length = unit(0.15, "cm"), type = "closed"), linewidth = 0.5) +
    annotate("text", x = x0, y = y0 - diff(yr) * 0.05, label = "UMAP1",
             size = 3.3, hjust = 0, vjust = 1) +
    annotate("text", x = x0 - diff(xr) * 0.025, y = y0, label = "UMAP2",
             size = 3.3, angle = 90, hjust = 0, vjust = 0) +
    coord_cartesian(clip = "off")
}

hub_layer <- function(df) {
  geom_point(
    data = subset(df, is_hub), aes(fill = new_celltype),
    shape = 24, size = 2.1, color = "black", stroke = 0.3
  )
}

# Labeled-panel builder (Panel G-style: clusters spatially distinct enough
# to label directly with repelled text, no legend).
make_labeled_panel <- function(um, title) {
  df <- make_df(um)
  centroids <- aggregate(cbind(umap_1, umap_2) ~ new_celltype, data = df, FUN = median)
  p <- ggplot(df, aes(umap_1, umap_2, color = new_celltype)) +
    geom_point(size = 0.5, alpha = 0.7) +
    hub_layer(df) +
    geom_text_repel(
      data = centroids, aes(label = new_celltype, color = new_celltype),
      fontface = "bold", size = 3.6, show.legend = FALSE,
      bg.color = "white", bg.r = 0.15, seed = 42, max.overlaps = Inf,
      segment.color = NA, force = 2, box.padding = 0.3
    ) +
    scale_color_manual(values = celltype_colors) +
    scale_fill_manual(values = celltype_colors, guide = "none") +
    guides(color = "none") +
    ggtitle(title) +
    theme_umap_pub()
  add_umap_axis(p, df)
}

# --- Panel G-style: Harmony (our matched-parameter recompute) - clusters
# are spatially distinct, so label them directly with repelled text. ---
p_harmony <- make_labeled_panel(um_harmony, "Harmony")

# --- Panel H-style: BMFM zero-shot - categories overlap/blend across a
# continuous manifold (see evaluateFullEmbeddingVsHarmony.R ARI results),
# so use a legend rather than on-plot text, matching the reference's own
# logic for its panel H. ---
df_bmfm <- make_df(um_bmfm)

p_bmfm <- ggplot(df_bmfm, aes(umap_1, umap_2, color = new_celltype)) +
  geom_point(size = 0.5, alpha = 0.7) +
  hub_layer(df_bmfm) +
  scale_color_manual(values = celltype_colors) +
  scale_fill_manual(values = celltype_colors, guide = "none") +
  guides(color = guide_legend(override.aes = list(size = 2.5, alpha = 1))) +
  ggtitle("BMFM-RNA") +
  theme_umap_pub()
p_bmfm <- add_umap_axis(p_bmfm, df_bmfm)

combined <- (p_harmony + p_bmfm + plot_layout(widths = c(1, 1.35))) +
  plot_annotation(caption = "▲ hub cells") &
  theme(plot.caption = element_text(size = 10, color = "grey30", hjust = 1))

ggsave(out_path, combined, width = 15, height = 6.5, dpi = 220, bg = "white")
cat("Wrote", out_path, "\n")
