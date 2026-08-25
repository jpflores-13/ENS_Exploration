library(Seurat)
library(ggplot2)

ens <- readRDS("data/invivoENS.rds")

# 7 glia (warm/greens) + 11 neuron (blues/purples) — two visually distinct
# families so glia-vs-neuron reads at a glance, with each subtype still
# distinguishable via direct on-plot labels rather than legend alone.
glia_colors <- c(
  "Glia1_Gfap" = "#E69F00", "Glia2_Plp1" = "#56B4E9", "Glia3" = "#009E73",
  "Glia4" = "#8DD3C7", "Glia5" = "#BCBD22", "Glia6" = "#F4A582", "Glia7_Stromal" = "#CC79A7"
)
neuron_colors <- c(
  "Neuron1" = "#0072B2", "Neuron2" = "#7570B3", "Neuron3" = "#D55E00",
  "Neuron4" = "#1F78B4", "Neuron5" = "#A6CEE3", "Neuron6" = "#6A3D9A",
  "Neuron7" = "#B2DF8A", "Neuron8" = "#FB9A99", "Neuron9" = "#FF7F00",
  "Neuron10" = "#CAB2D6", "Neuron11" = "#B15928"
)
all_colors <- c(glia_colors, neuron_colors)

umap_coords <- Embeddings(ens, "umap")
x_range <- range(umap_coords[, 1])
y_range <- range(umap_coords[, 2])
x_span <- diff(x_range)
y_span <- diff(y_range)

# Small L-shaped corner axis (Seurat/scanpy publication style) instead of a
# full boxed axis — anchored just outside the lower-left of the point cloud.
axis_len_x <- 0.22 * x_span
axis_len_y <- 0.22 * y_span
origin_x <- x_range[1] - 0.06 * x_span
origin_y <- y_range[1] - 0.06 * y_span

p <- DimPlot(
  ens,
  reduction = "umap",
  group.by = "new_celltype",
  label = TRUE,
  label.size = 3.6,
  repel = TRUE,
  pt.size = 0.6
) +
  scale_color_manual(values = all_colors, guide = "none") +
  coord_fixed(clip = "off") +
  annotate("segment", x = origin_x, xend = origin_x + axis_len_x, y = origin_y, yend = origin_y,
           arrow = arrow(length = unit(0.2, "cm"), type = "closed"), linewidth = 0.6) +
  annotate("segment", x = origin_x, xend = origin_x, y = origin_y, yend = origin_y + axis_len_y,
           arrow = arrow(length = unit(0.2, "cm"), type = "closed"), linewidth = 0.6) +
  annotate("text", x = origin_x + axis_len_x / 2, y = origin_y - 0.045 * y_span,
           label = "UMAP 1", size = 3.4, fontface = "bold", hjust = 0.5, vjust = 1) +
  annotate("text", x = origin_x - 0.045 * x_span, y = origin_y + axis_len_y / 2,
           label = "UMAP 2", size = 3.4, fontface = "bold", angle = 90, hjust = 0.5, vjust = 1) +
  labs(title = "4,986 mouse enteric glia and neurons") +
  theme_void(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", size = 16, margin = margin(b = 10)),
    plot.margin = margin(10, 15, 10, 15),
    legend.position = "none"
  )

ggsave("plots/invivoENS_annotated_umap.png", p, width = 8.5, height = 7.5, dpi = 300, bg = "white")
cat("Saved plots/invivoENS_annotated_umap.png\n")
