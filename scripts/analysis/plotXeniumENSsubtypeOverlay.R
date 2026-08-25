library(Seurat)
library(ggplot2)
library(dplyr)
library(patchwork)

# Okabe-Ito-derived categorical palette, validated colorblind-safe
# (node scripts/validate_palette.js — all checks pass) for the 6 subtypes
# that received predictions.
subtype_colors <- c(
  "Glia1_Gfap"    = "#E69F00",
  "Glia2_Plp1"    = "#56B4E9",
  "Glia4"         = "#009E73",
  "Glia7_Stromal" = "#CC79A7",
  "Neuron4"       = "#0072B2",
  "Neuron6"       = "#D55E00"
)

query <- readRDS("data/xenium_adult_ENS_subtype_transfer.rds")
xenium_full <- readRDS("data/raw/johnson2026_zenodo/Xenium_Robjects/Figure6A_Adult_Xenium_object.rds")
xenium_full <- UpdateSeuratObject(xenium_full)

bg_coords <- GetTissueCoordinates(xenium_full, image = "fov")

# ---- Plot 1: spatial overlay, tissue context in grey, ENS cells colored by
#      predicted subtype ----
p1 <- ggplot() +
  geom_point(data = bg_coords, aes(x = x, y = y), color = "grey88", size = 0.15, alpha = 0.5) +
  geom_point(
    data = query@meta.data,
    aes(x = x, y = y, color = predicted.id),
    size = 1.1
  ) +
  scale_color_manual(values = subtype_colors, name = "Predicted\nENS subtype") +
  coord_fixed() +
  theme_void(base_size = 13) +
  theme(
    legend.position = "right",
    plot.title = element_text(face = "bold", size = 15),
    plot.subtitle = element_text(color = "grey40", size = 11)
  ) +
  guides(color = guide_legend(override.aes = list(size = 3))) +
  labs(
    title = "Mouse ENS subtypes mapped onto human adult Xenium tissue",
    subtitle = "n = 455 ENS cells"
  )

ggsave("plots/xenium_adult_ENS_subtype_spatial_overlay.png", p1, width = 11, height = 7.5, dpi = 300, bg = "white")

# ---- Plot 2: composition (% of the 455 Xenium ENS cells assigned to each of
#      your mouse subtypes) + confidence (per-cell prediction score spread) ----
summary_tab <- query@meta.data %>%
  count(predicted.id, name = "n_cells") %>%
  mutate(pct = 100 * n_cells / sum(n_cells))

subtype_order <- summary_tab$predicted.id[order(summary_tab$n_cells)]

score_range <- query@meta.data %>%
  group_by(predicted.id) %>%
  summarise(
    median_score = median(predicted.id.score),
    q25 = quantile(predicted.id.score, 0.25),
    q75 = quantile(predicted.id.score, 0.75),
    .groups = "drop"
  )

comp <- summary_tab %>% mutate(predicted.id = factor(predicted.id, levels = subtype_order))
score_range <- score_range %>% mutate(predicted.id = factor(predicted.id, levels = subtype_order))

p2a <- ggplot(comp, aes(x = pct, y = predicted.id, fill = predicted.id)) +
  geom_col(width = 0.65) +
  geom_text(aes(label = sprintf("%.0f%%", pct)), hjust = -0.2, size = 3.6, color = "grey20") +
  scale_fill_manual(values = subtype_colors, guide = "none") +
  scale_x_continuous(limits = c(0, max(comp$pct) * 1.25), expand = c(0, 0)) +
  labs(title = "% of Xenium ENS cells", x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12, color = "grey30"),
    axis.text.y = element_text(size = 11, color = "grey20")
  )

p2b <- ggplot(score_range, aes(x = median_score, y = predicted.id, color = predicted.id)) +
  geom_errorbarh(aes(xmin = q25, xmax = q75), height = 0.25, linewidth = 0.9) +
  geom_point(size = 2.8) +
  scale_color_manual(values = subtype_colors, guide = "none") +
  scale_x_continuous(limits = c(0, 1)) +
  labs(title = "Confidence (median ± IQR)", x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold", size = 12, color = "grey30"),
    axis.text.y = element_blank()
  )

p2 <- (p2a + p2b) +
  plot_layout(widths = c(1.3, 1)) +
  plot_annotation(title = "Predicted subtype composition of Xenium ENS cells") &
  theme(plot.title = element_text(face = "bold", size = 15))

ggsave("plots/xenium_adult_ENS_subtype_composition.png", p2, width = 10, height = 4.2, dpi = 300, bg = "white")

# ---- Plot 3: concordance heatmap vs Johnson et al.'s own coarse annotation ----
crosstab <- query@meta.data %>%
  count(predicted.id, annotation_lvl2) %>%
  group_by(predicted.id) %>%
  mutate(row_pct = 100 * n / sum(n)) %>%
  ungroup()

annotation_order <- c("0: ENS-neurons", "1: ENS-glia", "2: ENS-ICC", "3: ENS-ICC-low")
crosstab$annotation_lvl2 <- factor(crosstab$annotation_lvl2, levels = annotation_order)
crosstab$predicted.id <- factor(crosstab$predicted.id, levels = rev(names(subtype_colors)))

p3 <- ggplot(crosstab, aes(x = annotation_lvl2, y = predicted.id, fill = row_pct)) +
  geom_tile(color = "white", linewidth = 1.5) +
  geom_text(aes(label = ifelse(n > 0, paste0(n, "\n(", round(row_pct), "%)"), "")), size = 3.3, color = "grey15") +
  scale_fill_gradient(low = "#f7f4ef", high = "#B03A2E", name = "% of our\npredicted\nsubtype", limits = c(0, 100)) +
  labs(
    title = "Do the two independent methods agree on the same 455 cells?",
    x = "Johnson et al.'s own Xenium-only ENS classification (not from our mouse reference)",
    y = "Our subtype (mouse reference transferred onto these cells)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 20, hjust = 1),
    axis.title.x = element_text(size = 10, color = "grey30", margin = margin(t = 8)),
    axis.title.y = element_text(size = 10, color = "grey30"),
    plot.title = element_text(face = "bold", size = 13)
  )

ggsave("plots/xenium_adult_ENS_subtype_concordance_heatmap.png", p3, width = 9, height = 4.5, dpi = 300, bg = "white")

cat("Saved 3 plots to plots/\n")
