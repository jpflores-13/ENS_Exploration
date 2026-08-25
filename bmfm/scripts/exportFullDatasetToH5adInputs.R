#!/usr/bin/env Rscript
# Same idea as exportSmokeSubsetToH5adInputs.R, but for the FULL invivoENS.rds
# dataset (no stratified sampling) - writes raw RNA counts + gene names +
# cell metadata as flat files (MatrixMarket + TSV/CSV) for assembly into an
# h5ad by scripts/build_h5ad.py.

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

script_dir <- dirname(sub("--file=", "", grep("--file=", commandArgs(trailingOnly = FALSE), value = TRUE)))
pilot_dir <- normalizePath(file.path(script_dir, ".."))
repo_root <- normalizePath(file.path(pilot_dir, ".."))
obj_path <- file.path(repo_root, "data", "invivoENS.rds")
out_dir <- file.path(pilot_dir, "data", "full_export")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cat("Loading", obj_path, "\n")
obj <- readRDS(obj_path)

obj[["RNA"]] <- JoinLayers(obj[["RNA"]])

counts <- GetAssayData(obj, assay = "RNA", layer = "counts")
cat("Counts matrix:", nrow(counts), "genes x", ncol(counts), "cells\n")

writeMM(counts, file.path(out_dir, "counts.mtx"))
writeLines(colnames(counts), file.path(out_dir, "barcodes.tsv"))
writeLines(rownames(counts), file.path(out_dir, "features.tsv"))

meta_cols <- c("orig.ident", "celltype", "new_celltype", "new_ENStype",
               "labels", "dataset", "study", "tissue", "region",
               "nCount_RNA", "nFeature_RNA", "percent.mt")
meta_cols <- intersect(meta_cols, colnames(obj[[]]))
meta <- obj[[]][, meta_cols, drop = FALSE]
meta$cell_id <- rownames(meta)
meta <- meta[, c("cell_id", setdiff(colnames(meta), "cell_id"))]
write.csv(meta, file.path(out_dir, "metadata.csv"), row.names = FALSE)

# Also dump the existing harmony embedding + Idents (fine subtypes) so the
# evaluation script can compare BMFM's embedding against the SAME cells'
# current pipeline output without re-loading the (large) full Seurat object.
harmony <- Embeddings(obj, "harmony")
write.csv(as.data.frame(harmony), file.path(out_dir, "harmony_embedding.csv"), row.names = TRUE)

idents <- data.frame(cell_id = names(Idents(obj)), fine_subtype = as.character(Idents(obj)))
write.csv(idents, file.path(out_dir, "idents.csv"), row.names = FALSE)

# The object's own STORED umap reduction - the actual published pipeline
# output (RunUMAP on harmony dims 1:17, n_neighbors=30 - see Command(obj,
# "RunUMAP.SCT.harmony")), as opposed to the matched-parameter (n_neighbors=15)
# recompute plotPublicationStyleUmap.R does for a fair harmony-vs-BMFM visual
# comparison. Kept separate so a "what the lab actually published" panel is
# available without conflating it with that matched-parameter recompute.
stored_umap <- Embeddings(obj, "umap")
write.csv(as.data.frame(stored_umap), file.path(out_dir, "stored_umap.csv"), row.names = TRUE)

cat("Wrote counts.mtx, barcodes.tsv, features.tsv, metadata.csv, harmony_embedding.csv, idents.csv, stored_umap.csv to", out_dir, "\n")
