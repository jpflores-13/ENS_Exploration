# BMFM-RNA foundation model comparison

Investigating whether IBM Research's **BMFM-RNA** transcriptomic foundation
model (package: [`biomed-multi-omic`](https://github.com/BiomedSciAI/biomed-multi-omic))
can produce cell embeddings for `invivoENS.rds` that recover known ENS subtypes
(especially the `hub` population) at least as well as the lab's current
SCTransform -> PCA -> Harmony -> UMAP pipeline.

Context / references:

- arXiv preprint: <https://arxiv.org/html/2506.14861v1> ("BMFM-RNA", Whole Cell
  Expression Decoder objective)
- PNAS: <https://www.pnas.org/doi/10.1073/pnas.2520482123> (paywalled)
- Model repo: <https://github.com/BiomedSciAI/biomed-multi-omic>

## Status

**Smoke test (159 cells) succeeded (2026-08-25)**, then the pilot moved
straight to the full ~5,000-cell dataset - see [NOTES.md](NOTES.md) for the
smoke-test log (kept as history; a real bug found there in the model repo's
mouse-ortholog remapping still applies to the full run, since both use the
same `build_h5ad.py`).

**Full dataset: done (2026-08-25).** Zero-shot embeddings from
`ibm-research/biomed.rna.bert.110m.wced.multitask.v1` on all 4,986 cells,
compared quantitatively against the current harmony-PCA pipeline. Mixed,
genuinely interesting result - not a clean win either way:

- BMFM zero-shot is much better at the coarse Glia-vs-Neuron split (ARI
  0.53 vs. harmony's 0.01).
- Harmony is much better at fine-grained subtype resolution (18-22 way,
  ARI ~0.65 vs ~0.15) and at isolating `hub` cells specifically
  (silhouette 0.42 vs 0.24) - though this comparison is partly circular,
  since those fine labels were likely originally derived by clustering on
  this same harmony embedding.

See [NOTES.md](NOTES.md) for full numbers, the visual comparison, and the
caveats behind each result.

## Layout

- `scripts/` - export/build/run/evaluate/plot scripts (R export from Seurat,
  Python h5ad assembly, run wrappers, R evaluation, R plotting). Follows the
  parent repo's convention of keeping processing code in scripts, not
  notebooks.
- `data/` - exported data (h5ad, intermediate mtx/barcodes/features, the
  existing harmony embedding + fine subtype labels pulled from the Seurat
  object for comparison). Not the full Seurat object - see
  `../data/invivoENS.rds` for that.
- `external/` - cloned `biomed-multi-omic` repo and the Python venv. Not
  tracked by git (see `.gitignore`) - treated as an external dependency, like
  `renv/library` is for R.
- `output/` - raw model outputs (embeddings, predictions, logs) and
  evaluation results (metrics CSVs, comparison plots) from prediction runs.

## Reproducing the full run

1. `Rscript scripts/exportFullDatasetToH5adInputs.R` - exports raw RNA
   counts (MatrixMarket) + gene names + cell metadata + the existing harmony
   embedding + fine subtype labels from `../data/invivoENS.rds` to
   `data/full_export/`.
2. `external/.venv/bin/python scripts/build_h5ad.py full_export` - remaps
   mouse gene symbols to human orthologs (dropping unmapped genes) and
   assembles `data/full_export.h5ad`.
3. `bash scripts/run_predict.sh` - runs the pretrained checkpoint zero-shot,
   writing `embeddings.csv` + `predictions.csv` to `output/full_run1/`.
4. `Rscript scripts/evaluateFullEmbeddingVsHarmony.R` - quantitative
   ARI/NMI comparison against the harmony embedding, hub-cell silhouette
   comparison, and a side-by-side UMAP plot.
5. `Rscript scripts/plotPublicationStyleUmap.R` - the polished, no-gridlines
   /arrow-axis-style comparison figure (matches the visual convention of
   `../scripts/analysis/plotInvivoENSumap.R` and a reference figure JP
   supplied) - the one actually meant for sharing/presenting.

Each script has its I/O paths and any non-obvious flags explained inline;
see NOTES.md for the reasoning behind specific choices (ortholog handling,
Hydra override gotchas, pooling method, etc).

## Next phase: fine-tuning on Case HPC

Zero-shot is done; fine-tuning (real backprop, not just inference) is the
planned next step, to see if it can close the fine-resolution/hub-isolation
gap zero-shot didn't. **[HPC_FINETUNE_PROMPT.md](HPC_FINETUNE_PROMPT.md)**
is a self-contained prompt to hand to Claude Code once on the cluster -
covers what's already decided (held-out-study split, focal loss, target
labels), what's reusable as-is, and what's HPC-specific and still needs
verifying on arrival (GPU partition name, compute-node internet access for
the HuggingFace checkpoint download, module names, storage quotas).

## Compute

Dataset is small (~5,000 cells total), so this pilot runs locally on a
MacBook (Apple M3 Pro, MPS backend - no discrete GPU); the smoke test
(159 cells) took ~21s of inference, the full run scales roughly linearly.
Case Western HPC GPUs (<https://sites.google.com/a/case.edu/hpcc/>) are the
fallback if a much larger checkpoint or fine-tuning (backprop, not just
zero-shot inference) ends up being warranted.
