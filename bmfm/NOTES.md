# Pilot notes

Running log, most recent first. Times are local. Early entries are the
smoke-test log (files since deleted per JP's request, but the findings -
especially the ortholog-mapping bug - still apply to the full run below,
since both used the same `build_h5ad.py`).

## 2026-08-25

- Kicked off the pilot. Goal for today: get *anything* running end to end on
  a tiny cell subset, and find out what the model's output embedding format
  actually is (undocumented in the repo README as of today).
- Local machine: Apple M3 Pro, no discrete/NVIDIA GPU. Python 3.12.6 present
  system-wide. `uv` not installed - using stdlib `venv` + `pip` instead
  (repo's install instructions use `uv` but `pip install -e .` should be
  equivalent).
- Confirmed the parent R project has no h5ad-writer packages installed
  (`anndata`, `sceasy`, `SeuratDisk`, `zellkonverter` all absent; only
  `reticulate` is). Decided to avoid touching `renv.lock` for this pilot -
  R will export raw counts as MatrixMarket (`.mtx`) + barcodes + features +
  metadata CSV, and a Python script (inside the new venv, which needs
  `anndata` anyway as a `biomed-multi-omic` dependency) assembles the h5ad.
  Keeps the R and Python environments cleanly separated.
- Ran `scripts/exportSmokeSubsetToH5adInputs.R`: stratified sample of 159
  cells from `invivoENS.rds` (8/group across `new_celltype`'s 18 groups, plus
  a forced sample of 16 `hub` cells), RNA counts after `JoinLayers` (18,275
  genes). Written to `data/smoke_subset/{counts.mtx,barcodes.tsv,features.tsv,metadata.csv}`.
- Cloned `biomed-multi-omic` into `external/biomed-multi-omic` (gitignored).
  Package name is actually `bmfm-targets`. Read through `run/predict.yaml`,
  `bmfm_targets/tasks/task_utils.py`, and the two tutorial notebooks
  (`tutorials/RNA/1_zero_shot_using_yaml.ipynb`, `2_inference_inspection.ipynb`)
  instead of guessing. Found the answers to the open questions from before:
  - **Output embedding format** (undocumented in README): plain CSV at
    `{working_dir}/embeddings.csv`, no header, rows = cell barcode
    (`cell_name`/`seq_id`), columns = embedding dims
    (`task_utils.save_embeddings_results`). Also `predictions.csv` if a
    classification head is used. There's a helper,
    `bmfm_targets.evaluation.embeddings.load_predictions(working_dir=...)`,
    that reloads these into an AnnData with embeddings in `.obsm`, and
    `bmfm_targets.evaluation.predictions.merge_bmfm_adata(bmfm_adata,
    original_adata)` to fold the BMFM embedding (`.obsm['X_bmfm']`) back into
    the original adata - this is the natural point to re-export to Seurat.
  - **Minimum required input**: just an h5ad with raw counts + gene symbols
    in `.var_names`, plus `working_dir` and `checkpoint`. No special `obs`
    columns are strictly required (contrary to what `batch_column_name`/
    `counts_column_name`/`target_column_name` defaults in `predict.yaml`
    implied) - the tutorial runs with none of those present.
  - **BIG ONE - species mismatch**: the gene tokenizer vocab
    (`bmfm_targets/tokenization/protein_coding_vocab/tokenizers/genes/vocab.txt`,
    19,321 tokens) is human-only, all-uppercase symbols (`XKR4`, `CNTN5`,
    `GFAP`...). Our mouse symbols (`Xkr4`, `Cntn5`, `Gfap`) will not match at
    all as-is - every gene would hit `[UNK]`. However, the framework has a
    built-in fix: `data_module.map_orthologs=mouse_to_human_orthologs`
    (see `sample_transforms.py:1114`) remaps mouse gene symbols to their
    human orthologs before tokenization, via
    `tokenization/resources/reference_data.py:get_ortholog_genes`. On first
    use it queries **Ensembl BioMart live** (`ensembl.org/biomart/martservice`)
    for a 1:1 high-confidence ortholog table and caches it to a local TSV -
    this is a real point of fragility (BioMart is known to be slow/flaky) and
    needs its own connectivity check before the full run. Must pass
    `data_module.map_orthologs=mouse_to_human_orthologs` on the CLI - it's
    not in any of the default yaml configs.
  - Decision: run the smoke test with `accelerator=cpu` explicitly - the
    default `run/predict.yaml` hardcodes `accelerator: gpu`, which would fail
    on this GPU-less MacBook.
- Kicked off `pip install -e .` for `bmfm-targets` in `external/.venv`
  (Python 3.12) in the background - heavy dependency set (torch,
  transformers, cellxgene_census, tiledbsoma, pysam, hic-straw, pybigwig),
  logging to `output/pip_install.log`.
- While that installed, de-risked the two biggest unknowns in parallel using
  a throwaway `requests`+`pandas` venv (not the real dependency tree):
  - **BioMart reachability**: confirmed `https://www.ensembl.org/biomart/martservice`
    is reachable from this machine and replicated the exact query the
    codebase runs. It returned 83,845 raw mouse->human rows in ~11s, 16,032
    after filtering to high-confidence 1:1 orthologs. Saved the result
    directly to
    `external/biomed-multi-omic/bmfm_targets/tokenization/resources/mmusculus_hsapiens_orthologos.tsv`
    so `get_ortholog_genes()` finds a cached file and skips the live network
    call entirely when the real run happens (this file is exactly what that
    function would have produced itself on first call - just pre-staged so a
    network hiccup mid-inference-run doesn't waste a GPU/CPU run).
  - **Ortholog + vocab coverage for our actual genes**: of the 18,275 mouse
    genes in the smoke-subset export, 12,921 (70.7%) have a 1:1 human
    ortholog, and 12,886 (70.5%) of those land on a symbol that's in the
    model's protein-coding vocab. More importantly, spot-checked marker genes
    central to ENS/hub biology all map cleanly: Gfap->GFAP, Plp1->PLP1,
    Nos1->NOS1, Vip->VIP, Sst->SST, Tac1->TAC1, Ret->RET, Sox10->SOX10,
    Uchl1->UCHL1, Phox2b->PHOX2B - all present in vocab. Good sign that the
    ortholog-remapped input will still carry real ENS signal, not just noise.
- Package installed cleanly (`pip install -e .` in `external/.venv`,
  Python 3.12) - no build failures on the tricky C-extension deps
  (`pysam`, `hic-straw`, `pybigwig`, `tiledbsoma`) on Apple Silicon.
  `torch-2.13.0`, `transformers-5.15.1`, `pytorch-lightning-2.6.5`.
- The cloned repo ships its own Claude Code skill at
  `external/biomed-multi-omic/.claude/skills/bmfm-targets-run/` - read it
  instead of guessing at Hydra invocations. Key facts used:
  - Entry point's default Hydra `config_path` is the `scbert_main.py`
    module dir, NOT the repo's `run/` directory - you MUST pass
    `-cd run` (from repo root) or `--config-dir <abs>/run`, or every
    `-cn <name>` lookup fails with "Cannot find primary config".
  - **MPS (Apple Silicon) is supported**: `task.accelerator=mps` - no need
    to force CPU on this MacBook.
  - Pooling method must be set explicitly, never left at the checkpoint
    default. For `bert.110m.wced.multitask.v1` specifically: `first_token`
    (avoids an untrained/differently-purposed projection). Required
    `++trainer.pooling_method=...` (not plain `=`) against the `predict`
    config - the field isn't in that config's base struct.
  - `label_columns=[]` triggers "embedding-only mode" (skips the
    checkpoint's classification heads). Because `run/label_columns/` exists
    as a Hydra config *group* directory, plain `label_columns=[]` collides
    with Hydra's group-override handling ("No match in the defaults list")
    - needed `+label_columns=[]` instead.
  - Validated the full override set with the skill's dry-run script
    (`bash .claude/skills/bmfm-targets-run/scripts/dry_run.sh -cd run -cn
    predict ... --cfg job --resolve`) before spending any compute - this
    caught all three override-syntax issues above in seconds, resolving
    instantly to a clean printed config.
- **First real run failed**: `KeyError: 'F3'` inside a DataLoader worker, at
  `sample_transforms.py:179` (`field_remap`), called from the
  `map_orthologs=mouse_to_human_orthologs` transform. Root cause: that
  function does `mapping[g]` with no fallback for genes lacking a 1:1
  ortholog - crashes on the first unmapped gene encountered in any real
  cell's expressed-gene list. Since ~29% of our genes have no ortholog
  (see coverage check above), this was never going to survive a full run
  as originally configured - it's a real gap in the framework's
  `map_orthologs` path for genuinely cross-species data, not a mistake on
  our end.
  - **Fix**: moved the mouse->human remapping into our own
    `build_h5ad.py`, using the same cached ortholog table, filtering
    `.var_names` down to only the 12,921 genes with a clean 1:1 mapping
    (confirmed zero human-symbol collisions first) *before* the h5ad is
    ever written. Dropped `++data_module.map_orthologs=...` from
    `run_smoke_predict.sh` entirely - genes arrive already as human
    symbols, so the framework's (buggy, for this case) remap path is
    never invoked. Chose this over patching the vendored library because
    it needs no changes to third-party code and is easy to re-run/audit
    from our own scripts.
- **Run 2 succeeded.** 159 x 768 embeddings written to
  `output/smoke_test_run1/embeddings.csv` (~21s inference on MPS after the
  checkpoint was cached from run 1's download - 8 batches at 0.43it/s).
  `predictions.csv` (CellXGene-ontology zero-shot cell-type calls) are
  mostly nonsensical for gut ENS tissue as expected (predicts "pericyte",
  "enterocyte", brain regions, etc.) since the classification head was
  trained on CellXGene's broad tissue vocabulary, not gut/ENS-specific
  labels - not a concern, we only care about the embedding, not this head.
- **Ran `compareSmokeEmbeddingsUmap.R`** (cosine UMAP on the 768-dim
  embedding, colored by `new_celltype`, hub cells as triangles) -> saved to
  `output/smoke_test_embedding_umap.png`. Result, from a completely
  zero-shot embedding with no fine-tuning on our data:
  - **Clean Glia/Neuron split**: two large, well-separated blocks in UMAP
    space, matching `new_ENStype` almost perfectly by eye (Glia1-7 shades
    bottom-left, Neuron1-11 shades top-right).
  - **Hub cells cluster together, within the glial block**: 13/15 sampled
    hub cells (orange triangles) sit in one tight sub-region of the glial
    cluster, distinct from other glia subtypes - i.e. the zero-shot
    embedding appears to recover a real hub-specific sub-signature, not
    just "some glia." 2/15 hub cells are outliers, off near the
    glia/neuron boundary - worth another look once we have more hub cells
    (full dataset has 124, this subset only sampled 16).
  - Caveat: this is n=159 cells, no fine-tuning, first pass, eyeballed
    (not yet a quantitative ARI/NMI comparison against the harmony
    baseline) - promising enough to justify scaling to the full dataset,
    not yet a claim that BMFM beats the current pipeline.
- **Scaled to the full dataset (4,986 cells, all `hub` = 124 included).**
  Deleted smoke-test data/output/scripts per JP's request; generalized
  `build_h5ad.py` (now takes a subset-name arg) and renamed
  `run_smoke_predict.sh` -> `run_predict.sh` (now defaults to the full
  export, still overridable via `INPUT_FILE`/`WORKING_DIR` env vars).
  Added `exportFullDatasetToH5adInputs.R` (also dumps the existing harmony
  embedding + `Idents()` fine subtypes to `data/full_export/` for
  comparison) and `evaluateFullEmbeddingVsHarmony.R`.
  - Full predict run: same checkpoint/pooling/ortholog-remap setup as the
    smoke test. 4,986 x 12,879 genes after `limit_genes: protein_coding`
    further trimmed our 12,921 ortholog-mapped genes. ~10 min on MPS
    (250 batches @ 0.45it/s) - confirms full-dataset zero-shot inference is
    comfortably a laptop-scale job, no HPC needed for this.
  - Deleted `logits.csv`/`probabilities.csv` (~700MB combined) after the
    run - we only use `embeddings.csv`, per the model repo's own skill docs
    warning about predictions.csv/logits size on larger h5ads.
  - **Evaluation gotchas fixed along the way**: `aricode::ARI`/`NMI` need
    integer-coded cluster labels, not raw character vectors - passing
    character labels directly gives a cryptic `NA are not supported` error
    from `sort_pairs()`; fixed with `as.integer(factor(labels))`. Also:
    the stored `harmony` reduction has 50 dims, but the current pipeline's
    own `RunUMAP`/`FindNeighbors` only ever used `dims=1:17`
    (`min.pc=17`, see the `Command()` log from the very first exploration
    of this object) - comparing BMFM against all 50 harmony dims would
    have been comparing against a representation the lab's own pipeline
    never actually uses downstream, so the eval subsets to the first 17.
  - **Quantitative results** (k-means, matched k per label set, on
    z-scored embeddings; ARI/NMI against known annotations; hub-cell
    separation via mean silhouette width of hub vs. non-hub):

    | label | k | harmony ARI / NMI | BMFM ARI / NMI |
    |---|---|---|---|
    | `new_ENStype` (Glia/Neuron) | 2 | 0.014 / 0.010 | **0.527 / 0.523** |
    | `new_celltype` (18 groups) | 18 | **0.651 / 0.796** | 0.158 / 0.336 |
    | `fine_subtype` (Idents, 22) | 22 | **0.656 / 0.794** | 0.137 / 0.349 |

    Hub-cell mean silhouette: harmony **0.423** vs. BMFM 0.238 (124 hub
    cells; higher = more distinctly separated from everything else in that
    embedding's own scaled Euclidean geometry).
  - **Interpretation - not a clean win either way:**
    - BMFM zero-shot is dramatically *better* than harmony at the coarse
      Glia-vs-Neuron split (ARI 0.53 vs 0.01!) - genuinely surprising, and
      a real result: harmony's top 17 dims apparently organize cells more
      by fine/study-specific structure than by the coarse cell-class axis
      (visually confirmed in `full_embedding_comparison_umap.png` - the
      harmony panel is many small tight islands scattered without a clean
      2-way split, while the BMFM panel shows two large, mostly-separated
      density regions).
    - Harmony is dramatically *better* at recovering fine-grained subtype
      structure (18-22 way, ARI ~0.65 vs ~0.15) and at separating hub
      cells specifically (silhouette 0.42 vs 0.24).
    - **Important caveat on the fine-structure/hub comparisons**: the fine
      subtype labels (`new_celltype`, `labels`/`Idents()`) were almost
      certainly originally *derived* by clustering on this same harmony
      embedding in the original study's own pipeline (`FindClusters` on
      `SCT_snn` built from harmony neighbors, dims 1:17 - see the
      `Command()` log). So harmony scoring very well against those labels
      is partly circular (it's being compared against a clustering of
      itself), not a fully independent test. The coarse `new_ENStype`
      comparison is less circular (broader biological grouping, not a
      direct SNN-cluster readout) - so the BMFM win there is the more
      trustworthy of the two headline numbers.
    - Bottom line as of this run: zero-shot BMFM (no fine-tuning) captures
      real coarse ENS biology surprisingly well, but does not yet resolve
      fine subtype structure or isolate hub cells as cleanly as the
      dataset-tuned harmony pipeline - unsurprising for an off-the-shelf
      general model against a bespoke, dataset-fit integration, especially
      given the circularity favoring harmony on the fine-grained axis.
    - Candidate next step: fine-tuning (not just zero-shot) on our own
      subtype/hub labels, if the goal is to match/beat harmony on fine
      resolution. Zero-shot as-is might already be useful for a different
      purpose: assigning coarse Glia/Neuron identity on a brand-new
      dataset (e.g. the Xenium spatial data from the other pilot in this
      repo) without needing to re-run harmony integration from scratch.
- **Renamed `fm_pilot/` -> `bmfm/`** per JP - past pure-exploration phase.
  Path derivation in all scripts is relative to script location (no
  hardcoded folder name) except one bug caught by the rename itself:
  `exportFullDatasetToH5adInputs.R` had hardcoded `"fm_pilot"` in its output
  path construction - fixed to derive from script location like the other
  scripts do.
- **Recreated a JP-supplied reference figure's UMAP style** (no
  gridlines/axis box, small L-shaped arrow axis bottom-left labeled
  UMAP1/UMAP2, on-cluster text labels OR legend depending on whether
  clusters are spatially separable) in `plotPublicationStyleUmap.R`. Colors
  are shared across all panels (keyed to `new_celltype`) so the same label
  is always the same color; harmony/published panels get direct on-cluster
  labels (clusters are separable), BMFM gets a legend (clusters blend, per
  the ARI results above - on-plot text would just overlap).
- **Added a third "Published" panel**: the object's own STORED `umap`
  reduction (actual paper parameters, n_neighbors=30) pulled fresh via
  `exportFullDatasetToH5adInputs.R` (now also writes `stored_umap.csv`),
  alongside the "Harmony" panel (our matched-parameter n_neighbors=15
  recompute of the same harmony embedding, done for a fair side-by-side
  with BMFM). The two look nearly identical in structure, which is a good
  sanity check that the "Harmony" panel is a faithful stand-in for the real
  published result and not an artifact of our recompute choices.
- **Repo hygiene for pushing to GitHub** (JP plans to push/pull this repo,
  incl. onto Case HPC later): fixed `bmfm/.gitignore` - it didn't actually
  exclude `data/full_export/` (150MB) or `data/full_export.h5ad` (122MB),
  which would have gotten swept into git by a broad `git add`. Now only
  small deliverables (metrics CSVs, PNGs, scripts, README/NOTES) are
  trackable; large regenerable exports/embeddings/logs are excluded.
  Confirmed `data/invivoENS.rds` (799MB) was already excluded by the parent
  repo's existing `data/.gitignore` - not a new problem, but worth having
  checked given the file's size. NOT yet done: actually committing/pushing
  anything - JP hasn't asked for that yet.
