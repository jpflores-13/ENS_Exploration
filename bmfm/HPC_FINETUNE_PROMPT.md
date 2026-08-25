# Prompt for Claude Code on Case HPC

Copy-paste this whole file as your first message to Claude Code once you're
set up on the cluster (`ssh` in, repo cloned). It's written to be
self-contained - a fresh Claude Code session won't have any memory of the
work described here, so it needs everything up front.

---

## Context

This is the `ENS_Exploration` repo (Scavuzzo lab, enteric nervous system
scRNA-seq analysis). Read `bmfm/README.md` and `bmfm/NOTES.md` first - they
have the full history of a zero-shot comparison already completed between
IBM's BMFM-RNA transcriptomic foundation model and this lab's existing
Harmony/PCA pipeline, run locally on a MacBook (Apple M3 Pro, MPS backend).
Headline result: BMFM zero-shot (no training at all) separates Glia from
Neurons better than Harmony's top dims do (ARI 0.53 vs 0.01), but Harmony
is much better at fine-grained subtype resolution (18-22 way, ARI ~0.65 vs
~0.15) and at isolating the rare `hub` cell population specifically
(silhouette 0.42 vs 0.24, 124/4986 cells).

**Goal for this phase**: fine-tune BMFM-RNA (not just zero-shot inference)
on our own labels, to see if it can close that fine-resolution/hub-isolation
gap. This needs backprop through the model, not just a forward pass - that's
why we're on HPC now instead of the laptop. End deliverable: a three-panel
version of `plotPublicationStyleUmap.R`'s figure - Harmony, BMFM-RNA
zero-shot, and BMFM-RNA fine-tuned, side by side.

## Two things JP was worried about before starting - already resolved, don't redo this thinking

- **git on the cluster**: the repo is **public**
  (`github.com/jpflores-13/ENS_Exploration`), so `git clone
  https://github.com/jpflores-13/ENS_Exploration.git` needs zero credentials
  on the cluster. Only *pulling* is needed here - see "no R/Seurat on the
  cluster" below for why nothing needs to be pushed from the cluster either.
  If `git` isn't on PATH, check `module avail git` first.
- **R version mismatch (local R 4.6.1 vs. cluster's older R)**: this isn't
  really about the R version number - it's that the local Seurat is v5
  (`renv.lock` pins 5.5.1) and our export script uses v5-only API
  (`JoinLayers()`, `GetAssayData(..., layer=)`). An older cluster R would
  likely only have Seurat v4, which doesn't have those functions at all -
  not a "slightly different behavior" problem, an outright break. The fix:
  **don't run any R on the cluster.** The one R step that needs Seurat
  (exporting `invivoENS.rds` -> flat files) was already run locally and its
  output already exists at `bmfm/data/full_export/` +
  `bmfm/data/full_export.h5ad` - transfer those files instead of the raw
  `.rds` (see setup steps below). The cluster only needs Python. Once
  fine-tuned embeddings come back, do the final evaluation/plotting
  (`evaluateFullEmbeddingVsHarmony.R`, `plotPublicationStyleUmap.R`) back on
  JP's laptop, in the R environment already known to work - not on the
  cluster.

## What already exists and is reusable as-is

All under `bmfm/scripts/` (paths are relative to script location, safe
after any repo rename/move). Only `build_h5ad.py` and `run_predict.sh` are
relevant to run ON the cluster - the two R export/eval scripts already ran
locally (outputs get transferred in, see setup steps) or should be rerun
locally later (see "R version mismatch" above), not on the cluster:

- `exportFullDatasetToH5adInputs.R` - **already run locally**, don't rerun
  here. Exports raw counts + metadata + harmony embedding + fine subtype
  labels + the stored UMAP from `data/invivoENS.rds` to
  `bmfm/data/full_export/` - that output directory is what gets transferred
  to the cluster (see setup steps below), not the raw `.rds`.
- `build_h5ad.py` - remaps mouse gene symbols to human orthologs (drops
  ~29% of genes lacking a clean 1:1 mapping - this is deliberate, see
  NOTES.md for why the framework's own `map_orthologs` option can't be used
  directly) and assembles the h5ad. Takes a subset-name arg. Pure Python,
  fine to rerun on the cluster if needed (e.g. if the transferred
  `full_export.h5ad` itself is missing/corrupted and only the flat
  `full_export/` files made it over).
- `run_predict.sh` - zero-shot embedding extraction wrapper (already done,
  reference only for the Hydra invocation style - fine-tuning is a
  different Hydra config, see below).
- `evaluateFullEmbeddingVsHarmony.R`, `plotPublicationStyleUmap.R` -
  technically Seurat-free (just aricode/cluster/uwot/ggplot2/ggrepel/
  patchwork), so *could* run on the cluster - but simpler to copy the
  fine-tuned `embeddings.csv` back to JP's laptop and run these in the
  already-known-working R 4.6.1 environment, rather than spend time
  reinstalling 7 packages against an unfamiliar cluster R/CRAN snapshot.

**Do NOT re-derive the Hydra CLI syntax from scratch.** The cloned
`biomed-multi-omic` repo ships its own Claude Code skill at
`bmfm/external/biomed-multi-omic/.claude/skills/bmfm-targets-run/` - read
`SKILL.md` there before writing any config or command. It covers the
`finetune` task class directly, including pooling method selection,
loss selection, and a `dry_run.sh` validator - use it.

## The fine-tuning plan already decided (don't re-litigate without cause)

- **Split strategy: held out by study, not random.** `dataset`/`study`
  metadata columns have 4 distinct values (Letai_colon n=95, Regev_colon
  n=3213, Regev_ileum n=878, Scavuzzo_Duo n=800). A random split would let
  a large pretrained model shortcut on donor/study structure instead of
  learning real biology (this is called out explicitly in the
  `bmfm-targets-run` skill's own docs). Hold out the smallest full study
  (`Letai_colon`, 95 cells) as test, or discuss with JP if a different split
  makes more sense once you see class balance within each study.
- **Target label**: start with `is_hub` (binary, `celltype == "hub"`,
  ~2.5% positive - rare) since that's the central biological question.
  Given the imbalance, use **focal loss**, not plain cross-entropy (see
  `references/losses.md` in the skill). `new_celltype` (18-way) is a good
  second target once the hub-specific run works.
- **Checkpoint**: same one used for zero-shot,
  `ibm-research/biomed.rna.bert.110m.wced.multitask.v1`, unless the hub
  task specifically argues for a different one (check
  `references/checkpoints.md` in the skill).
- **Pooling method**: re-derive per the skill's guidance for a *fine-tuned*
  (not zero-shot) run on this checkpoint - don't just reuse `first_token`
  from the zero-shot run without checking whether that's still the right
  choice for a trained classification head.

## HPC-specific things to verify on arrival (unknowns as of this writing)

Case HPC uses **Slurm** (`sbatch`/`squeue`/`sacct`) and a module system for
software (Python/CUDA/PyTorch modules exist). Beyond that, verify these
before committing to a real run - don't guess:

1. **Does the GPU compute node have outbound internet access to
   HuggingFace?** Many clusters block this on compute nodes and only allow
   it from login nodes. If blocked: pre-download the checkpoint on the
   login node first (`huggingface-cli download
   ibm-research/biomed.rna.bert.110m.wced.multitask.v1`, or just run a
   tiny predict job there) so it's cached in `~/.cache/huggingface/` before
   the GPU job tries to load it. Test this with a trivial job *before*
   requesting real GPU time for it.
2. **GPU partition/QOS name and request syntax** - check `sinfo` and/or
   `references/checkpoints.md`-adjacent HPC docs, not assumed here.
3. **Module names for Python 3.12 and CUDA** - `module avail python`,
   `module avail cuda`.
4. **Storage quotas**: home directory vs. scratch space. The Python venv +
   checkpoint + any fine-tuned model weights could add up to several GB -
   put `bmfm/external/` in scratch if home has a tight quota, and confirm
   scratch's retention policy (some HPC scratch spaces auto-purge).

## Environment setup (mechanical steps)

1. `git clone https://github.com/jpflores-13/ENS_Exploration.git` (public,
   no auth needed) - or `git pull` if already cloned.
2. `bmfm/data/full_export/` (~150MB) and `bmfm/data/full_export.h5ad`
   (~122MB) are gitignored (see `bmfm/.gitignore`) - they don't come over
   with git, and **don't try to regenerate them here** (that needs Seurat
   v5, see above). Transfer these two paths from JP's laptop instead -
   `scp`/`rsync`/Globus, ask JP for the source path (this repo, same
   relative location). That's all the data this phase needs - the raw
   `data/invivoENS.rds` (799MB) is NOT required on the cluster at all for
   fine-tuning.
3. `bmfm/external/` (venv + cloned `biomed-multi-omic`) is gitignored and
   must be built fresh here, not copied - different architecture (Apple
   Silicon -> x86_64/CUDA) and we actually want a CUDA-enabled `torch`
   build this time, not the MPS/CPU one used locally:
   `git clone https://github.com/BiomedSciAI/biomed-multi-omic.git
   bmfm/external/biomed-multi-omic`, then a fresh venv
   (`python3.12 -m venv bmfm/external/.venv`, then `pip install -e .` from
   inside the cloned repo - see `bmfm/NOTES.md` for the exact steps that
   worked locally on CPU/MPS, adapt for CUDA per whatever `module load`
   gives you).
4. Confirm `bmfm/data/full_export.h5ad` opens correctly
   (`python -c "import anndata; print(anndata.read_h5ad('bmfm/data/full_export.h5ad'))"`)
   before doing anything else - cheap sanity check that the transfer wasn't
   corrupted before spending any GPU time.

## Before running anything real

Follow the `bmfm-targets-run` skill's own workflow: **dry-run validate**
(`dry_run.sh`, resolves the config without running anything) then a
**Level-2 smoke test** (`task.max_epochs=1 ++task.max_steps=5
data_module.num_workers=0 task.accelerator=cpu` or a short GPU allocation)
before requesting real GPU time for a full fine-tuning run. Report back to
JP with the resolved config and smoke-test result before committing to a
longer job.
