#!/usr/bin/env bash
# Runs BMFM-RNA zero-shot prediction (embeddings) on an h5ad built by
# build_h5ad.py, using the WCED+multitask 110M BERT checkpoint by default.
#
# Overrides here were arrived at by trial and error against the repo's own
# `.claude/skills/bmfm-targets-run` dry-run tool - see NOTES.md for why each
# one is needed (pooling_method per the checkpoint's provenance yaml,
# label_columns=[] for embedding-only mode). Mouse->human ortholog remapping
# happens in build_h5ad.py, NOT here - the framework's own
# map_orthologs=mouse_to_human_orthologs option crashes on any gene lacking a
# 1:1 ortholog (see NOTES.md), so genes are pre-mapped/pre-filtered before
# this script ever runs.
#
# Usage: INPUT_FILE=... WORKING_DIR=... bash scripts/run_predict.sh [extra hydra overrides...]
# Defaults to the full-dataset export.

set -euo pipefail

REPO_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BMFM_REPO="$REPO_ROOT/external/biomed-multi-omic"
VENV_BIN="$REPO_ROOT/external/.venv/bin"

INPUT_FILE="${INPUT_FILE:-$REPO_ROOT/data/full_export.h5ad}"
WORKING_DIR="${WORKING_DIR:-$REPO_ROOT/output/full_run1}"
CHECKPOINT="${CHECKPOINT:-ibm-research/biomed.rna.bert.110m.wced.multitask.v1}"
ACCELERATOR="${ACCELERATOR:-mps}"   # mps on this Apple Silicon laptop; use cpu as fallback

mkdir -p "$WORKING_DIR"

cd "$BMFM_REPO"
"$VENV_BIN/bmfm-targets-run" -cd run -cn predict \
  input_file="$INPUT_FILE" \
  working_dir="$WORKING_DIR" \
  checkpoint="$CHECKPOINT" \
  ++trainer.pooling_method=first_token \
  task.accelerator="$ACCELERATOR" \
  '+label_columns=[]' \
  "$@"

echo "Done. Outputs (embeddings.csv, predictions.csv) are in $WORKING_DIR"
