"""Assemble the counts/barcodes/features/metadata written by
exportSmokeSubsetToH5adInputs.R or exportFullDatasetToH5adInputs.R into an
.h5ad, as expected by bmfm-targets (raw counts in .X, gene symbols in
.var_names).

Also remaps mouse gene symbols to their human orthologs here, using the
locally-cached BioMart table (see NOTES.md), and DROPS genes with no 1:1
ortholog. We do this ourselves rather than relying on bmfm-targets'
`data_module.map_orthologs=mouse_to_human_orthologs` option: that code path
(`sample_transforms.py:field_remap`) does a raw dict lookup with no fallback
for unmapped genes and crashes (KeyError) on the first one encountered in any
real dataset - confirmed by our first predict run failing on mouse gene 'F3'.
Filtering here, once, up front, is more robust than patching vendored code.

Usage (run inside external/.venv):
    external/.venv/bin/python bmfm/scripts/build_h5ad.py smoke_subset
    external/.venv/bin/python bmfm/scripts/build_h5ad.py full_export
Defaults to smoke_subset if no argument given.
"""
import sys
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy.io import mmread

HERE = Path(__file__).resolve().parent
DATA_DIR = HERE.parent / "data"
ORTHOLOG_TABLE = (
    HERE.parent / "external" / "biomed-multi-omic" / "bmfm_targets"
    / "tokenization" / "resources" / "mmusculus_hsapiens_orthologos.tsv"
)

subset_name = sys.argv[1] if len(sys.argv) > 1 else "smoke_subset"
SUBSET_DIR = DATA_DIR / subset_name
OUT_PATH = DATA_DIR / f"{subset_name}.h5ad"

counts = mmread(SUBSET_DIR / "counts.mtx").T.tocsr()  # R writes genes x cells; anndata wants cells x genes
barcodes = [l.strip() for l in open(SUBSET_DIR / "barcodes.tsv")]
features = [l.strip() for l in open(SUBSET_DIR / "features.tsv")]
metadata = pd.read_csv(SUBSET_DIR / "metadata.csv", index_col="cell_id")

assert counts.shape == (len(barcodes), len(features)), (
    f"counts shape {counts.shape} doesn't match "
    f"{len(barcodes)} barcodes x {len(features)} features"
)
assert list(metadata.index) == barcodes, "metadata row order doesn't match barcodes.tsv"

orth = pd.read_csv(ORTHOLOG_TABLE, sep="\t")
mouse_to_human = dict(zip(orth["mmusculus_gene_name"], orth["hsapiens_gene_name"]))
assert len(set(mouse_to_human.values())) == len(mouse_to_human), (
    "expected a clean 1:1 mouse->human mapping, found human-symbol collisions"
)

human_symbols = [mouse_to_human.get(g) for g in features]
keep_mask = [s is not None for s in human_symbols]
n_kept = sum(keep_mask)
print(f"[{subset_name}] Genes with a 1:1 mouse->human ortholog: {n_kept} / {len(features)} "
      f"({n_kept / len(features):.1%}) - dropping the rest")

counts = counts[:, keep_mask]
features_human = [s for s, keep in zip(human_symbols, keep_mask) if keep]

adata = ad.AnnData(
    X=counts,
    obs=metadata,
    var=pd.DataFrame(index=features_human),
)

print(adata)
adata.write_h5ad(OUT_PATH)
print(f"Wrote {OUT_PATH}")
