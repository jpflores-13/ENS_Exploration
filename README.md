# ENS_Exploration

JP's enteric nervous system (ENS) analysis work, ahead of starting as a postdoc
in the Scavuzzo lab (Case Western). Built from the Phanstiel lab's
`project-template` R-analysis scaffold (see "Repo conventions" below for what
that still means here).

## What's in this repo

Two active workstreams, each documented in its own README:

- **[`bmfm/`](bmfm/README.md)** - does IBM's BMFM-RNA transcriptomic
  foundation model recover known ENS subtypes (esp. `hub` cells) from
  `data/invivoENS.rds` at least as well as the lab's current
  SCTransform->PCA->Harmony->UMAP pipeline? Zero-shot results in so far;
  fine-tuning on Case HPC is the planned next phase.
- **Xenium spatial overlay** (scripts in `scripts/`, not yet in its own
  subfolder) - Marissa Scavuzzo's request to overlay `invivoENS.rds`'s mouse
  ENS subtypes onto human Xenium spatial data from Johnson et al. 2026, as a
  higher-resolution follow-up to an earlier Visium-based overlay. Feasibility
  demo done on one adult sample; see `scripts/README.md` and
  `data/README.md` for details.

## Directory guide

| Directory | What's there |
|---|---|
| [`data/`](data/README.md) | The core datasets (`invivoENS.rds`, Xenium transfer results) and external raw data. See its README for provenance. |
| [`scripts/`](scripts/README.md) | R scripts for the Xenium overlay workstream, organized `processing/` (produces `data/` objects) -> `analysis/` (produces `plots/`/`tables/`). |
| [`bmfm/`](bmfm/README.md) | The BMFM-RNA foundation-model pilot - self-contained, own README/NOTES/scripts. |
| [`plots/`](plots/README.md) | Figures, each traceable to the script that made it. |
| `tables/` | CSV outputs from the Xenium overlay analysis - see [`plots/README.md`](plots/README.md) neighbor, [`scripts/README.md`](scripts/README.md) for which script produces which table. |
| `renv/`, `renv.lock` | R package versions for this project (`renv` docs: <https://rstudio.github.io/renv/articles/renv.html>). |

## Repo conventions (inherited from `project-template`)

- `data/` holds processed objects (produced by a script, not tracked by git
  except `data/raw/` contents which are also gitignored but kept on disk -
  see `data/README.md`).
- `scripts/` is organized `processing/` (data in, data object out) ->
  `analysis/` (data in, plot/table out) -> `utils/` (shared functions,
  `source()`'d by the others).
- **Heads up**: `Makefile`, `scripts/analysis/example.R`,
  `scripts/processing/makeGreeting.R`, and `scripts/utils/sayHello.R` are
  the template's original placeholder demo - never replaced with real
  project wiring. They still work (`make` regenerates the toy
  `greeting`/`example` outputs) but aren't part of the actual ENS analyses;
  the real scripts run standalone via `Rscript scripts/.../name.R`, not
  through `make`. Worth cleaning out at some point, but left as-is for now
  since removing them wasn't asked for.
