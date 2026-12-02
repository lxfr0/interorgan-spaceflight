# Spaceflight Rewires Inter-Organ Coordination in a Paired Multi-Tissue Mouse Atlas

Analysis code for a study asking whether spaceflight produces a coordinated,
whole-organism molecular response, rather than independent changes in each
tissue. Built around OSD-457 (NASA GeneLab/OSDR), a paired multi-tissue
RNA-seq atlas from a single mouse spaceflight mission (24 mice: WT/Nrf2-KO x
flight/ground, 6 tissues per animal), with independent replication in an
unrelated mission's dataset and translational checks against human
spaceflight data.

## Summary of findings

Flight and ground-control mice separate in multi-tissue pathway space, robust
to excluding any single tissue. Factor analysis resolves two flight-associated
programs:

- **Factor 1** — a metabolic/cholesterol program (hypoxia signaling,
  glycolysis, SREBF2-driven cholesterol biosynthesis; HIF1A is its strongest
  correlate). Survives tissue-exclusion and leave-one-mouse-out refitting.
  An independent mouse mission (GSE295428) supports this program's
  brown-adipose-tissue component specifically, but not liver or the nine
  complete-family mapped tissue tests — external support is currently limited
  to one tissue.
- **Factor 2** — a white-adipose-centered inflammatory/interferon program.
  More conditional: loses significance without QC residualization and
  weakens when white adipose tissue is excluded.

Single-cell bone-marrow profiling localizes both programs' genes to distinct
cell populations, without detecting a flight-associated change at the
single-cell level. No human spaceflight dataset offers multi-organ sampling,
so conservation of both programs was tested in blood, plasma, serum, and skin
from an orbital mission (44 comparisons); after multiplicity correction, most
results are null or nominal, with an increase in plasma cholesterol the
clearest supporting signal.

Net read: one reasonably robust multi-tissue program, externally supported so
far in one tissue, and a second, more conditional program — both only
partially conserved beyond the discovery dataset.

## Repository layout

- `src/` — analysis scripts, grouped by arm rather than left flat:
  - `common/` — shared utilities (sample map, effect sizes, gene-ID mapping,
    data download, one-time gene-set freezes).
  - `pipeline/` — the Phase 1–10 QC/ground-state/dysregulation-score pipeline,
    plus the BAT technical audit.
  - `discovery/` — the later, separate state-matrix discovery analysis
    (`state_experiment1..40`).
  - `single_cell/` — mouse bone-marrow single-cell atlas and factor-module
    mapping.
  - `human_validation/` — human astronaut multi-omics validation scripts.
  - `replication/` — the independent GSE295428 replication pipeline.
  - `figures/` — manuscript figure-regeneration scripts.
  Each script's docstring documents what it does and which config/data it
  depends on.
- `workflows/run_pipeline.py` — CLI runner for the QC / ground-state /
  dysregulation-score pipeline (phases 1–11, see below).
- `config/` — frozen gene-set/node definitions and the independent-replication
  spec, fixed before that analysis was run.
- `data_manifest/` — tissue-eligibility and animal-by-tissue tables produced
  by the QC phase.
- `results/` — pipeline outputs: QC reports, pathway scores, latent-factor
  tables, replication results.
- `tests/` — unit tests (`pytest`).

## Setup

```
pip install -r requirements.txt
```

`Dockerfile`, `environment.yml`, and `renv.lock` are provided for
containerized/R-side reproduction; they are placeholders and not yet
validated end to end.

## Data

Primary dataset — OSD-457 (NASA Open Science Data Repository, MHU-3 mission),
pulled via:

```
python src/download_osdr.py 457
```

Also used, all publicly available via OSDR/GEO:

- OSD-402 / OSD-403 — mouse bone-marrow single-cell RNA-seq (RRRM-2 mission)
- GSE295428 — independent replication mission, single-cell RNA-seq across 28
  mouse organs (NCBI GEO; source study: Grandke et al. 2026)
- OSD-569 / 570 / 571 / 574 / 575 — human astronaut multi-omics (commercial
  orbital mission): whole blood, PBMC snRNA/ATAC-seq + repertoire, plasma
  proteomics/metabolomics, skin spatial transcriptomics, serum panels

Curated gene sets (MSigDB Hallmark/Reactome/GO-BP via Enrichr, TRRUST v2) are
frozen at `config/factor_gene_modules_frozen.json` to fix module membership
across all analyses.

## Running the pipeline

```
python workflows/run_pipeline.py --phase 1   # QC audit + tissue eligibility
python workflows/run_pipeline.py --phase 2   # pathway/program scoring (dual method)
python workflows/run_pipeline.py --phase 3   # baseline mean-response atlas
python workflows/run_pipeline.py --phase 4   # ground-state model + dysregulation score
python workflows/run_pipeline.py --phase 5   # global differential-network test
python workflows/run_pipeline.py --phase 6   # four prespecified coordination axes
python workflows/run_pipeline.py --phase 7   # systemic-factor associations
python workflows/run_pipeline.py --phase 9   # freeze the discovery signature
python workflows/run_pipeline.py --phase 10  # independent-validation metadata audit
```

This runner covers only the earlier ground-state/dysregulation-score
approach, which found a statistically strong multivariate signal that did
not survive a technical-robustness check tied to one tissue's QC profile
(see `src/pipeline/phase4b_sensitivity.py` and
`src/pipeline/bat_technical_audit.py`) — it is retained as a
methods-robustness case study, not as the source of the findings summarized
above.

The later, separate discovery analysis behind the findings above — the
multi-tissue state-matrix construction, PCA/MOFA+/NMF/sparse-PCA
decomposition, regulator and mechanism follow-ups, single-cell mapping, and
human validation — lives in `src/discovery/state_experiment*.py`,
`src/single_cell/mouse_scrna_*.py`, and `src/human_validation/human_*.py`.
Each script is run standalone; there is no single unified entry point for
this arm yet (a known reproducibility gap).

## Tests

```
pytest tests/
```
