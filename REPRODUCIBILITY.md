# Reproducing the submitted analysis

This guide separates two reviewer tasks:

1. **Audit the submitted results:** use the committed compact result tables to
   inspect statistics and regenerate manuscript figures.
2. **Rerun from public raw data:** download the OSDR/GEO datasets and execute the
   ordered analysis stages. This path is computationally intensive and includes
   single-cell matrices that are intentionally not stored in Git.

All commands below are run from the repository root with Python 3.12 and the
packages pinned in `requirements.txt`.

## Validate a clean release

```bash
python workflows/run_submission_analysis.py --check
python workflows/run_submission_analysis.py --list
python -m pytest -q
```

`--check` verifies the reviewer-facing scripts, frozen specifications, compact
result tables, author metadata, and documentation. It does not download data or
run statistical analyses.

## Public data and expected local paths

| Dataset | Role | Expected local directory |
|---|---|---|
| OSD-457 | Six-tissue discovery cohort | `data/raw/OSD-457/` |
| OSD-402/OSD-403 | Bone-marrow single-cell localization | Dataset paths documented in `src/single_cell/mouse_scrna_atlas.py` |
| GSE295428 | Independent mouse projection | `data/raw/GSE295428/` |
| OSD-569/570/571/574/575 | Exploratory astronaut comparisons | `data/raw/OSD-<accession>/` |

Download/copy OSD-457 into the expected layout with:

```bash
python src/common/download_osdr.py 457 data/raw/OSD-457
```

The complete discovery manifest and tissue eligibility decisions are in
`data_manifest/README.md`. The single-cell and astronaut scripts document the
specific public deposit files they consume because those deposits use different
archive structures.

## Frozen analysis definitions

- `config/confirmatory_nodes.json` and `config/secondary_atlas.json`: discovery
  pathway definitions.
- `config/factor_gene_modules_frozen.json`: Factor 1 and Factor 2 gene modules.
- `config/gse295428_replication_spec.json`: frozen primary cross-mission design.
- `config/gse295428_*spec.json` and dated amendment files: specificity,
  composition, and expanded-tissue decisions.
- `PROJECT_PROTOCOL.md` and `NOVELTY_MATRIX.md`: historical frozen design record
  and dated addenda. These are retained as an audit trail; the submitted paper's
  final analysis path is the workflow listed below.

## Ordered analysis stages

List the exact commands without running them:

```bash
python workflows/run_submission_analysis.py --list
```

Dry-run selected stages:

```bash
python workflows/run_submission_analysis.py --stage discovery interpretation --dry-run
```

Execute a stage after its public inputs are present:

```bash
python workflows/run_submission_analysis.py --stage discovery
python workflows/run_submission_analysis.py --stage interpretation
python workflows/run_submission_analysis.py --stage single-cell
python workflows/run_submission_analysis.py --stage replication
python workflows/run_submission_analysis.py --stage human
python workflows/run_submission_analysis.py --stage figures
```

The stages are deliberately selectable because a full raw-data rerun requires
large single-cell downloads and substantially more compute than regenerating
the figures from committed tables. `--all` executes the stages in the order
shown above.

## Figure and table provenance

| Item | Command | Direct inputs |
|---|---|---|
| Figure 1 | `python src/figures/plot_study_overview.py` | Study design and summary values stated in the script |
| Figure 2 | `python src/discovery/state_experiment28_two_axis_map.py` | `results/state_matrix/experiment8_mofa_factor_scores.csv` |
| Figure 3 | `python src/figures/plot_fig3_factor1_structure.py` | Experiments 8, 9, 16, 35, and 36 tables |
| Table 1 | `python src/discovery/state_experiment29_final_regulator_ranking.py` | Experiments 16 and 27 regulator scores |
| Figure 4 | `python src/single_cell/mouse_scrna_factor_modules.py` | Annotated atlas and frozen factor modules |
| Figure 5 | `python src/figures/plot_fig6_bat_replication.py` | `factor1_mouse_scores.csv`, `primary_exact_test.csv` |
| Figure 6 | `python src/figures/plot_fig6_expanded_forest.py` | `primary_exact_test.csv`, `expanded_tissue_projection_results.csv` |
| Supplementary Figure S1 | `python src/human_validation/human_validation_inspiration4.py` | OSD-570/571/575 deposited tables |
| Supplementary Figure S2 | `python src/human_validation/human_factor1_deep_validation.py` | Human cross-omic result tables |
| Supplementary Figure S3 | `python src/figures/plot_fig3_corrected.py` | Experiments 31–33 tables |
| Source Data | `python src/figures/build_source_data_workbook.py` | Committed tables underlying Figs. 2–6 and S1–S3 |

Figure scripts write manuscript-ready files under `paper/figures/`. The paper
directory is intentionally excluded from the public code repository; it is
created locally when figures are generated.

## Script status

The repository preserves exploratory and negative analyses for transparency.
They are not all findings in the submitted paper. See
`docs/SCRIPT_INVENTORY.md` for the status of every numbered discovery script
and each validation arm.

## Environment notes

- The primary Python environment is pinned in `requirements.txt`.
- `environment.yml` provides a Conda wrapper around those pins.
- `renv.lock` records the R package environment used by the Seurat extraction
  helpers.
- The Docker image is a smoke-test environment. Its default command validates
  the release layout; it does not attempt an automatic download of all public
  datasets.
