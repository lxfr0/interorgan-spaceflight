# Integrated multi-organ transcriptomics identifies a robust metabolic state after mouse spaceflight

Reproducible analysis code and compact result tables for a study of coordinated
multi-organ responses after mouse spaceflight. The discovery analysis uses six
matched tissues from the same 24 OSD-457 mice (12 flight and 12 ground control),
then evaluates cellular context in mouse bone marrow, frozen cross-mission
projection in GSE295428, and exploratory concordance in public astronaut data.

## Reviewer quick start

Clone the tagged release, create a Python 3.12 environment, install the pinned
dependencies, validate the repository layout, and run the lightweight tests:

```bash
git clone https://github.com/lxfr0/interorgan-spaceflight.git
cd interorgan-spaceflight
git checkout v1.0.2
python -m venv .venv
# Linux/macOS: source .venv/bin/activate
# Windows PowerShell: .venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
python workflows/run_submission_analysis.py --check
python workflows/run_submission_analysis.py --list
python -m pytest -q
```

The `--check` command verifies that the scripts, frozen specifications, and
compact result tables required to audit the submitted figures are present. It
does not download large public datasets or rerun computationally intensive
single-cell analyses. See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for the data
requirements, exact stages, and execution options.

## Main findings represented in this release

- **Factor 1:** a tissue-robust, HIF1A-associated metabolic state combining
  hypoxia, glycolysis, and cholesterol programs.
- **Factor 2:** a more conditional white-adipose-centered inflammatory and
  interferon state that depends on QC adjustment and inclusion of that tissue.
- **Single-cell context:** the modules localize to myeloid and lymphoid bone-
  marrow populations, without a detectable mouse-level flight effect.
- **Cross-mission comparison:** the frozen Factor 1 projection is concordant in
  brown adipose tissue in GSE295428, but not in liver or the prospectively
  mapped expanded-tissue family.
- **Human comparison:** plasma cholesterol is the only directionally consistent
  result that survives source-level correction in four astronauts; the broader
  human analysis remains exploratory.

## Repository layout

- `src/common/` — shared data-access, mapping, statistical, and validation
  utilities.
- `src/discovery/` — OSD-457 state-matrix discovery, latent factors,
  interpretation, and robustness analyses.
- `src/single_cell/` — mouse bone-marrow atlas, module localization, and
  mouse-level robustness checks.
- `src/replication/` — frozen GSE295428 cross-mission projection, specificity,
  technical-sensitivity, and expanded-tissue analyses.
- `src/human_validation/` — exploratory astronaut comparisons across OSD-569,
  OSD-570, OSD-571, OSD-574, and OSD-575.
- `src/figures/` — manuscript figure and Source Data generation.
- `workflows/run_submission_analysis.py` — reviewer-facing index and stage
  runner for the analysis reported in the manuscript.
- `config/` — frozen gene sets and dated replication specifications.
- `data_manifest/` — dataset provenance and the OSD-457 animal-by-tissue map.
- `results/` — committed compact result tables and frozen null distributions.
- `docs/SCRIPT_INVENTORY.md` — status of every numbered discovery script and
  the other analysis arms.
- `PROJECT_PROTOCOL.md` and `NOVELTY_MATRIX.md` — frozen historical design
  records, published to resolve references in the source and preserve the
  analysis audit trail. Later cross-mission decisions are recorded in the
  dated JSON specifications under `config/`.

Raw and large processed datasets are excluded from Git because they are
publicly downloadable and regeneratable. Manuscript files are maintained
separately from this code release.

## Data

The OSD-457 discovery files can be downloaded or copied into the expected
layout with:

```bash
python src/common/download_osdr.py 457 data/raw/OSD-457
```

Additional public datasets used by the study are:

- OSD-402 and OSD-403: mouse femur and humerus bone-marrow single-cell RNA-seq.
- GSE295428: independent multi-organ mouse single-cell mission.
- OSD-569, OSD-570, OSD-571, OSD-574, and OSD-575: astronaut whole-blood,
  PBMC, plasma, skin, and serum datasets.

Dataset-specific provenance and expected filenames are documented in
`data_manifest/README.md` and the module headers of the corresponding analysis
scripts.

## Figure-to-code map

| Manuscript item | Generating script | Principal committed inputs |
|---|---|---|
| Figure 1 | `src/figures/plot_study_overview.py` | Study design and reported summary values |
| Figure 2 | `src/discovery/state_experiment28_two_axis_map.py` | `experiment8_mofa_factor_scores.csv` |
| Figure 3 | `src/figures/plot_fig3_factor1_structure.py` | Experiments 8, 9, 16, 35, and 36 result tables |
| Table 1 | `src/discovery/state_experiment29_final_regulator_ranking.py` | Experiments 16 and 27 regulator scores |
| Figure 4 | `src/single_cell/mouse_scrna_factor_modules.py` | Mouse-level module scores and permutation results |
| Figure 5 | `src/figures/plot_fig6_bat_replication.py` | `factor1_mouse_scores.csv`, `primary_exact_test.csv` |
| Figure 6 | `src/figures/plot_fig6_expanded_forest.py` | Primary and expanded-tissue projection tables |
| Supplementary Figure S1 | `src/human_validation/human_validation_inspiration4.py` | OSD-570/571/575 result tables |
| Supplementary Figure S2 | `src/human_validation/human_factor1_deep_validation.py` | Cross-omic human validation tables |
| Supplementary Figure S3 | `src/figures/plot_fig3_corrected.py` | Experiments 31–33 result tables |
| Source Data workbook | `src/figures/build_source_data_workbook.py` | Committed result tables underlying Figs. 2–6 and S1–S3 |

The full dependency and command map is in
[REPRODUCIBILITY.md](REPRODUCIBILITY.md).

## Which scripts support the submitted paper?

The numbered discovery directory contains the complete analytical history, not
40 independent headline findings. Scripts are explicitly classified as
**reported**, **supporting**, or **exploratory/not reported** in
[`docs/SCRIPT_INVENTORY.md`](docs/SCRIPT_INVENTORY.md). The reviewer-facing
workflow runs only the reported and necessary supporting stages.

`src/pipeline/` contains the earlier ground-state/dysregulation-score analysis.
Its Phase 1 QC audit and Phase 2 pathway scoring provide inputs used by the
state-matrix analysis; the later phases are preserved as an analytical audit
trail and are not the source of the manuscript's principal conclusions.

## Environments and testing

- `requirements.txt` pins the Python environment used for the submission.
- `environment.yml` provides the equivalent Conda entry point.
- `renv.lock` records the R-side environment for Seurat extraction helpers.
- `Dockerfile` provides a reviewer smoke-test container; its default command
  validates the release layout rather than attempting to download and rerun
  all large datasets automatically.

Run tests with:

```bash
python -m pytest -q
```

## License

The code is released under the [MIT License](LICENSE).
