# Script inventory for the submitted manuscript

This inventory distinguishes results reported in the submitted manuscript from
supporting diagnostics and exploratory analyses retained for transparency.

Status definitions:

- **Reported:** directly produces a result, statistic, table, or figure described
  in the main manuscript or Supplementary Information.
- **Supporting:** supplies an input or robustness check for a reported result but
  is not presented as a separate finding.
- **Exploratory/not reported:** retained as an analytical audit trail and not
  used as evidence for the submitted conclusions.

## Numbered OSD-457 discovery scripts

| Experiment | Status | Role in the submitted work |
|---:|---|---|
| 1 | Reported | Constructs the matched animal-by-tissue pathway matrix. |
| 2 | Reported | Model-agnostic multivariate flight separation. |
| 3 | Exploratory/not reported | Early organ-driver ranking. |
| 4 | Reported | Tissue-exclusion robustness of the discovery signal. |
| 5 | Exploratory/not reported | Driver ranking restricted to QC-clean tissues. |
| 6 | Reported | Pathway-level QC residualization. |
| 7 | Reported | QC-corrected rerun of the discovery analysis. |
| 8 | Reported | Six-view MOFA+ latent-factor model. |
| 9 | Reported | Factor flight tests and tissue/category composition. |
| 10 | Supporting | NMF convergence check. |
| 11 | Supporting | Sparse-PCA convergence check. |
| 12 | Reported | Factor 2 interpretation. |
| 13 | Reported | Factor 1 score stability and leave-one-mouse-out validation. |
| 14 | Supporting | Initial candidate-regulator scoring. |
| 15 | Reported | HIF1A directionality by tissue. |
| 16 | Reported | Expanded regulator panel used in Fig. 3 and Table 1. |
| 17 | Reported | Gene-level hypoxia/glycolysis enrichment. |
| 18 | Reported | Flight, genotype, and interaction tests for factor scores. |
| 19 | Reported | Factor 2 bootstrap and score stability. |
| 20 | Exploratory/not reported | Factor 4/5 interpretation. |
| 21 | Exploratory/not reported | Factor 4/5 regulator correlations. |
| 22 | Exploratory/not reported | Factor 4/5 stability analysis. |
| 23 | Reported | Formal genotype-by-flight interaction tests. |
| 24 | Supporting | Reaction-norm visualization; not a manuscript display item. |
| 25 | Reported | Hallmark Hypoxia scoring and tissue-level directionality. |
| 26 | Exploratory/not reported | Pathway-level interaction screening. |
| 27 | Supporting | Additional regulator scores merged into the final ranking. |
| 28 | Reported | Generates main Figure 2. |
| 29 | Reported | Final regulator ranking underlying Table 1. |
| 30 | Reported | HIF1A–cholesterol association analysis. |
| 31 | Reported | Candidate bridge analysis between factor components. |
| 32 | Supporting | Detailed mTORC1 mechanism analysis used in Supplementary Fig. S3. |
| 33 | Reported | Gene-overlap-controlled mTORC1 robustness analysis. |
| 34 | Reported | Factor 2 leave-one-mouse-out refit validation. |
| 35 | Reported | MOFA+ preprocessing and tissue-set sensitivity variants. |
| 36 | Reported | Leave-one-tissue-out and multi-seed refits. |
| 37 | Exploratory/not reported | BAT/WAT bridge analysis. |
| 38 | Exploratory/not reported | Liver/WAT bridge amendment. |
| 39 | Exploratory/not reported | Component-level omnibus refinement. |
| 40 | Exploratory/not reported | Liver component localization. |

## Other analysis folders

| Folder or script group | Status | Scope |
|---|---|---|
| `src/pipeline/phase1_qc_audit.py` | Reported prerequisite | OSD-457 QC audit. |
| `src/pipeline/phase2_pathway_scores.py` | Reported prerequisite | Pathway scores used to build the state matrix. |
| Remaining `src/pipeline/phase*.py` | Historical/not reported | Earlier ground-state/dysregulation-score analysis preserved as an audit trail. |
| `src/single_cell/mouse_scrna_atlas.py` | Reported | Bone-marrow atlas construction and annotation. |
| `src/single_cell/mouse_scrna_factor_modules.py` | Reported | Factor-module localization and main Figure 4. |
| `src/single_cell/mouse_scrna_robustness_checks.py` | Reported/supporting | Doublet, age, annotation, and composition checks. |
| `src/replication/gse295428_metadata_audit.py` | Reported prerequisite | Independent-mission metadata audit. |
| `src/replication/gse295428_replication.py` | Reported | Frozen BAT/liver projection, exact tests, and sensitivity battery. |
| `src/replication/gse295428_specificity_gate.py` | Reported | Weight-permutation, factor-specificity, and label-blind-PC1 checks. |
| `src/replication/gse295428_expanded_tissue_analysis.py` | Reported | Prospective expanded-tissue family. |
| `src/replication/gse295428_composition_activation_analysis.py` | Supporting | Cell-yield/composition technical investigation. |
| Other replication scripts | Exploratory/not reported | Cell-type, depot, liver/WAT, and hepatocyte sensitivity analyses not used as submitted findings. |
| `src/human_validation/human_validation_inspiration4.py` | Reported | Supplementary Figure S1 and initial human comparisons. |
| `src/human_validation/human_factor1_deep_validation.py` | Reported | Supplementary Figure S2 and extended Factor 1 comparisons. |
| `src/human_validation/human_osd569_longread_validation.py` | Reported | Whole-blood module analysis. |
| `src/human_validation/human_osd574_spatial_validation.py` | Reported | Skin spatial-transcriptomic module analysis. |
| `src/human_validation/human_master_validation_table.py` | Reported | Consolidated 44-row human comparison table. |
| `src/figures/plot_fig4_corrected.py` | Exploratory/not submitted | Retired HIF1A/cholesterol figure. |
| `src/figures/plot_human_validation_tally.py` | Exploratory/not submitted | Retired human tally figure. |
| Other `src/figures/` scripts | Reported | Main/Supplementary figures and Source Data workbook. |
