# GSE295428 Locked Factor 1 Replication -- Report

Generated 2026-07-22. Machine-generated from `results/gse295428_replication/*.csv`;
applies the interpretation rules frozen in `config/gse295428_replication_spec.json`
before any pathway score, projection, or treatment-group comparison was computed
from this dataset's expression data. (Sample metadata -- tissue/age/treatment
labels, and later a raw-matrix integrity check -- WAS examined pre-freeze/pre-
amendment and is what drove the Spleen exclusion and the BAT-only substitution;
see amendments 1-2 below. Precision matters here: "no expression data was
examined" would be false, since the amendment-2 substitution followed directly
from opening GSM8947856's matrix file. The correct, narrower claim is that no
pathway score, projection, or spaceflight-vs-control comparison was computed
before the design was locked.)

## Headline result

**BAT (primary, 8/8 animals): one-sided exact p = 0.0278** -- the true
spaceflight/control labeling is the single most extreme of all 36 possible
age-preserving relabelings. Direction, effect size, and significance are
stable across every sensitivity check run (see below).

**Liver (secondary, incomplete, 7/8 animals): one-sided exact p = 0.33-0.39**
(depends on statistic choice), not significant, and cannot reach p<=0.05 by
construction of its 18-arrangement exact space (smallest achievable p=0.0556).
Direction is inconsistent across sensitivity checks (opposite under the
pooled statistic, weakly consistent under the age-stratified statistic).

## Applying the frozen interpretation rules

- **BAT: REPLICATED**, per the frozen criteria -- one-sided exact p<=0.05
  (0.0278), same direction and identical p-value under rank-based scoring and
  every MT-threshold/doublet-removal variant that retains all 8 animals.
  Leave-one-mouse-out is a **stability check, not a repeated significance
  test**: dropping to n=7 mechanically raises the smallest achievable
  one-sided p to 0.0556 (> 0.05) regardless of effect size, so no LOO fold
  can itself satisfy the p<=0.05 criterion. What the LOO folds actually show
  is that the true labeling remains the single most extreme of all 18
  remaining arrangements in every one of the 8 folds -- i.e., the ranking/
  direction does not depend on any one animal -- not that each fold is
  independently "significant." Reporting p=0.0556 in this context without
  that distinction risks it being misread as a second confirmation at the
  same threshold as the primary result; it is not.
- **Liver: DISCORDANT** -- null under the primary statistic and only weakly,
  non-significantly directionally consistent under the age-stratified one.
  Per the frozen rule, this is reported as evidence that the external
  dataset does **not** support a broader multi-organ replication, not
  downplayed or omitted.

**Required manuscript wording**: *"independent cross-mission concordance of
the BAT component of Factor 1"* -- not "replication of the two-tissue or
interorgan Factor 1 projection." Liver's null/opposite result should be
stated explicitly alongside the BAT result, not left out.

## Sensitivity analyses (all pre-specified, all run)

| Analysis | BAT one-sided p | Liver one-sided p | Note |
|---|---|---|---|
| Primary (GEO <=50% MT, ssGSEA) | 0.0278 | 0.333-0.389 | -- |
| Published paper's <=5% MT threshold | not testable | not testable | breaks BAT to 5/8, Liver further; no SoupX implemented here, likely explains the discrepancy (see spec `qc_protocol`) |
| MT <=10%, <=20%, <=30% | 0.0278 (all three) | -- | fully robust from 10% up; only the strict 5% cutoff is unusable |
| Scrublet doublet removal | 0.0278 | -- | unchanged |
| Rank-based (singscore-style) scoring | 0.0278 | 0.389 | unchanged for BAT; Liver stays null |
| Leave-one-mouse-out (8 folds) | 0.0556 in every fold (the smallest achievable value at n=7) | -- | BAT result does not depend on any single animal |

## Caveats that must be reported alongside a positive BAT result

1. **Cell-yield correlation**: BAT's frozen Factor1 score correlates with
   per-sample final usable cell count (Pearson r=0.88) and, more weakly,
   raw cell count (r=0.64). Batch/pool cannot be evaluated as a separate
   confound for BAT specifically because all 8 BAT samples share the same
   processing pool (Pool 1) -- there is no within-tissue batch variation to
   correlate against, which is favorable (no batch confound is possible)
   but means this specific check has no power here. The cell-yield
   correlation itself is not resolved: it could reflect a genuine
   spaceflight effect on tissue cellularity/dissociation efficiency, or a
   technical artifact correlated with sequencing depth. Reported as an
   open question, not adjudicated.
2. **Hedges' g is a normal-approximation, small-sample (n=4/arm) effect
   size**, reported for magnitude context only. It is not the basis for the
   p-value above (the exact permutation statistic is) and should not be
   read as "excluding zero" in a way that outweighs the exact two-sided
   p=0.0556.
3. **Pathway contribution** (`pathway_contribution_bat.csv`): the BAT
   signal is distributed across multiple programs, not driven by one
   dominant pathway. After BH correction across the 34-program family,
   **eight** programs individually survive (q<0.05): REACTOME Apoptosis
   (q=0.00088), DNA Repair (q=0.0147), Oxidative Phosphorylation, Mitochondrial
   Fatty Acid Beta-Oxidation, and Hallmark Fatty Acid Metabolism (q=0.0222
   each), Reactive Oxygen Species Pathway and Circadian Clock (q=0.0304
   each), and BMAL1:CLOCK,NPAS2-driven circadian gene expression (q=0.0266).
   [Earlier drafts of this report stated only Apoptosis survives -- that was
   a reporting error, corrected here after re-checking the saved CSV
   directly.] The remaining 26 programs are nominal or null. This is a
   broadly distributed, metabolic/circadian/apoptotic signal, not a
   single-pathway artifact.
4. **GSM8947856 (Liver, control, age 3, mouse1) remains unusable** --
   independently reverified (redownload hash match, valid Matrix Market
   header, ~1.1 detected transcripts/barcode). No imputation attempted; no
   replacement matrix found (SRA FASTQ exists but reprocessing is out of
   scope). If an authoritative replacement appears, the original
   three-tissue or two-tissue combined projection may be tested as an
   ADDITIONAL analysis -- it does not retroactively change the results above.
5. **A confirmed and fixed scoring bug**: pseudobulk gene symbols are
   mouse-case ('Sox17'); `secondary_atlas.json` uses uppercase human
   convention ('SOX17'). All results in this report are from the run AFTER
   uppercasing the pseudobulk index (with duplicate-symbol summing) and
   adding hard assertions (every frozen pathway >=5 detected genes; ssGSEA
   terms match the frozen set exactly; no loading silently dropped). The
   pre-fix run gave nearly identical numbers (BAT p=0.0278 either way),
   consistent with gseapy likely case-normalizing internally already, but
   this was verified empirically, not assumed.

## Confirmatory robustness battery + specificity gate (amendment 3, post-hoc)

Requested after the headline BAT result above, given two concerns: the BAT
Factor1 score correlates with cell yield (r=0.88) and total UMI (r=0.83,
both near-perfectly collinear with treatment at n=8), and Factor2/3/5
projected with the identical formula also reach ceiling two-sided
significance (p=0.0556) in BAT. Full detail: `config/gse295428_replication_spec.json`
amendment 3; code: `src/gse295428_specificity_gate.py`.

- **Equal-cell downsampling** (300 seeds, 1425 cells/sample): median p=0.0278,
  85.3% of seeds <=0.05, 100% direction-preserved.
- **Equal-cell + equal-UMI rarefaction** (300 seeds, true multivariate-
  hypergeometric sampling, 2.5M UMI target): median p=0.0278, 83.0% of seeds
  <=0.05, 100% direction-preserved. Rules out a pure sequencing-depth/
  statistical-power artifact.
- **Technical-covariate residualization**: regressing the score against
  n_cells_final and retesting drops the effect (p: 0.028 -> 0.389), but
  n_cells_final and treatment have zero range overlap at n=8 -- this cannot
  distinguish "cell yield is a technical confound" from "cell yield is
  itself downstream of a true spaceflight effect on BAT cellularity."
  Reported as unresolved, not as debunking.
- **Discovery-aligned per-factor table** (`factor_specificity_discovery_aligned.csv`):
  established each factor's own OSD-457-native direction before consulting
  GSE295428, plus each factor's organism-level flight-association p from
  the main discovery analysis (`experiment9_factor_flight_tests.csv`).
  Factor1 (organism p=0.0065) and Factor2 (organism p=0.0085) both show
  discovery-aligned concordance in BAT (p=0.0278 each) -- Factor2's is
  expected, given it was already flight-associated in discovery. Factor5
  (organism p=0.629, NOT flight-associated in discovery) is directionally
  concordant with its own narrow BAT-restricted direction (p=0.0278) but
  this is directional concordance of a re-projection, not replication of
  any discovery-established effect. Factor3 (organism p=0.0655) is
  genuinely discordant (p=1.0 in its own predicted direction). Factor4
  (organism p=0.769) is weak (p=0.25).
- **Pathway-weight permutation null** (100,000 reps, Monte Carlo
  (b+1)/(n_perm+1) estimator): Factor1's real weight-to-pathway
  correspondence beats random reassignment of the same 34 weights
  decisively (empirical p=0.00168, 99.83rd percentile of the null).
- **Label-blind PC1** of the 34 BAT pathway z-scores (no labels, no
  discovery loadings): explains 46.3% of variance, separates flight/control
  at two-sided p=0.0556, correlates with Factor1's score at |r|=0.965
  (orientation via a documented label-free anchor rule -- sign(PC1) set so
  corr(PC1,Factor1)>=0, chosen before consulting treatment). Shows Factor1
  tracks the dataset's own dominant axis, not that Factor1 is uniquely
  separable from other composites of these 34 programs.
- **Leave-one-pathway-out**: p=0.027778 unchanged dropping any single one of
  the 34 programs, including Apoptosis.

**Conclusion (user sign-off, 2026-07-22): BAT specificity gate provisionally
passed, with limits.** Supports a dominant BAT flight-associated pathway
state aligned with the frozen OSD-457 Factor1, robust to both depth
confounds and to random-weight reassignment, but does NOT establish Factor1
is uniquely distinguishable from every other projected factor.

## Expanded exploratory tissue search (amendments 4-5)

Locked before downloading/examining any of the additional tissues' data:
maps three OSD-457 tissues without a direct GSE295428 counterpart
(cerebrum, white adipose tissue, temporal bone) to anatomically analogous
GSE295428 tissues. Full detail: spec amendments 4-5; code:
`src/gse295428_expanded_tissue_analysis.py`; results:
`expanded_tissue_projection_results.csv`, `expanded_tissue_per_animal_scores.csv`.

Building pseudobulk found one further animal (Skeletal_Stem_Cells,
spaceflight_mouse3, 21/71 QC-passing cells) below the 50-cell minimum --
demoted to secondary/incomplete via the identical precedent already used
for Liver/GSM8947856, before any Factor1/2 score was computed for it
(amendment 5). This leaves **9 complete analogues** (5 cerebrum-region
fractions, 3 white-adipose depots, 1 bone) as the locked, BH-corrected
Factor1 family, plus 2 secondary/incomplete analogues (Myeloid_Cerebellum,
Skeletal_Stem_Cells) reported descriptively outside it.

**Result: no complete analogue supports Factor1 (all q_bh=1.00).** Four
(Myeloid_Forebrain, Non-myeloid_Forebrain, Non-myeloid_Cerebellum, SCAT)
moved at the ceiling of the arrangement space opposite Factor1's discovery
direction (p=1.00); Myeloid_Hippocampus was nearly as extreme (p=0.97);
the rest (Non-myeloid_Hippocampus, GAT, MAT, Bone) were non-significant.
Of the 2 incomplete analogues: Myeloid_Cerebellum was null (p=0.83);
Skeletal_Stem_Cells reached the smallest possible p at n=7 (p=0.0556, the
concordant direction) but its own more literal, complete counterpart
(Bone) was null, so this is noted, not treated as supportive.

Factor2 was also projected onto all 11 analogues as a **separate**,
equally-sized 9-complete-analogue BH family (never pooled with Factor1's,
and no post-hoc combined-brain test constructed after observing the
pattern): all 5 complete cerebrum analogues were directionally consistent
with a spaceflight-associated increase (2 nominal, p=0.0278 each), but none
survives BH correction (smallest q=0.125). Reported as an exploratory,
hypothesis-generating observation only (Supplementary Note 2), not a
finding of this manuscript.

**Combined conclusion:** Factor1 is a robust interorgan state within
OSD-457; an independent mission supports its BAT component specifically;
neither liver nor any of 9 prospectively mapped expanded-tissue analogues
supports cross-mission generalization of the full interorgan state. This
narrows, but does not invalidate, the original discovery finding.

## Files

`sample_manifest.csv`, `metadata_audit.csv`, `tissue_completeness.csv`,
`pseudobulk_qc.csv`, `pathway_gene_coverage.csv`, `factor1_mouse_scores.csv`,
`primary_exact_test.csv`, `sensitivity_tests.csv`,
`leave_one_mouse_out_bat.csv`, `technical_covariate_correlations.csv`,
`technical_covariate_correlations_extended.csv`,
`bat_score_residualized_vs_cell_yield_retest.csv`,
`pathway_contribution_bat.csv`, `leave_one_pathway_out_bat.csv`,
`downsampling_equal_cell_bat.csv`, `downsampling_equal_cell_and_umi_bat.csv`,
`bat_5factor_score_matrix.csv`, `bat_5factor_score_correlations.csv`,
`factor_specificity_controls.csv` (superseded for direction, see below),
`factor_specificity_discovery_aligned.csv`,
`pathway_weight_permutation_null_summary.csv`, `bat_pc1_analysis.csv`,
`expanded_tissue_pseudobulk_qc.csv`, `expanded_tissue_projection_results.csv`,
`expanded_tissue_per_animal_scores.csv`, `input_hash_manifest.json`,
`factor1_per_mouse_scores.png`. Superseded/invalid intermediate outputs are
in `superseded/`, each labeled with why it was replaced.
