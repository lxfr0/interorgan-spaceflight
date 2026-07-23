# Spaceflight Rewires Inter-Organ Coordination in a Paired Multi-Tissue Mouse Atlas

A Cell Systems/Nature Communications-oriented project asking whether
spaceflight reorganizes **coordination among organs**, not just whether
individual tissues change. **Read [`PROJECT_PROTOCOL.md`](PROJECT_PROTOCOL.md)
first** — it is the frozen preregistration (question, tissues, models,
permutation scheme, validation rules, stopping rules) and takes
precedence over anything below if they disagree.
[`NOVELTY_MATRIX.md`](NOVELTY_MATRIX.md) explains why this project does
not repeat prior findings, including this session's own earlier drafts.

**Scope note on `workflows/run_pipeline.py`:** that runner only covers
Phases 1-11 of the ground-state/dysregulation-score pipeline described in
the Status section below, which did **not** become the manuscript (Gate
4B not passed; retained as a methods-robustness case study, not a
biology claim). The manuscript now in `paper/` reports the later,
separate MOFA+-based Discovery Project analysis (`src/state_experiment1_matrix.py`
through `state_experiment36_loto_multiseed.py`, plus `mouse_scrna_*.py`
and `human_*.py` for the single-cell and human-validation arms), which
has no single unified runner yet -- each script is run standalone. This
is a known reproducibility gap, not an oversight in this note.

## Current status (read this first)

- **The manuscript** (`paper/`) reports the MOFA+-based Discovery
  Project (`src/state_experiment1_matrix.py` onward, plus
  `mouse_scrna_*.py` and `human_*.py`), not the Phase 1-11
  ground-state/dysregulation-score pipeline below. That earlier pipeline
  is historical: Gate 4B did not pass, and it is retained only as a
  methods-robustness case study (see "Status (2026-07-19)" below for the
  full account), not as a biology claim feeding the manuscript.
- **Independent replication in GSE295428/OSD-904-916 is not blocked by
  data availability.** An earlier pass wrongly concluded it was (miRNA-
  dominated ISA sheets, no bone tissue) based on querying only 13
  hardcoded OSD IDs via OSDR's ISA API (`src/phase10_independent_validation.py`).
  A direct check of the GEO deposit (GSE295428) found scRNA-seq-only
  data, 229 samples, 28 organs/tissues including bone/marrow, and ready
  processed matrices. See `phase10_independent_validation.py`'s
  docstring and `PROJECT_PROTOCOL.md`'s 2026-07-21 addendum for the full
  correction. The validation pipeline itself (freeze OSD-457's Factor 1
  signature, project without refitting, animal-level pseudobulk) is
  still not built -- that part of the earlier status was accurate.
- **For every other correction made to the manuscript's statistics,
  figures, and language, `PROJECT_PROTOCOL.md`'s dated addenda are the
  authoritative, chronological log** -- read newest-first; an addendum
  can supersede an earlier one (as happened with the PBMC-pseudobulk
  replication-unit claim, corrected 2026-07-21 after being wrongly
  "fixed" on 2026-07-20).

Everything below this point, starting with "2026-07-19 reframing," is
the chronological project log and is **not** guaranteed to reflect
current status on its own -- check the addenda above first.

**2026-07-19 reframing:** the question moved again, from "does
inter-organ network *topology* change" to "does a reproducible
whole-organism molecular *state* exist, and which organ drives it" (the
"Discovery Project: Spaceflight-Induced Organismal State Transition"
plan). Reused this repo's existing data/QC/pathway-scoring work rather
than starting over — see "Discovery Project Experiments 1-3" below.

**New, standalone repository** — not appended to `../NASAOrganCordinationProject`
(that repo's direction changed twice in the same session and was left
as-is; nothing here depends on its code or results, though generic
infrastructure — metadata parsing, gene-ID mapping, bootstrap/permutation
helpers — was copied over, not reinvented).

## Setup

```
pip install -r requirements.txt
```

## Get the data

```
python src/download_osdr.py 457
```

Copies OSD-457's raw counts/metadata from `../NASAImmuneProject`'s
existing cache instead of re-pulling ~6.5GB from OSDR (falls back to a
fresh download if that cache isn't present).

## Run the pipeline, phase by phase

```
python workflows/run_pipeline.py --phase 1     # QC audit + tissue eligibility
python workflows/run_pipeline.py --phase 2     # confirmatory + secondary pathway scores (dual method)
python workflows/run_pipeline.py --phase 3     # baseline mean-response atlas (not the headline)
python workflows/run_pipeline.py --phase 4     # THE pilot gate: ground-state model + dysregulation score
python workflows/run_pipeline.py --phase 5     # global differential-network test (only if Phase 4 passes)
python workflows/run_pipeline.py --phase 6     # four prespecified axes (only if Phase 5 passes)
python workflows/run_pipeline.py --phase 7     # systemic factors
python workflows/run_pipeline.py --phase 9     # freeze the discovery signature
python workflows/run_pipeline.py --phase 10    # OSD-904-916 metadata audit (validation tests not yet built)
```

Phase 8 (phenotype anchoring) refuses to run — see Status below.

## Status (2026-07-19)

**Phase 0** — protocol and novelty matrix frozen. Data copied from the
sibling immune-project cache and verified: 24 mice, 12 WT/12 Nrf2KO,
12 flight/12 ground, balanced 6/6/6/6.

**Phase 1 (QC audit)** — run for real. Liver and brown adipose tissue
show a flight-correlated mapping-rate/duplication shift (BH-FDR q<0.05).
Initially over-claimed this as a "confirmed" processing-batch effect
based on GSM submission-ID ordering; corrected after checking GEO/SRA
metadata directly — a flight and a ground sample from the flagged
tissues have **identical submission dates and near-identical SRA publish
timestamps**, which does not corroborate a batch split, and no run/lane/
flowcell/date field exists anywhere in this deposit to settle the
question either way. Current, calibrated status: **a real,
statistically-detected flight-correlated QC shift of undetermined
origin** — not confirmed technical, not confirmed biological. See
PROJECT_PROTOCOL.md's addenda for the full correction and the Phase 4
sensitivity work this motivated.

**Phase 2 (pathway scoring)** — run for real across all 8 tissues (6
primary, full 24-mouse coverage; 2 extended, 12/24). 23 confirmatory
nodes frozen (`config/confirmatory_nodes.json`); 22 of 23 scored
successfully (`liver_lipid_metabolism` dropped by the ssGSEA/rank
min-gene-overlap filter after mouse-symbol mapping — not yet
investigated further). 34 of 36 secondary-atlas programs scored. Mean
(ssGSEA) vs. rank (singscore-style) score concordance: r≈0.90 — the two
methods agree well, satisfying the protocol's score-method-independence
requirement.

**Phase 3 (baseline mean-response atlas)** — run for real. 11 of 56
programs show a mean flight effect at q<0.05. This is context for Phase
4-6, not a headline in itself. Note: the LRT term-testing had to be
corrected mid-session — testing a 2-way interaction while a 3-way
interaction containing it is still in the model gives a spurious
df_diff=0 (verified: identical k_fe in both "full" and "reduced"
formulas), so each term is now tested against the appropriately
lower-order reference model instead of the single top-level model.

**Phase 4 (the pilot gate) — Gate 4A passed cleanly, Gate 4B does not.**
Two real bugs were found and fixed en route: (1) Phase 2's score-matrix
rows were missing genotype/flight labels entirely (patched retroactively);
(2) `RidgeCV`'s default R² scoring is undefined for a 1-sample
leave-one-out fold, silently producing NaN scores on every fit — fixed
by switching to MSE scoring and fixing each node's ridge alpha once from
the true ground mice (a ~20-50x speedup, documented as a deliberate
simplification, not silent leakage).

- **Gate 4A (statistical): PASSED.** 2000-permutation p<0.0005 (observed
  0.317 exceeded every null permutation, max null 0.238), bootstrap
  stability 1.00, leave-one-mouse-out 1.00, leave-one-node-out 1.00,
  alternative shrinkage-covariance method agrees (r=0.97).
- **Gate 4B (technical identifiability): MIXED, does not cleanly pass.**
  Mean-shift residualization and a QC-PC1 covariate both argue the
  signal isn't a trivial mean-shift or QC artifact (effect *strengthens*
  under mean-shift removal, p=0.002; flight's coefficient on D doesn't
  attenuate when adjusting for QC, p=0.67 for QC's own term). But
  excluding brown adipose tissue (BAT) nodes alone drops the result to
  non-significance (p=0.144), and restricting to only the tissues that
  passed Phase 1's QC audit cleanly (no Liver, no BAT) gives p=0.070 —
  borderline, not significant. BAT is one of the two QC-flagged tissues.
  **This project does not currently claim a validated biological finding
  and does not advance to Phase 6** — see PROJECT_PROTOCOL.md's Gate
  4A/4B/4C addendum for the full table and reasoning.
- **Gate 4C (external validation): not attempted** — blocked on Phase 10.

**Phase 5 (global network test) — ran, came back null.** T_Sigma=2.81,
permutation p=0.74. Reported as a null result on covariance/topology
specifically (with n=12/group and 22 nodes, a sparse change could be
missed by a heavily-shrunk-covariance Frobenius test — not power-checked
yet), not as evidence against any effect existing anywhere.

**Bounded BAT investigation (Path A, 2026-07-19)** — per explicit
instruction, one bounded technical/diagnostic follow-up on brown adipose
tissue (BAT), nothing broader. Three real analyses
(`src/bat_technical_audit.py`, `bat_node_contribution.py`,
`bat_only_comparison.py`):
1. **Comprehensive QC sweep** (52 variables, not the original 7): BAT
   has **13 flagged** (q<0.05) vs. **0/48 in Spleen** (clean comparison).
   The flagged set spans duplication *and* gene-body positional read
   distribution (5'/3' UTR, TSS/TES-proximal, intergenic fractions) — a
   pattern classically associated with RNA degradation, not an isolated
   metric.
2. **Per-node diagnostics**: the BAT signal is concentrated almost
   entirely in one node, `brown_adipose_mitochondrial_respiration`
   (23.8x flight/ground contribution ratio, r=0.88 with BAT's own QC
   composite — the strongest QC correlation of any node).
   `brown_adipose_thermogenesis` shows no flight effect and no QC
   correlation — it's clean. **Also found a real design flaw**: two of
   the 4 "BAT nodes" (`brown_adipose_oxidative_metabolism` and
   `brown_adipose_mitochondrial_metabolism`) were assigned the identical
   gene set in `config/confirmatory_nodes.json` — one measurement under
   two names, not independent evidence. Flagged, not retroactively fixed
   (would change already-reported numbers).
3. **BAT-only comparison**: BAT's nodes alone reproduce a significant
   dysregulation effect with no other tissue's data, consistent with
   "removing BAT alone collapses the full result."

**Net effect of the bounded investigation: it did not rescue the
biological interpretation — all three lines of evidence point toward a
technical rather than biological origin for the BAT-driven signal.**
Per PROJECT_PROTOCOL.md's updated addendum, **Gate 4B is not passed**,
and this project's recommended status is to retain the whole Phase 4/5
exercise as a **methods-robustness case study** (a highly stable,
statistically overwhelming multivariate result that does not survive a
focused technical audit), not to continue pursuing it as biology, unless
real batch metadata surfaces from outside OSDR or an independent mission
reproduces the same BAT-specific signature.

**Phase 6, 7** — implemented but **not run**, per the Gate 4B outcome
above: PROJECT_PROTOCOL.md's own sequencing rule (no edge/axis
interpretation before the technical-identifiability question is
resolved) blocks this, not a technical limitation.

**Phase 8 (phenotype anchoring)** — blocked, honestly: needs a
prespecified, animal-linked phenotype table not yet acquired. Refuses to
run rather than fabricate.

**Phase 9 (freeze signature)** — implemented; assembles whatever Phase
4-7 outputs exist and reports what's missing, rather than pretending
things are frozen before they're real.

**Phase 10 (independent validation)** — **correction, 2026-07-21**: an
earlier version of this status (from the original OSDR ISA-sheet audit,
13 tissues, 749 sample rows, 3 arms) concluded those ISA sheets were
"dominated by miRNA-seq, not scRNA-seq" and treated validation as
blocked on that basis. A direct check of the GEO deposit itself
(GSE295428) contradicts that: GSE295428 is scRNA-seq only ("Expression
profiling by high throughput sequencing"), 229 samples, 28 organs/
tissues, 2 age groups (3- and 8-month), spaceflight (40 d ISS) vs.
Earth-housed control, 4 mice/condition, with raw MTX/TSV matrix files
in `GSE295428_RAW.tar` (3.7 GB) and an SRA Run Selector link for reads.
It is not blocked by a data-availability problem. It does carry a real,
documented complication: an April 2026 sample-annotation erratum
reassigned tissue/age/treatment labels to "unknown" for an affected
subset (raw/processed data unchanged) -- any validation analysis must
exclude those samples explicitly, not silently keep them. Why the
original ISA-sheet audit read this dataset as miRNA-dominated (a
broader OSDR-side bundle including a separate miRNA-seq assay from the
same mission, vs. GSE295428's own scRNA-seq-only deposit; or simply an
error in that audit) has not been traced yet. The validation test
functions themselves (freeze the OSD-457 Factor 1 signature, project
without refitting into GSE295428, animal x tissue pseudobulk, primary
flight-vs-Earth-control contrast, exclude "unknown"-labeled samples,
report the exclusion) are still not built -- that is genuinely open
work, just not blocked the way the prior note claimed.

**Reproducibility (Phase 11)** — `Dockerfile`, `environment.yml`,
`renv.lock` are placeholder stubs only, explicitly marked as such in
their own comments. Not validated; do not treat as a working build yet.

## Discovery Project Experiments 1-3 (2026-07-19 reframing)

Real results, reusing existing data/scoring — see PROJECT_PROTOCOL.md's
matching addendum for full detail and reasoning.

1. **Organismal State Matrix** — 24 mice x 272 (tissue, program)
   features, reassembled from the existing secondary-atlas scores.
   `results/state_matrix/organismal_state_matrix.csv`.
2. **Does the state exist?** — PCA (not MOFA+/autoencoder/NMF, same
   small-n reasoning as elsewhere in this project) on the 6 primary
   tissues. **Flight and ground mice separate significantly: permutation
   p<0.0005.** Reassuringly, PC1/PC2 are **not** BAT-dominated (Temporal
   Bone and Liver lead PC1; Temporal Bone/BAT/Spleen lead PC2) — a
   broader signal than Phase 4's BAT-concentrated result.
3. **Which organ drives it?** — non-circular design (each tissue
   predicts a "rest-of-body" state built from the *other* 5 tissues).
   **Liver is the only tissue with positive predictive R² (0.42); BAT is
   the worst (R²=-0.40)** — the opposite of the plan's assumption that
   BAT might be central.

**Important caution, checked immediately:** Liver was the *other* tissue
flagged in the original Phase 1 QC screen (alongside BAT). Running the
same comprehensive QC sweep on Liver found **9 of 51 variables flagged
(q<0.05) vs. 0/48 in Spleen** — a different specific pattern than BAT
(strandedness/GC-content vs. BAT's degradation-like signature), but the
same *kind* of finding. **Across two independent analyses, the "winning"
tissue is exactly the tissue independently flagged for technical QC
anomalies** (BAT for the Phase 4 dysregulation score, Liver for the
Experiment 3 organ-driver ranking), while QC-clean tissues consistently
underperform. That convergence is itself diagnostic — it's the pattern
you'd expect from a shared technical confound, not two coincidentally
central organs. **Liver's "driver" status should get the same scrutiny
BAT already got, not be treated as a clean new lead.**

## Decisive result: the organismal state is real (2026-07-19, continued)

Per explicit instruction, ran the fork-in-the-road experiment: does
Experiment 2's flight/ground separation survive removing BAT and Liver,
the way Phase 4's dysregulation score did *not*?

**Yes.** `src/state_experiment4_tissue_robustness.py`: the signal
survives removing any single tissue (all p≤0.0035), and survives
removing **both** BAT and Liver together — using only the 4 tissues
with zero QC flags (Spleen, Cerebrum, Temporal Bone, White adipose), the
flight/ground separation is still significant (**p=0.0075**, effect size
5.55 vs. the full 6-tissue baseline's 9.12). **This is Outcome 1 from
the decision framework this was run to resolve: a true organismal state,
not a QC artifact** — a materially different and more encouraging result
than Phase 4's BAT-dependent score, which should not be conflated with
it.

Follow-up (`src/state_experiment5_clean_drivers.py`): re-ran the
organ-driver ranking with BAT and Liver excluded entirely (not just
flagged) from both target and candidates. **No single clean tissue
emerges as a driver** — all four LOMO R² are negative. Read together:
the state itself is real and robust, but by this linear (ElasticNet)
framework it doesn't have one clean "master organ" — it looks genuinely
distributed across the clean tissues rather than concentrated in one.
Not "no discovery," but "no single-organ story" is the current honest
description. A joint multi-tissue method (PLS/CCA) might still find a
driver where single-tissue prediction didn't — untested.

**Bottom line for this thread: don't abandon the organismal-state
discovery.** BAT and Liver's QC caveats stay attached to the specific
analyses that depend on them (Phase 4's score, Experiment 3's ranking),
but they don't undermine the broader, now-validated multi-tissue
state-separation result.

## QC-aware residualization recovers a richer driver picture (2026-07-19, continued)

Rather than excluding BAT/Liver outright, built a per-tissue QC-PC1 (from
the 7 core QC variables) and regressed it out of every program score
before rebuilding the state matrix
(`src/state_experiment6_qc_residualization.py`,
`state_experiment7_qc_corrected_rerun.py`). Results, materially
different from both the raw and BAT/Liver-excluded analyses:

- State separation stays highly significant (p=0.0005, effect size
  7.14 — between the raw baseline's 9.12 and the excluded-tissue
  result's 5.55, exactly as expected from partial signal recovery).
- PC1/PC2 tissue-variance shares are now evenly spread across all 6
  tissues, no single one dominating.
- **Liver remains the top driver (R²=0.246, down from 0.42 raw but
  still clearly positive)** — a real signal, partially but not entirely
  QC-confounded. **BAT flips from the worst raw predictor (R²=−0.40) to
  a positive one (R²=0.153)**, on par with Temporal Bone (0.153) and
  White adipose (0.140). Spleen (0.011) and Cerebrum (−0.143) are not
  supported as drivers either way.

**A four-tissue driver picture (Liver, Temporal Bone, BAT, White
adipose) is now the most defensible candidate set** — replacing both
"Liver alone" and "no driver." Caveat: this correction used only the
original 7 QC variables, not each tissue's full comprehensively-flagged
set (13 for BAT, 9 for Liver, including the specific degradation/
strandedness signatures found earlier) — a correction built from those
would likely refine this further and is the natural next step before
treating this four-tissue set as settled.

## Phase 5: MOFA+ latent factor discovery (2026-07-19, continued)

Real MOFA+ (`mofapy2`, `src/state_experiment8_mofa.py`), not plain PCA —
each tissue is its own view with its own scale/noise model, on the
QC-corrected 6-tissue matrix, 5 factors requested (ARD/spike-slab priors
give built-in regularization appropriate for n=24).

**Factor1 (p=0.006) and Factor2 (p=0.008) both separate flight from
ground significantly** (within-genotype permutation test per factor,
`src/state_experiment9_mofa_interpret.py`) — two real axes, not one,
echoing Experiment 2's PC1/PC2.

**Factor1's biology is broadly distributed**, not one pathway family:
~29% metabolic (lipid synthesis, mitochondrial respiration, fatty-acid
oxidation, glycolysis), ~19% immune (interferon, inflammatory
signaling), ~28% stress/repair (tissue repair, DNA-damage response,
apoptosis), plus bone/mineral (7%) and ECM (4%).

**Factor1's tissue composition is led by Spleen (44%) and BAT (30%),
with Liver (19%) also contributing.** The encouraging detail: **Spleen
is one of the two tissues that never flagged in any QC audit** — the
strongest flight-separating factor is not solely propped up by the
QC-flagged tissues.

**Adaptation State Score**: Factor1, oriented so higher = more
flight-like, is **100% bootstrap direction-stable** (1000 stratified
resamples). Full tables in `results/state_matrix/experiment9_*.csv`.

**Where this leaves things:** PCA, tissue-robustness, QC-correction, and
now MOFA+ all converge on a real, distributed, not-purely-QC-driven
signal spanning metabolic/immune/stress-repair programs, led by spleen
and adipose tissue. Remaining before publication-grade: mechanistic
interpretation of Factor2 too, cell-level resolution (needs single-cell
data not yet pulled), and independent/human validation (still blocked
on OSD-904-916's mRNA arm; OSD-420/690/402/403 and Inspiration4/Twins
data not yet acquired).

## NMF and Sparse PCA: convergence, then a specific hypothesis (2026-07-19, continued)

Ran the two remaining discovery methods on the same QC-corrected matrix
as MOFA+, for direct comparability across all four.

**NMF** (`src/state_experiment10_nmf.py`) — fixed the non-negativity
issue that got it skipped earlier (min-shift each feature by its own
minimum, preserving all relative structure) rather than skipping it
again. **NMF1 (p=0.023) and NMF2 (p=0.0095) both separate flight from
ground**, and NMF2 lands on the same broad, multi-tissue/multi-category
picture as PCA and MOFA+ — a third independent method, same conclusion.

**Sparse PCA** (`src/state_experiment11_sparse_pca.py`), asked
specifically for the *minimal* feature set: alpha chosen (before looking
at results) as the smallest value keeping ≤15 nonzero features per
component. **SPC1 separates flight from ground very strongly (p=0.0005,
effect size −2.96)** — the strongest single-component result of any
method. Its 11-feature minimal set is genuinely coherent: **6 features
are cholesterol biosynthesis/homeostasis, spread across Liver, both
adipose depots, and Spleen**, plus interferon response in Liver and
inflammatory/neuroinflammatory signaling in White adipose.

**Put together: the broad discovery methods (PCA/MOFA+/NMF) agree the
signal is distributed, not concentrated in one organ. Sparse PCA, asked
for the minimal explanation, converges on a specific, concrete
hypothesis: cross-tissue cholesterol metabolism coordination linked to
an interferon/inflammatory component** — a much more mechanistically
actionable candidate than "a distributed state," and a natural target
for the next mechanistic-interpretation step.

## Factor2/3 interpretation and full score validation (2026-07-19, continued)

**Factor2 (significant, p=0.008/0.0125): dominated by White Adipose
Tissue (65%), Liver (26%) also contributing.** Reads as a WAT-centered
inflammatory/interferon axis (microglial activation, TNF-alpha/NF-kB,
interferon gamma/alpha, ROS pathway) counterposed against WAT's own
cholesterol/mitochondrial programs — biologically distinct from
Factor1's broader metabolic signature. **Checked for genotype
dependence and found none once tested properly**: raw group means
looked genotype-split, but a formal `factor ~ genotype*flight` test
gives p=0.366 (genotype) and p=0.647 (interaction) — neither
significant, for any factor. Per this project's own rule, **Factor2 is
not called Nrf2-dependent**.

**Factor3 (marginal, p=0.065, not significant — reported for
completeness only): dominated by Temporal Bone (90%)**, with loadings
spanning neuroinflammatory stress, interferon, apoptosis, ECM, and
bone/mineral homeostasis (RUNX2) specifically — if significant, this
would read as a bone-linked stress/immune axis, matching the plan's
"neuro-skeletal" hypothesis. Not claimed as a finding at p=0.065.

**Adaptation State Score, validated properly**: went beyond the earlier
bootstrap to a **true leave-one-mouse-out refit** — MOFA+ refit 24
times, once per held-out mouse, with factor-matching to handle the
identifiability problem this creates. **100% direction-stability**
across all 24 refits, and the matched factor is Factor1 itself in 22 of
24 cases (mean match correlation 0.96) — a stronger validation than
resampling already-fit scores, since it shows the *factor itself*
reliably re-emerges from independent data subsets.

**Predictability, reported honestly**: leave-one-mouse-out logistic
regression on the score alone gives **62.5% accuracy, AUC=0.72** — real,
above-chance, but modest at the individual-mouse level. This is
consistent with a robust *group*-level separation (what every
permutation test here has actually tested) not translating into strong
single-mouse classification.

## Candidate regulator analysis: HIF1A stands out (2026-07-19, continued)

Not a full DoRothEA/PROGENy/VIPER pipeline (a substantial undertaking on
its own) — a declared, targeted substitute: scored each of 5 candidate
regulators' **mouse** target genes (TRRUST via Enrichr) with the same
ssGSEA machinery used everywhere else in this project, per tissue,
correlated against Factor1/Factor2 (`src/state_experiment14_regulators.py`).

**HIF1A is the clear standout: negatively correlated with Factor1 across
nearly every tissue** — Spleen r=−0.81, brown adipose r=−0.74, white
adipose r=−0.68, Liver r=−0.52, Temporal Bone r=−0.44. No other
candidate (NRF2, PPAR, FOXO, NF-kB) shows this level of cross-tissue
consistency. Reads as: HIF1A-target activity is broadly lower wherever
the Adaptation State Score is elevated (flight mice), across most of
the tissue panel — a specific, mechanistically plausible candidate
(HIF1A governs oxygen-sensing/metabolic adaptation, directly relevant to
spaceflight), though this is a correlational proxy association, not a
validated causal regulator call. Factor2's regulator picture is more
tissue-specific and mixed, consistent with it being a more localized
WAT/inflammation axis rather than one dominant regulator's story.

## Strengthening the HIF1A mechanism (2026-07-19, continued)

Three follow-up analyses, per explicit instruction, each independently
converging on the same conclusion.

**Directionality**: spaceflight *increases* HIF1A activity in most
tissues (Spleen p=0.0005, BAT p=0.019, WAT p=0.026). Resolved a sign
mix-up first: Experiment 14's negative correlations used raw Factor1
(lower in flight, an arbitrary MOFA orientation); against the
sign-corrected Adaptation State Score, HIF1A correlates *positively*
across the same tissues — fully consistent once you track the sign, not
a contradiction. Clean statement: spaceflight increases both the
Adaptation State Score and HIF1A activity together.

**Expanded regulator panel** (5→13 candidates: added HIF2A, PGC1A,
SREBF1/2, PPARA/PPARG individually, ATF4, XBP1, STAT1, IRF7): **HIF1A
remains the clear strongest** (mean |r|=0.575 across 6 tissues, ~46%
above the runner-up PPARA at 0.394, and ~2.5x its own paralog HIF2A at
0.233) — it stands apart from the broader hypoxia/metabolic regulator
family it belongs to, not just correlated among several similar ones.

**Gene-level enrichment** (real GSEA on individually-correlated genes,
not pathway-score correlation — independent Hallmark gene sets never
used to build any score in this project): **Hallmark Hypoxia is
significantly enriched in all 6 tissues** (NES 1.58–2.49, FDR q<0.024
everywhere) — the single most cross-tissue-universal result in this
entire project, more consistent even than HIF1A's own direct targets
(significant in 3 of 6: Spleen, Liver, BAT — the same three tissues
with the clearest flight-driven HIF1A increase). Glycolysis is
restricted to Spleen/Liver. Angiogenesis is genuinely split by tissue
— positive in metabolic/immune organs (BAT, Spleen), negative in
neural/skeletal ones (Cerebrum, Temporal Bone) — flagged as an
interesting open question, not yet explained.

**This is now the best-supported specific mechanism in the whole
project**: a broadly distributed hypoxia-response transcriptional
signature tracks the Adaptation State Score almost everywhere, with
HIF1A's own targets and activity concentrated in a consistent tissue
subset. Still correlational, not causal or perturbation-tested — but
three independent analytical approaches (score correlation,
directionality, gene-level GSEA) now agree.

## Factor2 completed, Factor3 dropped, Factor4/5 characterized (2026-07-19, continued)

Built a proper permutation battery testing flight, genotype, and
genotype×flight interaction for all 5 MOFA factors:

| Factor | Flight p | Genotype p | Interaction p |
|---|---|---|---|
| Factor1 | **0.006** | 0.641 | 0.576 |
| Factor2 | **0.0085** | 0.082 | 0.700 |
| Factor3 | 0.0685 | 0.350 | 0.328 |
| Factor4 | 0.762 | **0.032** | 0.115 |
| Factor5 | 0.629 | **0.021** | 0.278 |

**Factor2: closed out.** Flight-associated, genotype a non-significant
trend only. STAT1 in white adipose alone is the strongest single
regulator correlate (r=−0.78) — the canonical interferon-response
factor, matching Factor2's own character. 100% bootstrap/LOMO stability.

**Factor3: dropped.** Doesn't pass flight, genotype, or interaction
tests — despite interesting Temporal-Bone/bone-mineral loadings, it
isn't tied to any experimental variable. Per instruction, not pursued
further.

**Factor4 and Factor5: characterized instead — both genuinely new,
genotype-specific findings, distinct from the flight-associated
Factor1/2:**

- **Factor4 (87% Brown Adipose Tissue)**: elevated interferon/
  inflammatory signaling (interferon γ/α, TNF-α/NF-κB, microglial
  activation) specifically in Nrf2KO mice — the expected direction,
  since NRF2 normally suppresses inflammatory programs. Top regulator
  correlate is NF-κB in BAT (r=0.59); NRF2 itself is only moderate and
  inconsistent across tissues — reported honestly, not oversold as a
  clean single-regulator story. 99.9% bootstrap, 100% LOMO stability.
- **Factor5 (88% Temporal Bone)**: dominated by bone/mineral
  homeostasis (69% of variance) — RUNX2/osteoblast-differentiation
  programs elevated in Nrf2KO, alongside *lower* Reactive-Oxygen-
  Species-Pathway gene expression (mechanistically sensible, since that
  gene set substantially overlaps NRF2's own antioxidant targets).
  NRF2 itself correlates strongest in Liver (r=−0.40), directionally
  right but not in the dominant tissue. 99.8% bootstrap, 100% LOMO.

**Together: Nrf2 genetic background creates a distinct, robust,
tissue-localized baseline signature — BAT-immune (Factor4) and
Temporal-Bone-skeletal (Factor5) — entirely independent of the flight
response captured in Factor1/2.** This is the plan's "Outcome B,"
found in Factor4/5 rather than Factor3.

## Does Nrf2 modify the flight response? No — at every level tested (2026-07-19, continued)

Five analyses (formal interaction models with effect sizes/CIs, reaction
norm plots, pathway-level tests reusing already-scored data, two
specific tissue-level tests, and a scenario classification) all point
the same way.

**No significant genotype×flight interaction anywhere**: Factor1
p=0.576, Factor2 p=0.700 (factor-level, permutation-tested). Reaction
norm plots ([`figures/reaction_norms_factor1_2_4_5.png`](figures/reaction_norms_factor1_2_4_5.png))
show Factor1's lines visibly parallel; Factor2's show a slight visual
convergence that doesn't hold up statistically.

**Pathway-level check (66 tests: 6 Factor1-biology pathways × 6 tissues,
5 Factor2-biology pathways × 6 tissues), reusing scores already computed
in this project** (only Hallmark Hypoxia needed fresh scoring): 3 tests
looked significant uncorrected (all in Liver — Hypoxia, Glycolysis,
NF-kB pathway), but **none survive BH-FDR correction** (min q=0.26 and
0.19 in the two families). With 66 uncorrected tests, ~3.3 false
positives are expected by chance alone — this is exactly that, not a
real Liver-specific effect, and is reported as checked-and-ruled-out
rather than glossed over. The two specifically requested tissue tests
(STAT1 in White Adipose, NF-kB targets in Brown Adipose) both show
non-significant interactions too; NF-kB in BAT does show a significant
**flight** main effect (p=0.0037) regardless of genotype.

**Classification: Scenario 1 (Nrf2-independent adaptation) for both
Factor1 and Factor2.** The HIF1A/hypoxia-linked metabolic response and
the WAT/STAT1-linked interferon response both occur in a flight-
dependent, genotype-independent way, at every level tested. Scenario 2
(Nrf2 buffers the inflammatory response) is *not* supported, despite
being plausible a priori. Scenario 3 (Nrf2 required for adaptation) is
not supported at all. The real Nrf2-dependent findings in this project
remain exactly where already established — Factor4/5's own baseline
signature — not a modifier of the flight response captured in Factor1/2.

## Phase 2 (regulatory analysis) completed; Phase 3 (Two-Axis Map) built (2026-07-19, continued)

**Phase 2**: added the 5 regulators from the user's list not already in
the 13-regulator panel — LXR, IRF1, STAT2, IRF9, CEBPB (LXR scored as
NR1H3/LXR-alpha only, since NR1H3/LXR-beta has no TRRUST entry in either
species; STAT2/IRF9 ortholog-matched from human, same convention used
for HSF1 earlier).

**Final 18-regulator ranking**:
- **Factor1** — HIF1A (0.575) remains the single strongest regulator
  across *every* category (metabolic: PPARA 0.394 best; stress: HIF1A
  0.575; immune: NF-κB 0.234 best) — confirmed again against the
  complete requested panel.
- **Factor2** — interferon category: **STAT1 (0.348), STAT2 (0.250),
  and IRF9 (0.247) are the top three** — these three specifically form
  the canonical **ISGF3 complex**, the actual STAT1-STAT2-IRF9
  heterotrimer that drives type-I interferon signaling. An unprompted
  biological coherence check: the panel recovered the textbook-correct
  complex, not an arbitrary top-3. Adipose inflammation: NF-κB (0.373)
  leads.

**Phase 3 — Two-Axis Adaptation Map**
([`figures/two_axis_adaptation_map.png`](figures/two_axis_adaptation_map.png)):
Factor1 (x) vs. Factor2 (y) per mouse, colored by flight, shaped by
genotype. **Ground and flight mice separate visibly along Factor1; WT
and Nrf2KO do not form distinct sub-clusters within either flight
group** — a direct visual match to the already-established statistical
finding of no genotype interaction, not built to show a divergence the
numbers didn't support.

**Phase 4 (single-cell) and Phase 5 (human translation) remain
genuinely blocked** — no scRNA-seq or human dataset has been acquired
into this repo.

## HIF1A x cholesterol/lipid remodeling link tested (2026-07-19, continued)

Asked directly: does HIF1A explain the cholesterol signature (Sparse
PCA's SPC1, dominated by Liver/BAT/WAT cholesterol programs)?
([`src/state_experiment30_hif1a_cholesterol.py`](src/state_experiment30_hif1a_cholesterol.py),
[`figures/hif1a_cholesterol_network.png`](figures/hif1a_cholesterol_network.png))

- **Score correlations**: HIF1A has the highest mean |r| overall (0.407,
  across 18 tissue/program combinations), but its strongest hits are
  *cross-tissue* (Spleen/WAT/BAT vs. the composite SPC1, r≈-0.72 to
  -0.79), not same-tissue with Liver's cholesterol programs. **SREBF2 is
  the one regulator with the expected same-tissue, positive relationship
  in Liver** (r=0.86–0.92) — the strongest single correlation found, and
  a clean positive control that the pipeline detects real TF-pathway
  relationships when they exist. **LXR, the other half of the requested
  SREBF2/LXR hypothesis, is the weakest regulator tested** (mean |r|=0.19).
- **Gene overlap**: HIF1A's 21 TRRUST target genes share **zero genes**
  with the 85-gene cholesterol program set, and zero in the triple
  overlap with Liver's top Factor1 genes. No evidence of a direct
  transcriptional path from HIF1A to sterol-biosynthesis genes.
- **Bottom line for this sub-analysis**: HIF1A's activity *co-varies*
  with the organism-wide cholesterol signature, but not through direct
  transcriptional control the way SREBF2 does — a materially weaker,
  more honest claim than "HIF1A drives cholesterol remodeling via
  SREBF2/LXR." Stated as such in the figure itself, not smoothed over.

## What connects HIF1A and cholesterol? mTORC1 identified as the bridge (2026-07-19, continued)

Direct follow-up: if HIF1A doesn't directly drive cholesterol genes,
what does coordinate the two programs?
([`src/state_experiment31_hif1a_cholesterol_bridge.py`](src/state_experiment31_hif1a_cholesterol_bridge.py),
[`figures/hif1a_cholesterol_bridge_network.png`](figures/hif1a_cholesterol_bridge_network.png))
Tested PPARA, FOXO, AMPK signaling, and mTORC1 signaling as candidate
intermediates.

- **mTORC1 signaling is the strongest bridge candidate**, especially in
  adipose tissue: it correlates with *both* HIF1A (r=-0.58 WAT, -0.50
  BAT) and the cholesterol axis (r=0.75–0.78 WAT, 0.59–0.67 BAT);
  controlling for it **shrinks the raw HIF1A-cholesterol correlation by
  25% (WAT) and 16% (BAT)**; and — the strongest piece of evidence —
  the Hallmark mTORC1 Signaling gene set **directly shares 20 of the 85
  cholesterol-program genes**, including nearly the whole core sterol-
  biosynthesis cascade (HMGCR, HMGCS1, SQLE, IDI1, DHCR7, DHCR24, LDLR).
- **AMPK signaling** is a secondary, BAT-specific candidate (24%
  mediation shrinkage there) but shares zero genes with either side —
  any bridging role is activity-level, not transcriptional.
- **PPARA** gives modest, uniform mediation across every tissue (6–11%
  shrinkage) but minimal gene overlap (2 genes). **FOXO is not
  supported** as a bridge (~0% mediation shrinkage).
- **Biological read, stated at the strength the data support**: this
  pattern — HIF1A up, mTORC1 signaling down, cholesterol program down —
  matches known biology (HIF1A/REDD1-TSC-mTORC1 inhibition under
  hypoxia; mTORC1-driven SREBP lipogenesis). It's module-score
  correlation and partial correlation on bulk data, not a causal
  mediation experiment — supports plausibility, doesn't prove it.

**Updated Figure 2 framing**: not "HIF1A → cholesterol," but "whole-
organism adaptation state → HIF1A axis + cholesterol axis, coordinated
via mTORC1" — the more defensible, and now better-supported, model.

## Tier 2: human astronaut validation (Inspiration4) (2026-07-19, continued)

Re-prioritized plan: mouse bulk discovery -> mouse single-cell mechanism
-> human validation, reordered by actual data accessibility. Ran the
human piece first since it didn't depend on the (large, still-
downloading) mouse scRNA data.
([`src/human_validation_inspiration4.py`](src/human_validation_inspiration4.py),
[`figures/human_validation_inspiration4_summary.png`](figures/human_validation_inspiration4_summary.png))

- **OSD-570 roadblock, resolved by inspection as planned**: no raw
  per-cell matrix publicly available, only Seurat differential-
  expression tables per PBMC cell type per flight comparison. Still
  directly answers the Factor2 question: **STAT1 is significantly up
  at R+1 vs. preflight in PBMC Pseudobulk, CD8+ T cells, and "Other T
  Cell"** (not in monocytes/DCs/NK/B cells/CD4+ T cells — a
  T-cell-weighted signal). STAT2 and IRF9 didn't clear Seurat's
  effect-size filter in any cell type (a filtering limitation, not
  evidence against them).
- **Factor1/HIF1A proxies (OSD-571 proteomics/metabolomics)**: HIF1A,
  EPAS1, VEGFA, EPO not detected in this ~1765-protein plasma panel (a
  real coverage gap). Of what was measured — LDHA/PGK1/lactate/
  cholesterol — signals are small and mostly don't survive FDR
  correction in this N=4 cohort; reported descriptively, not as
  confirmation.
- **Full interferon family + VEGF, longitudinal (OSD-575 Alamar panel,
  407 analytes, real per-sample data)**: IFNA/IFNB/IFNG/IFNW mostly
  trend down, not supporting sustained serum interferon elevation —
  a distinct observation from, not a contradiction of, the STAT1/PBMC
  finding (cell-intrinsic transcription doesn't require elevated
  circulating ligand). **VEGFD stands out: all 4/4 astronauts increased
  post-flight** (mean +0.98 log2FC, ~2-fold; Wilcoxon p=0.125, the
  strongest signal obtainable at N=4) — a hypoxia-inducible factor in
  the same family as HIF1A's target VEGFA, directionally consistent
  with a real human Factor1-like response.
- **Environment note**: upgrading scanpy for the mouse single-cell
  pipeline pulled in numpy 2.x; verified the entire existing bulk
  pipeline (pydeseq2, gseapy, mofapy2, sklearn, statsmodels) still
  works unchanged before proceeding.

## mTORC1 mechanistic architecture: four-part deep dive (2026-07-19, continued)

Direct test of whether mTORC1 is a genuine bridge or just another name
for HIF1A.
([`src/state_experiment32_mtorc1_mechanism.py`](src/state_experiment32_mtorc1_mechanism.py),
[`figures/mtorc1_mechanism_summary.png`](figures/mtorc1_mechanism_summary.png))

1. **mTORC1 vs. Factor1, all tissues**: strong in white adipose
   (r=0.66), brown adipose (r=0.57), Liver (r=0.42); null in Temporal
   Bone/Spleen/Cerebrum.
2. **Factor1 ~ HIF1A + mTORC1 + SREBF2 regression**: mTORC1 adds
   significant unique variance **only in white adipose tissue** (ΔR²=0.115,
   p=0.029); borderline in brown adipose/Temporal Bone; **essentially
   nothing in Liver** (ΔR²=0.002, p=0.77) once HIF1A+SREBF2 are already
   in the model. mTORC1 is a real but tissue-specific bridge, strongest
   in adipose tissue — not a universal HIF1A stand-in.
3. **Upstream regulators**: **TSC2 is the standout** — negatively
   correlated with mTORC1 signaling in **all 6 of 6 tissues** (mean
   |r|=0.58), exactly matching its textbook role as a direct mTORC1
   inhibitor. DDIT4/REDD1 tracks HIF1A as expected (mean |r|=0.34) but
   is a weaker mTORC1 correlate — plausibly because REDD1 acts
   post-translationally. RHEB is mixed-sign (mRNA level is a poor proxy
   for its GTP-loading-driven activity — a declared limitation).
4. **mTORC1 vs. immune axis**: connects to STAT1/NFkB/Factor2, but in a
   *complementary* tissue pattern to the metabolic bridge — strongest
   in Spleen, Liver, and Temporal Bone (immune/marrow-rich tissues)
   rather than adipose. Picture: mTORC1's role is tissue-context-
   dependent, touching whichever axis (metabolic or immune) dominates
   in that tissue.

**Claim stated at the strength the data support**: "mTORC1 emerges as a
candidate regulatory bridge linking HIF1A-associated stress adaptation
with SREBF2-driven cholesterol remodeling, tissue-specific (strongest
in adipose), plausibly extending to immune remodeling in immune-rich
tissues" — not "mTORC1 controls spaceflight adaptation." No
perturbation data exists here; everything is correlational/regression
on bulk module scores.

## Tier 1: mouse single-cell mapping (OSD-402/403) (2026-07-19, continued)

Which cells generate Factor1 and Factor2? Built a bone marrow scRNA
atlas from OSD-402 (femur) + OSD-403 (humerus), 16 mice, 168,245 QC-
passing cells, 46 Leiden clusters annotated to 10 populations via
declared marker panels.
([`src/mouse_scrna_atlas.py`](src/mouse_scrna_atlas.py),
[`src/mouse_scrna_factor_modules.py`](src/mouse_scrna_factor_modules.py),
[`figures/mouse_scrna_factor_module_by_celltype.png`](figures/mouse_scrna_factor_module_by_celltype.png),
[`figures/mouse_scrna_umap_factor_modules.png`](figures/mouse_scrna_umap_factor_modules.png))

- **Factor1 module (HIF1A/hypoxia/glycolysis/cholesterol) is highest in
  Neutrophils and Monocyte/Macrophages** — matching known
  immunometabolism biology (these are the most glycolysis-dependent,
  hypoxia-adapted immune cells; HIF1A is specifically required for
  neutrophil function in hypoxic marrow).
- **Factor2 module (STAT1/STAT2/IRF9/interferon) is highest in T
  cells** — and this **converges directly with the human OSD-570
  finding** (STAT1 significantly up in CD8+ T cells, not
  monocytes/DCs). T cells carrying the interferon signature in both an
  independent mouse dataset and an independent human dataset is a real
  cross-species consistency check, not something either analysis was
  built to produce.
- **Flight vs. ground, corrected for pseudoreplication**: naive
  cell-level comparisons (thousands of cells/group) showed apparent
  differences, but cells within a mouse aren't independent samples.
  Properly aggregated to N=16 mice (8 flight/8 ground) with a
  permutation test on the mouse-level means: **no cell type shows a
  significant flight effect for either module** (all p>0.46). The valid
  finding here is about **which cells carry each signature**, not
  whether spaceflight changes it within them — that needs more mice or
  a different design.
- **Declared limitation**: bone marrow has no hepatocytes/adipocytes,
  so it can't speak to Factor1's Liver/BAT/WAT-dominant loadings
  directly — only the immune/progenitor compartment.
- **Environment fixes along the way**: a broken tensorflow/numpy2
  import chain inside scanpy's UMAP connectivity path (scanpy fell back
  gracefully, verified by inspecting the saved embedding directly) and
  a marker-panel naming bug (forward slashes aren't valid HDF5 keys) —
  both documented in PROJECT_PROTOCOL.md for reproducibility.

## Deep human Factor1 validation: mixed, not a clean confirmation (2026-07-19, continued)

User priority: strengthen the human bridge for Factor1 specifically
(ranked above further mouse analysis). Four analyses reusing the exact
mouse Factor1/Factor2 gene modules.
([`src/human_factor1_deep_validation.py`](src/human_factor1_deep_validation.py),
[`figures/human_factor1_deep_validation_summary.png`](figures/human_factor1_deep_validation_summary.png))

- **Plasma proteomics GSEA (full 1765-protein panel)**: null — neither
  Factor1 nor Factor2 module is significantly enriched postflight.
- **PBMC snRNA, cell-type-resolved**: **Factor2 significantly down in
  myeloid cells** (p=0.015–0.023) — this *reinforces* the T-cell-
  specific interferon story (myeloid cells relatively down-shifted
  while T cells carry the signal, matching both the mouse finding and
  the earlier human STAT1-in-T-cells result). Factor1 in myeloid cells
  is only borderline (p=0.075) — the "Factor1 in myeloid cells"
  prediction is not clearly confirmed here.
- **Extended serum HIF1A-network proteins (EPO, GDF15, FGF21, FTH1,
  N=4)**: doesn't support simple activation. EPO has no clear
  direction. **GDF15 and FGF21 — both stress hormones that normally
  *increase* under metabolic stress — instead decrease in all 4/4
  astronauts.** A genuinely unexpected result, reported honestly rather
  than smoothed over.
- **Plasma metabolomics (full 655-metabolite panel)**: **cholesterol
  significantly up acutely** (adj.p=0.014) — the clearest, most
  FDR-robust piece of human Factor1 evidence found. **Pyruvate
  significantly down** in two comparisons (adj.p=0.007, 0.038) — a
  real signal, but ambiguous for a "glycolysis increased" reading.

**Honest bottom line**: the **cholesterol/lipid remodeling component of
Factor1 has the clearest human support**; the **HIF1A/glycolysis
component does not replicate cleanly** at N=4 and shows some
directionally unexpected findings (GDF15, FGF21 down). The correct
statement is "the lipid axis of Factor1 shows the strongest evidence of
human translation; the hypoxia/glycolysis axis does not confirm cleanly
at this sample size and warrants follow-up" — not "Factor1 is conserved
in humans."

## Three remaining "nice to have" items completed: OSD-569 whole blood, OSD-574 skin, master table (2026-07-20)

([`src/human_osd569_longread_validation.py`](src/human_osd569_longread_validation.py),
[`src/human_osd574_spatial_validation.py`](src/human_osd574_spatial_validation.py),
[`src/human_master_validation_table.py`](src/human_master_validation_table.py),
[`figures/human_master_cross_dataset_validation.png`](figures/human_master_cross_dataset_validation.png))

- **OSD-569 whole blood, direct long-read RNA-seq**: found genuine
  per-sample gene counts sitting unused in a file previously mined only
  for its CBC sheet. Mapped ENSEMBL IDs to symbols (fresh BioMart
  query), scored Factor1/Factor2 by ssGSEA directly on human per-sample
  data — the most literal version of "apply the mouse signature to
  human samples" done in this project. **Result: null for both modules**
  (mixed direction, 2/4 astronauts up and 2/4 down each, p=0.625).
- **OSD-574 deltoid skin, GeoMx spatial transcriptomics** (newly
  acquired): **Factor1 module significantly *down* in outer epidermis
  (p=0.039) and combined epidermis (p=0.013)**; **Factor2 significantly
  down in outer dermis (p=0.011)** — the opposite direction from the
  mouse-derived hypothesis, reported as such. Caught and flagged a
  likely **data-deposit error**: the sheet labeled "All Skin Layers" is
  numerically identical to the vasculature-only sheet — treated as a
  duplicate, not double-counted.
- **Master cross-dataset table**: all 18 dataset x tissue x module
  human-validation results from this whole project, consolidated into
  one CSV + figure. **Tally: 5 support, 7 null, 3 directionally
  unexpected.** This is the honest, full-accounting version of "does
  the mouse signature show up in humans" — a minority-supportive,
  majority-null-or-unexpected pattern, consistent with (and now fully
  evidenced behind) the "partially conserved" framing already in the
  manuscript.

## Bottom line (2026-07-19, updated after the bounded BAT investigation)

**This project has not produced a validated biological finding, and the
bounded follow-up investigation moved the evidence further toward a
technical explanation, not away from it.** Gate 4A (statistical) passed
overwhelmingly. Gate 4B (technical identifiability) does not pass: a
comprehensive QC sweep found BAT has a broad, RNA-degradation-consistent
signature absent in a clean comparison tissue; the dominant contributing
node correlates at r=0.88 with that signature; and BAT alone reproduces
the whole effect. The honest recommendation, matching external review:
**retain this as a methods-robustness case study** (statistical
robustness is not the same thing as biological generalization) rather
than continue as a spaceflight-biology claim, unless (1) real batch/run
metadata is recovered from outside OSDR (e.g. the original authors) to
settle BAT's QC origin directly, or (2) an independent mission (Gate 4C
/ Phase 10, itself blocked on confirming a usable mRNA arm in
OSD-904-916) reproduces the same BAT-specific signature despite this
concern. Phase 6-9 stay implemented-but-unrun by design.

## Known limitations to keep in view

- The Phase 1 QC finding is real (BH-FDR q<0.05 in Liver and BAT) but its
  cause is **not confirmed** — an earlier version of this README/protocol
  overstated it as a "confirmed batch effect" based on GSM submission
  order; GEO/SRA metadata for two samples shows identical submission
  dates, which undercuts that claim. Treat it as "detected, cause
  unknown," not as settled.
- The Gate 4B sensitivity battery shows the Phase 4 signal is not robust
  to excluding brown adipose tissue specifically (p=0.144 without BAT,
  vs. p<0.0005 with it) -- this is the single most important open
  question before any biological claim from this dataset.
- `liver_lipid_metabolism` and 2 secondary programs were dropped by the
  scoring pipeline's gene-overlap filter; not yet root-caused.
- Phase 10's usable scRNA-seq sample size is likely much smaller than
  the raw ISA row count suggests.
- **No human dataset matches the mouse multi-organ design.** We did not
  identify a publicly available human astronaut dataset with
  longitudinal, multi-organ transcriptomic profiling comparable to the
  mouse OSD-457 atlas (liver, adipose, spleen, bone, brain-adjacent
  tissue, all from the same animals). This is **not** "human organ data
  doesn't exist" — it may exist in restricted/future NASA/other
  archives not searched here, or emerge later — only that a systematic
  search of OSDR's public Inspiration4/Twins-Study-adjacent holdings
  (OSD-569/570/571/574/575) turned up peripheral blood, PBMC, and
  plasma data, not organ-resolved sampling. Astronauts cannot undergo
  invasive multi-organ biopsy, so this asymmetry is close to unavoidable
  for any human spaceflight cohort, not a gap specific to this search.
  Consequently, mouse-to-human validation in this project tests
  **conservation of molecular programs at the pathway/module level**
  (does the Factor1/Factor2 "adaptation language" appear in human
  blood/plasma), not **tissue-to-tissue correspondence** (mouse liver
  vs. human liver) — the design is "mouse = organ-resolved discovery,
  human = non-invasive translational validation," and every human
  addendum above should be read with that framing, not as an attempt at
  organ-matched replication.

## Manuscript technical-review round completed (2026-07-20)

A detailed technical critique of the manuscript draft raised seven specific findings; all seven were verified against the actual code/data and fixed (see `PROJECT_PROTOCOL.md`'s matching addendum for the full account). Summary:

- Human permutation batteries (OSD-570, OSD-574) are now BH-corrected within their own test families rather than reported as significant on raw $p$; most of what looked like "significant" human validation is now correctly labeled nominal-only.
- The abstract's tissue-exclusion-robustness claim was rescoped: only the overall PCA-level multivariate signal was tested for robustness to tissue exclusion, not each MOFA+ factor individually (MOFA+ was never refit per exclusion).
- The master cross-dataset validation table (`human_master_validation_table.py`) now reads every result from its source CSVs at run time instead of hardcoding text, fixing both a tally arithmetic error and the underlying architectural cause of that drift. New total: 43 tests (22 nominal-only, 12 null, 4 support, 4 unexpected, 1 ambiguous), up from the old, miscounted 18-row table.
- OSD-570's most extreme STAT1 $p$-values are flagged as cell-level (pseudoreplicated) evidence, not astronaut-level ($N=4$) evidence.
- The LOMO "predictability" test is now described accurately as reusing a full-dataset-derived score (not a fully nested, leakage-free prediction), separately from the genuinely leak-free true-refit LOMO stability analysis in the same script.
- Six methods/manuscript-vs-code mismatches fixed: PyDESeq2-VST claim (code does manual median-of-ratios+log2), MOFA+ seed (42, not 0, confirmed at every call site), "Freedman-Lane" mislabeling (code does full joint relabeling), regulator panel count (19, not 18), missing dependencies in `requirements.txt`, and un-cached TRRUST/Hallmark gene-set fetches (now frozen at `config/factor_gene_modules_frozen.json`).
- `sample_map.py` now raises instead of silently ignoring an absent tissue or silently resolving duplicate mouse-tissue rows.
- Figure 5 was regenerated to show the mouse-level ($N=16$), properly-powered effect size and its bootstrap CI per cell type, replacing the pseudoreplicated cell-level Cohen's $d$ panel.
- "Mediation analysis" language replaced with "conditional-association (partial-correlation) analysis" throughout; OSD-574 (skin) added everywhere it was previously missing (Introduction, Methods, Data availability); Reference 3 corrected to the real Overbey et al. *Nature* 2024 citation; abstract trimmed and Results headings shortened toward NC's checklist targets.
