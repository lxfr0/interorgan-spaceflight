# Project Protocol — Spaceflight Rewires Inter-Organ Coordination in a Paired Multi-Tissue Mouse Atlas

> **Repository publication note (2026-12-02):** This frozen document records
> the initial ground-state/coordination design and its dated addenda. It is
> published because the analysis source cites it and because it preserves the
> pre-analysis audit trail. The submitted manuscript ultimately reports the
> later state-matrix/MOFA+ analysis, the bone-marrow localization, and the
> frozen GSE295428 projection. The reviewer-facing execution order is in
> `REPRODUCIBILITY.md`; later cross-mission decisions are frozen in the dated
> JSON specifications under `config/`. This publication note clarifies scope
> without rewriting the historical protocol below.

**Status: FROZEN as of 2026-07-19**, before any flight effect was
inspected. Changes after analysis begins require a dated addendum below,
never a silent edit. This document is authoritative; README.md and code
comments summarize it but never override it.

**This is a new, independent repository** (`interorgan-spaceflight`),
not appended to `../NASAOrganCordinationProject` (that repo's own
direction changed twice in one session and is left as-is; nothing here
depends on its code or results). It reuses the *same* MHU-3/OSD-457 data
resource and much of the same methodological infrastructure (metadata
audit, permutation/bootstrap logic, QC lessons), but is a clean-slate
biological investigation targeted at a Cell Systems-level systems
principle, not an extension of any prior gene-, pathway-, or network-scan
result from either sibling repo.

## One-sentence project concept

Build a paired multi-tissue model of normal inter-organ coordination,
test whether spaceflight displaces mice from that coordinated state,
identify which biological axes become uncoupled, and validate the frozen
systemic signature in an independent multi-tissue spaceflight mission.

## Central systems-biology claim (what would make this Cell Systems-level)

A complex perturbation (spaceflight) can reorganize the relationships
among organs without producing proportionally large changes in any
individual organ's own state, and paired multi-tissue modeling captures
this systemic dysfunction better than conventional tissue-by-tissue
analysis. Without new biological principle + reusable paired multi-tissue
framework + physiological relevance + independent validation + reusable
software, this remains a solid space-biology reanalysis, not a
Cell Systems paper — all five layers are required, not optional.

## Primary biological question

Does spaceflight displace mice from their normal (ground-control-defined)
state of coordinated inter-organ regulation, and if so, which systemic
axes become uncoupled? This is a question about **relationships between
tissue-program pairs in the same animal**, not about any single gene,
pathway, or tissue mean — see "What this project is not" below.

## Fundamental unit of analysis

The mouse is the biological replicate. Tissues are repeated,
paired observations within each mouse — never independent animals.
Genotype (Nrf2 WT/KO) is carried throughout as a covariate/stratifier,
never assumed as the mechanism; it is only named in a headline claim if
a formal genotype interaction on a *network or systemic* outcome (not a
single tissue mean) survives every acceptance criterion below.

## What this project is not

Not an extension of `../NASAProject` (IGFBP2), `../NASAImmuneProject`
(Xbp1/Nrf2, and the OSD-690 marrow QC-identifiability problem
specifically), or the first draft of `../NASAOrganCordinationProject`
(which scanned an unrestricted per-program tissue-tissue network with no
global test first). None of those genes, gene lists, or network-scan
results are reused or reopened here. See `NOVELTY_MATRIX.md`.

## Discovery system: MHU-3 / OSD-457

Same 24 mice, repeatedly sampled across tissues (verified in this
session's prior metadata audit): 12 Wild Type / 12 Nrf2KO, 12 Space
Flight / 12 Ground Control, balanced 6/6/6/6.

### Primary complete-coverage tissue set (6)

spleen, cerebrum, liver, temporal bone, brown adipose tissue, white
adipose tissue — all have (near-)full 24-mouse coverage and consistent
poly(A) selection. This is the primary paired network.

### Extended tissue set (+2, adequate but partial overlap)

kidney, mandibular bone — verified at 12 of 24 mice each (a real gap in
the OSD-457 deposit, not a QC artifact). Used only in an *extended*
analysis layered on top of the primary 6-tissue result, never by
imputing the missing 12 mice into the primary network.

### Excluded from primary discovery

- **Bone marrow** — excluded from this fresh biological project because
  its assay/QC structure is not comparable enough for clean cross-tissue
  network inference (this is the same marrow whose genotype-by-flight
  interaction was QC-identifiability-confounded in `../NASAImmuneProject`'s
  OSD-690 analysis; not reopened here, only cited as the reason for
  exclusion).
- **Thymus** — excluded because its library-selection procedure differs
  from the poly(A)-selected primary/extended tissues.

Both may be used only as secondary sensitivity analyses *after* the core
result is frozen (Phase 9), never before.

## Independent validation candidate: OSD-904-916 / GSE295428

13 tissues, single-cell RNA-seq, Space Flight / Habitat Ground Control /
Vivarium Control arms, on-ISS (TERM) vs. on-Earth (LAR) euthanasia, ages
3 and 8 months. Verified directly against OSDR ISA metadata and the GEO
record in this session (see `NOVELTY_MATRIX.md` for the full facts,
including a 2026-04-22 GEO erratum reassigning an unspecified subset of
samples' tissue/age/treatment labels to "unknown," which must be dropped
before use). **Before committing to it as validation** (Phase 10), audit:
exact mouse IDs across tissues; number of tissues measured per mouse;
mRNA data availability by tissue (the OSD file listings found during this
session's survey exposed only raw scRNA-seq/miRNA-seq FASTQ, no processed
matrix — a pseudobulk step must be built); compatibility of tissue
identities with MHU-3 (no bone tissue exists in OSD-904-916 at all, so
no bone-linked axis can be validated there; white adipose is split into
three depot-specific tissues — SCAT/GAT/MAT — requiring an explicit,
prespecified depot-matching decision); bulk-vs-pseudobulk compatibility;
LAR/TERM sample sizes (TERM was 9 of 67 rows in the one accession
checked — likely underpowered for a TERM-specific claim on its own).

## Repository layout

```
interorgan-spaceflight/
├── README.md
├── PROJECT_PROTOCOL.md        <- this file
├── NOVELTY_MATRIX.md
├── data_manifest/              <- animal x tissue matrix, file manifest, QC eligibility table
├── config/                     <- frozen pathway/axis/program definitions (YAML/JSON)
├── src/                        <- analysis code
├── workflows/                  <- phase-by-phase orchestration
├── data/                       <- raw/processed (gitignored, regenerated from public OSDR)
├── results/{qc,pathway_scores,mean_response,coordination,latent_factors,physiology,validation}
├── figures/
├── tests/
├── Dockerfile, environment.yml, renv.lock   <- reproducibility (Phase 11, stubbed for now)
```

## Addendum 2026-07-19 — Phase 1 QC audit result and root-cause investigation

Running the Phase 1 QC audit (`src/phase1_qc_audit.py`, `QC ~
genotype*flight` per tissue, BH-FDR q<0.05 across the 7 QC vars x 3
terms) found that **Liver and brown adipose tissue** — two of the six
tissues this protocol names as primary — show a QC metric (mapping rate/
duplication rate) that differs cleanly between Space Flight and Ground
Control specifically (flight main effect, not genotype or interaction;
e.g. Liver uniquely-mapped-% = 80.0+/-1.8% ground vs. 83.2+/-0.9% flight).
Mandibular bone (GC%) and thymus (four variables) also flag; thymus's
flag is unsurprising given its already-planned exclusion.

**Root cause, investigated per this addendum rather than assumed --
CORRECTED 2026-07-19, same day, after further checking:** no
sequencing-batch, extraction-batch, run/lane/flowcell, or run-date column
exists anywhere in OSD-457's metadata (confirmed against
`qc_metrics_all.csv`, the ISA assay file's full column list, and directly
querying NCBI GEO/SRA for two samples' own records), so a genuine batch
audit cannot be done with what's available -- the claim below is
downgraded from an earlier, overstated version of this addendum that
called this a "confirmed" batch effect.

What is actually known: (1) GSM submission-ID order is blocked by flight
status within each tissue (Flight and Ground Control samples occupy two
contiguous ID ranges, for 8 of 9 tissues -- Temporal Bone's first 12 IDs
are interleaved FL/GC/FL/GC instead); (2) directly querying GEO/SRA for
one flight sample (GSM4613909) and one ground sample (GSM4613970) from
the flagged tissues shows **identical GEO submission dates (2020-06-12)
and SRA publish timestamps two seconds apart (2020-10-02 18:01:10 vs.
18:01:12)** -- i.e. every sample in this deposit was uploaded and
released together, which does not corroborate a temporal split between
flight and ground processing at the point of submission. GSM order is
therefore **suggestive of the authors' sample-list/upload organization**
(plausibly grouped by flight status when they built the submission), not
confirmed evidence of separate physical extraction/library-prep/
sequencing batches -- no run date, lane, or flowcell field exists to
settle that question either way. The MHU-3 mission timeline (flight
tissue only obtainable after splashdown) still makes some flight/ground
processing asymmetry plausible on general grounds, but this is a
plausibility argument, not a verified fact, and should not be presented
as one.

**Conclusion, revised: the Liver/BAT/Mandibular-bone/thymus QC-metric
shifts by flight status are real and statistically detected (BH-FDR
q<0.05) -- that part is solid. Their cause (technical batch vs. biology
vs. something else) is unconfirmed** given the metadata actually
available. Do not describe this as a "confirmed batch confound" in any
downstream writing; describe it as a detected flight-correlated QC shift
of undetermined origin. See the Phase 4 sensitivity analyses below
(mean-shift residualization, tissue exclusion, QC-association testing)
for how this project is checking whether it matters for the biological
conclusion, rather than assuming either that it's nothing or that it's
fatal.

**Decision:** keep the original 6-tissue primary + 2-tissue extended
design (do not shrink to 4 tissues), because doing so would not remove
the underlying confound and would gut 3 of the 4 confirmatory axes for
no real gain in rigor. Instead:
1. This is documented here as a **fundamental, irreducible limitation of
   OSD-457** — any flight-vs-ground finding in this entire study could in
   principle partly reflect a processing-batch effect that cannot be
   statistically separated from the true flight effect with the metadata
   available. State this plainly in any eventual manuscript's limitations
   section, not just in this repo.
2. Phase 2 scoring will produce, alongside each program's primary score,
   a QC-covariate-residualized sensitivity version (regressing out
   mapping-rate/duplication-rate variation within tissue) for Liver, BAT,
   and Mandibular bone specifically — reported as a robustness check
   (does the headline result survive this adjustment), not a silent
   substitute for the primary score.
3. `data_manifest/tissue_eligibility.csv` keeps the QC-flag columns as
   computed (informational), but `eligible_primary`/`eligible_extended`
   are no longer used as an automatic hard gate given point 1 above — a
   tissue is only dropped for the reasons already fixed in this protocol
   (thymus: library-selection method; bone marrow: not in this dataset,
   excluded per the OSD-690 lesson), not for a QC flag that turned out to
   be structural rather than tissue-specific.

## Addendum 2026-07-19 (later same day) — Gate 4A/4B/4C structure after external review

Phase 4 was run and passed its statistical gate overwhelmingly (see
below), but Phase 5's global covariance/topology test then came back
null. External review of both results, combined with the identifiability
concerns already logged above, prompted three things: (1) walking back
the earlier "confirmed batch" language (see the correction inline above
-- GEO/SRA metadata shows identical submission timestamps for a flight
and a ground sample, which does not corroborate a processing-batch
split; the evidence for batch is suggestive at best, not confirmed); (2)
splitting "the pilot gate" into three explicit sub-gates so a strong
statistical result is never mistaken for a settled biological one; (3) a
battery of sensitivity analyses before any Phase 6 axis-level
interpretation is allowed.

**Gate 4A -- statistical coordination gate: PASSED.** Full results in
`results/coordination/phase4_gate_summary.csv`: permutation p<0.0005
(observed statistic 0.317 exceeded all 2000 null permutations, max null
0.238), bootstrap direction-stability 1.00, leave-one-mouse-out stability
1.00, leave-one-node-out stability 1.00, alternative shrinkage-covariance
method agrees (r=0.97, same sign).

**Gate 4B -- technical-identifiability gate: MIXED RESULT, does not
cleanly pass.** Full numbers: `results/coordination/phase4b_sensitivity_report.csv`
(500 permutations, 300 bootstraps per variant) and
`results/coordination/phase4c_qc_association.csv`.

| Check | Result | Reads as |
|---|---|---|
| Mean-shift residualization (all 22 nodes, genotype x flight cell means removed) | stat=0.484, p=0.002 | Effect *strengthens*, not a mean-shift artifact |
| QC-PC1 covariate (`D ~ genotype + flight + qc_pc1`) | flight coef 0.317->0.329 (no attenuation), QC-PC1 own p=0.67 | Flight effect on D not explained by mouse-level QC summary |
| Exclude brown adipose tissue (BAT) nodes | stat=0.125, **p=0.144** | Not significant once BAT is removed |
| Exclude white adipose tissue (WAT) nodes | stat=0.298, p=0.002 | WAT removal barely matters -- BAT is the driver, not WAT |
| Exclude BAT and WAT | stat=0.102, **p=0.268** | Collapses further |
| Clean-QC-tissues-only (Spleen, Cerebrum, White adipose + pooled axis-4; no Liver, no BAT) | stat=0.142, **p=0.070** | Borderline, not significant at 0.05 |

**Reading these together, honestly:** two checks (mean-shift removal,
QC-PC1 covariate) argue the signal is not a simple mean-shift or
QC-summary artifact. But the tissue-exclusion checks show the signal's
*significance* depends heavily on brown adipose tissue specifically --
which is one of the two tissues (with Liver) that the Phase 1 QC audit
flagged for a flight-correlated technical shift of undetermined origin.
Removing BAT alone, or restricting to only the QC-clean tissues, both
push the result to non-significance (p=0.144, p=0.070). This is not a
clean pass of Gate 4B: the current evidence cannot cleanly separate "real
adipose-centered biology" from "an artifact concentrated in one of the
two QC-flagged tissues." Per the external review that prompted this
addendum, this most closely matches "Outcome 3" of the reviewer's own
decision tree (signal not robust to removing the QC-flagged tissues) --
**this project does not currently claim a validated biological finding**,
and does not proceed to Phase 6 axis-level interpretation on this basis.
The mean-shift and QC-covariate results are logged as genuinely
encouraging counter-evidence, not dismissed, but they do not settle the
question given the tissue-exclusion results above.

**Gate 4C -- external biological validation: not attempted.** Requires
the frozen signature (Phase 9) applied to an independent mission
(Phase 10), which itself is blocked on confirming OSD-904-916 actually
has a usable, paired mRNA/scRNA-seq arm (see that section) rather than
being dominated by its much larger miRNA-seq sample counts.

**Standing rule, now that Gate 4B's battery is complete:** do not
interpret individual network edges, name tissue hubs, or claim
"immune-metabolic uncoupling" / "coordination loss" / "NRF2-dependent
network rewiring" / "adipose-centered systemic displacement" as a
validated finding. Phase 5's null result is reported as a null result on
global covariance/topology (with 22 nodes and n=12/group, a sparse or
conditional-only change could be missed by a Frobenius-norm test on a
heavily shrunk covariance estimate -- this has not been power-checked and
the null should not be read as proof of "no effect anywhere"). The
Phase 4 statistical result stands (Gate 4A passed cleanly), but Gate 4B's
tissue-exclusion checks mean it **cannot currently be attributed to
biology over the flagged technical confound with confidence** -- BAT's
centrality to the effect, combined with BAT being one of the two
QC-flagged tissues, is the deciding piece of evidence, not the more
reassuring mean-shift/QC-covariate checks taken alone. **This project
does not currently advance to Phase 6 and does not claim a validated
biological result.** The honest status is: a statistically robust but
technically unresolved signal, concentrated in one QC-flagged tissue,
requiring either recovered batch metadata (not found so far) or
independent validation (Phase 10, itself blocked on confirming a usable
mRNA arm in OSD-904-916) before further biological interpretation.

**Also fixed:** each node's ridge alpha is selected once, from the true
ground mice, and then held fixed across the permutation/bootstrap/LOMO
loops (documented as a deliberate simplification in
`src/phase4_ground_state_pilot.py`). This was flagged in review as a
potential leakage concern; it is not leakage in the sense of using
flight labels to pick alpha (alpha selection only ever sees the true
ground mice, never a permuted split), but it does mean alpha itself
isn't re-validated inside every resample. A full per-permutation
re-tuning run was not performed given runtime (it would undo the ~20-50x
speedup that made 2000 permutations plus a multi-variant sensitivity
battery tractable at all); this is logged as a known, bounded
simplification rather than silently assumed away.

## Addendum 2026-07-19 (Path A) — Bounded BAT investigation

Per the user's explicit instruction after the Gate 4B mixed result: one
bounded BAT-centered technical/diagnostic investigation, no broader
discovery screen. Three steps, all real, all run against actual data.

**1. Comprehensive BAT technical QC sweep**
(`src/bat_technical_audit.py`). The original Phase 1 screen used 7 QC
variables; GeneLab's own pipeline reports far more. Swept all 52 usable
numeric QC variables for brown adipose tissue (BAT) and, for comparison,
all 48 usable variables for Spleen (a clean, non-flagged tissue), both
BH-FDR corrected. **BAT: 13 of 52 variables flagged (q<0.05). Spleen: 0
of 48 flagged.** The BAT-flagged set is not limited to mapping/
duplication -- it includes **5'/3' UTR exonic fraction, TSS/TES-proximal
read fraction, and intergenic read fraction** (`tes_down_1kb_pct`,
`5_utr_exons_pct`, `3_utr_exons_pct`, `tss_up_1kb_pct`,
`tss_up_5kb_10kb_pct`, `other_intergenic_pct`), alongside duplication and
multimapping. This combination -- shifted gene-body positional read
distribution plus duplication -- is the classic RNA-integrity/
degradation fingerprint, not an isolated metric. No run/lane/flowcell/
date field exists to confirm degradation directly, but the *pattern* is
more consistent with a real sample-handling/RNA-quality difference than
before this sweep. Full results:
`results/qc/bat_technical_audit_full.csv` and
`spleen_technical_audit_full_comparison.csv`.

**2. Per-BAT-node contribution diagnostics**
(`src/bat_node_contribution.py`). Of the 4 nominal BAT confirmatory
nodes, **`brown_adipose_mitochondrial_respiration` dominates**: its
ground-state-model weight is ~3.5x any other BAT node's, its flight/
ground contribution ratio is **23.8x**, and its residual correlates at
**r=0.88** with a BAT-specific QC-PC1 built from the 13 flagged
variables above -- the strongest QC correlation of any BAT node.
`brown_adipose_thermogenesis` (KEGG) shows essentially no flight effect
(ratio 0.96) and no QC correlation (r=-0.10) -- a clean node.
**Design flaw found and flagged, not silently fixed:**
`brown_adipose_oxidative_metabolism` (axis 1) and
`brown_adipose_mitochondrial_metabolism` (axis 3) were both assigned the
identical gene set (`HALLMARK::Oxidative Phosphorylation`) in
`config/confirmatory_nodes.json` -- they are one measurement under two
node names, not independent evidence, which double-weights that signal
in any BAT-inclusive dysregulation score. The already-reported Phase 4/
Gate 4B numbers stand as originally computed (not retroactively
altered); a corrected node set is future work, not this addendum. Full
table: `results/coordination/bat_node_contribution_report.csv`.

**3. BAT-only and BAT+one-tissue predictive comparison**
(`src/bat_only_comparison.py`, 500 permutations/300 bootstraps per
variant). **BAT's 4 nodes alone (no other tissue's data) reproduce a
significant dysregulation effect: p=0.004.** Adding any single other
tissue keeps it significant (BAT+Spleen p=0.002, BAT+Cerebrum p=0.006,
BAT+Liver p=0.018, BAT+white adipose p=0.032, BAT+pooled axis-4 nodes
p=0.002) -- BAT is not merely necessary (removing it collapses the
full-system result to p=0.144, `phase4b_sensitivity_report.csv`) but
**sufficient on its own**, and no other tissue is needed to reach
significance once BAT is included. Full numbers:
`results/coordination/bat_only_comparison_report.csv`.

**Synthesis: the bounded BAT investigation did not rescue the
biological interpretation -- if anything it sharpens the concern.** All
three lines of evidence point the same direction: (a) BAT alone
statistically reproduces the Phase 4 effect; (b) that effect is
concentrated almost entirely in one node whose residual strongly tracks
BAT's own QC composite (r=0.88); (c) BAT's QC profile shows a broad,
coherent, RNA-integrity-consistent shift entirely absent in a clean
comparison tissue. This is closer to the reviewer's own "Outcome 3"
(signal collapses under QC-focused scrutiny -> treat as a methods case
study, not a biological finding) than to a resolved Gate 4B. The
encouraging counter-evidence from the earlier addendum (mean-shift
residualization strengthening the effect; the coarser 7-variable
QC-PC1 covariate not attenuating it) is not discarded, but it no longer
outweighs this more targeted evidence. **This project's recommended
status: Gate 4B is not passed. Do not advance to Phase 6. Retain the
whole Phase 4 exercise as a methods-robustness case study
(strong, stable statistics that do not survive a focused technical
audit) rather than continue it as a biology paper**, unless real
run/batch metadata is later recovered from outside OSDR (e.g. contacting
the original authors) or an independent mission (Phase 10, still
blocked on confirming a usable mRNA arm) reproduces the same BAT-specific
signature.

## Addendum 2026-07-19 (Discovery Project reframing) — Organismal State Experiments 1-3

User pivoted the framing again: from "does spaceflight rewire inter-organ
network topology" to "does spaceflight induce a reproducible whole-
organism molecular state, and which organ drives it." Reused this
repo's existing data/QC/pathway-scoring infrastructure rather than
starting a new repo (per explicit instruction) -- Experiments 1-3 below
are the "immediate next 3 experiments" from that plan, run against real
data, not simulated.

**Experiment 1 -- Organismal State Matrix**
(`src/state_experiment1_matrix.py`): reassembled the existing Phase 2
secondary-atlas scores (36 programs x 8 tissues, "mean" method) into a
24-mice x 272-feature matrix (`results/state_matrix/organismal_state_matrix.csv`).
No new pathway freeze needed -- the secondary atlas's 16 families already
cover the plan's metabolic/immune/stress/remodeling categories.

**Experiment 2 -- does the state exist?**
(`src/state_experiment2_discovery.py`): PCA only (MOFA+/autoencoder/NMF
explicitly not used -- same overparameterization concern this project
has raised throughout for n=24; NMF also needs non-negative input, which
the signed z-scored features aren't). Restricted to the 6 primary
(full-coverage) tissues, 204 features. **Flight and ground mice separate
significantly in PC1-3 space: permutation p<0.0005** (centroid distance
9.12, animal-level permutation within genotype, 2000 permutations).
Reassuringly, **PC1 and PC2 are not BAT-dominated** -- PC1's variance is
led by Temporal Bone (33%) and Liver (20%), BAT only 13%; PC2 by
Temporal Bone (35%), BAT (29%), and Spleen (15%). This is a broader
signal than Phase 4's BAT-concentrated dysregulation score.

**Experiment 3 -- which organ drives the rest of the body's state?**
(`src/state_experiment3_organ_drivers.py`). Non-circular design: each
candidate tissue's own 34-program profile predicts a "rest-of-body" PC1
computed from the *other* 5 primary tissues only (never including the
candidate's own data), via ElasticNetCV with leave-one-mouse-out outer
CV. **Result: Liver is the only tissue with positive predictive R²
(0.42). BAT is the worst (R^2=-0.40)** -- the opposite of the plan's
working assumption that BAT might be the driver. Full ranking in
`results/state_matrix/experiment3_organ_driver_ranking.csv`, reported
both with and without BAT as instructed.

**Critical caution, checked immediately rather than reported as a clean
win:** Liver was the *other* tissue flagged in the very first Phase 1
QC screen (alongside BAT). Running the same comprehensive QC sweep used
for BAT (`bat_technical_audit.py`'s `audit_tissue_comprehensive`, applied
to Liver) found **9 of 51 QC variables flagged in Liver (q<0.05) vs. 0
of 48 in Spleen** -- a different specific signature than BAT's
(strandedness/antisense-read fraction, GC-content percentile shifts,
mapping/multimapping, rather than BAT's UTR/TSS/TES positional-
degradation pattern), but the same *kind* of finding: a real, broad,
flight-correlated technical anomaly, absent in the clean comparison
tissue.

**This is now a pattern across two independent analyses, not one:**
Phase 4's ground-state dysregulation score was driven almost entirely by
BAT; Experiment 3's organ-driver ranking is driven almost entirely by
Liver. **The two tissues that "win" in independent analyses are exactly
the two tissues independently flagged for comprehensive technical QC
anomalies from the very first screen**, while the QC-clean tissues
(Spleen, Cerebrum, Temporal Bone, White adipose) consistently show
weaker, null, or (for BAT specifically) actively negative results. That
convergence is itself diagnostic: it is exactly the pattern expected if
a shared technical confound (not biology) is producing apparent
importance in whichever tissue happens to carry it, rather than a
coincidence of two unrelated organs both being biologically central.
**Liver's status as "the organ driver" should be treated with the same
caution as BAT's centrality in Phase 4 -- not presented as a clean new
lead.** A bounded Liver investigation (mirroring the BAT one: per-node
contribution, QC-PC1 correlation, Liver-only vs. non-Liver comparison)
is the appropriate next step before any interpretation, not yet done.

## Addendum 2026-07-19 (same day, continued) — Decisive tissue-robustness result: the state signal is real

Per explicit instruction, ran the fork-in-the-road experiment: does
Experiment 2's flight/ground PCA separation survive removing the
QC-flagged tissues, the way Phase 4's dysregulation score did NOT
(`src/state_experiment4_tissue_robustness.py`)?

**Result: YES.** The signal survives removing any single tissue
individually (all remain significant, p<=0.0035), and survives removing
BAT and Liver *together* -- using only the 4 tissues with zero QC flags
(Spleen, Cerebrum, Temporal Bone, White adipose), the flight/ground
centroid distance is still significant at **p=0.0075** (down from the
full 6-tissue baseline's p<0.0005 and effect size 9.12, to 5.55, but
still clearly significant). Full table:
`results/state_matrix/experiment4_tissue_robustness.csv`.

**This is a materially different and more encouraging result than the
Phase 4 dysregulation-score finding, and the two should not be
conflated.** Phase 4's ground-state model (built on the 22/23-node
confirmatory feature set) was genuinely BAT-dependent (collapsed to
p=0.144 without BAT). Experiment 2/4's PCA-based state signal (built on
the much broader 36-program secondary atlas, scored per-tissue) is
**not** BAT/Liver-dependent -- consistent with the earlier finding that
PC1/PC2 loadings were already spread across Temporal Bone, Spleen, and
Cerebrum, not concentrated in the QC-flagged tissues. Per the decision
framework this addendum was run to resolve: this is **Outcome 1** ("the
signal survives removing BAT/Liver -- we have a true organismal state"),
not Outcome 2.

**Follow-up (`src/state_experiment5_clean_drivers.py`):** re-ran the
organ-driver ranking restricted entirely to the 4 clean tissues (BAT and
Liver excluded from both the target and the candidate pool, not just
flagged). **No single clean tissue emerges as a driver** -- all four
LOMO R^2 values are negative (Temporal Bone least negative at -0.19,
white adipose most negative at -0.41; full table
`results/state_matrix/experiment5_clean_driver_ranking.csv`). Read
together with the robustness result: the organismal state itself is
real and survives excluding the suspect tissues, but it does not have a
single clean "master organ" driver by this linear (ElasticNet,
leave-one-mouse-out) framework -- the signal looks diffusely distributed
across the clean tissues rather than concentrated in one. This refines,
rather than contradicts, the positive robustness finding: **not "no
organ discovery," but "no single-organ story" -- a genuinely
multi-organ, distributed state** is the more defensible current
description. Whether a nonlinear or multi-tissue joint model (PLS/CCA,
per the original plan's Phase 2 approach) would find a driver where
single-tissue ElasticNet did not is untested.

**Status going forward:** the organismal-state discovery (Experiments 1,
2, 4) is on solid footing and should not be abandoned. BAT and Liver's
QC-flagged status stays as a documented caution on those two tissues
specifically (Phase 4's dysregulation score, and Experiment 3's driver
ranking, both remain BAT/Liver-dependent findings that need the caution
already attached to them) -- it does not undermine the broader,
now-validated multi-tissue state-separation result.

## Addendum 2026-07-19 (same day, continued) — QC-aware residualization changes the driver picture

Per the plan's own Phase 2 ("build a QC-aware organismal state model"
rather than just excluding suspect tissues), built a per-tissue QC-PC1
(PCA over the 7 core QC variables from Phase 1's original screen,
per tissue) and regressed it out of every secondary-atlas program score
before rebuilding the state matrix and organ-driver ranking
(`src/state_experiment6_qc_residualization.py`,
`state_experiment7_qc_corrected_rerun.py`). Method choice: simple OLS
residualization on an independent technical-metric PC1, not ComBat/RUV/
SVA -- more conservative (can't remove real flight biology the way a
surrogate-variable method extracted from expression data itself could),
but likely an incomplete correction (see limitation below).

**Results, materially different from both the raw and the BAT/Liver-
excluded analyses:**
- PCA state separation remains highly significant on QC-corrected data:
  permutation p=0.0005, effect size 7.14 (between the raw 6-tissue
  baseline's 9.12 and the 4-clean-tissue result's 5.55 -- exactly the
  intermediate value expected if QC-correction recovers partial signal
  rather than either fully removing or fully preserving BAT/Liver).
- PC1/PC2 tissue-variance shares are now much more evenly distributed
  across all 6 tissues (PC1: Temporal Bone 24%, Liver 20%, Spleen 19%,
  BAT 16%, WAT 15%, Cerebrum 6%) -- no single tissue dominates.
- **Organ-driver ranking changed substantially.** Liver remains the top
  driver (R^2=0.246, down from the raw 0.42 but still clearly positive)
  -- consistent with a real signal that is *partially*, not entirely,
  QC-confounded. **BAT flipped from the worst raw predictor (R^2=-0.40)
  to a positive one (R^2=0.153)** -- comparable to Temporal Bone (0.153)
  and White adipose (0.140). Spleen is near-zero (0.011) and Cerebrum
  negative (-0.143) even after correction -- these two are not
  supported as drivers by this analysis, corrected or not.

**Interpretation:** BAT's raw "worst predictor" status looks like it was
substantially a QC artifact -- its true relationship to the rest of the
body may be closer to Temporal Bone/WAT's modest-positive level once the
technical shift is accounted for. Liver's driver status looks partially
real: it survives QC correction as the strongest single predictor,
though at reduced magnitude. **A four-tissue picture (Liver, Temporal
Bone, BAT, White adipose) is now the most defensible candidate driver
set**, replacing both the earlier single-tissue "Liver only" claim and
the "no driver" conclusion from the fully-excluded analysis.

**Limitation, not yet resolved:** this QC-PC1 uses only the 7 variables
from the original Phase 1 screen, not each tissue's full flagged set
from the later comprehensive audits (13 variables for BAT, 9 for Liver,
including the UTR/TSS/TES positional-degradation pattern for BAT and the
strandedness/antisense/GC-content pattern for Liver specifically). A
correction built from each tissue's own comprehensively-flagged
variables would likely change these numbers further and is the natural
next refinement before treating the four-tissue driver set as settled.

## Addendum 2026-07-19 (same day, continued) — Phase 5: MOFA+ latent factor discovery

Per explicit instruction, ran real MOFA+ (via `mofapy2`, installed this
session) rather than the plain PCA used for Experiment 2 -- MOFA+ treats
each tissue as its own "view" with its own scale/noise model, which
respects the multi-tissue block structure better than PCA on a naively
concatenated matrix, and its ARD/spike-slab priors give built-in
regularization appropriate for n=24 (`src/state_experiment8_mofa.py`,
5 factors requested). Input: the QC-corrected 6-tissue matrix
(Experiment 6/7), the most defensible current version of the data.

**Which factor separates flight from ground** (within-genotype
permutation test per factor, `src/state_experiment9_mofa_interpret.py`):
**Factor1 (p=0.006) and Factor2 (p=0.008) both separate significantly**;
Factor3 is marginal (p=0.065); Factor4/5 are null. This mirrors
Experiment 2's PC1/PC2 finding (two, not one, significant axes) rather
than collapsing to a single "the" adaptation dimension.

**Factor1's biological composition** (variance share by the secondary
atlas's own frozen program category -- not a fresh enrichment run,
since these features are already pathway-level; re-running GSEA on them
would be circular): spread broadly across metabolic (lipid synthesis
13%, mitochondrial respiration 6%, fatty-acid oxidation 5%, glycolysis
4% -- ~29% combined), immune (interferon response 11%, inflammatory
signaling 8% -- ~19% combined), and stress/repair (tissue repair 11%,
DNA-damage response 11%, apoptosis 6% -- ~28% combined) categories,
plus bone/mineral homeostasis (7%) and ECM (4%). **No single category
dominates** -- this is a genuinely multi-domain factor, consistent with
a distributed adaptation state rather than one pathway family.

**Factor1's tissue composition is led by Spleen (44%) and brown adipose
tissue (30%), with Liver (19%) also contributing; Temporal Bone,
Cerebrum, and White adipose contribute little.** This is an encouraging
detail: **Spleen is one of the two QC-clean tissues in the original
Phase 1 audit** (never flagged in either the original 7-variable screen
or any later comprehensive sweep), and it's the single largest
contributor to the strongest flight-separating factor -- this result
does not depend only on the QC-flagged tissues the way Phase 4's
dysregulation score did.

**Adaptation State Score**: Factor1, sign-oriented so higher = more
flight-like, is bootstrap-validated at **100% direction-stability**
(1000 stratified mouse-level bootstraps). Full results:
`results/state_matrix/experiment9_adaptation_state_score.csv`,
`experiment9_factor_flight_tests.csv`,
`experiment9_best_factor_category_composition.csv`,
`experiment9_best_factor_tissue_composition.csv`.

**Where this leaves the project:** the working story per the plan's own
framing -- "spaceflight induces a distributed organism-level molecular
adaptation state generated by coordinated metabolic, immune, and
stress-repair programs across multiple organs, led by spleen and
adipose tissue" -- now has real, multi-line support: PCA (Experiment 2),
tissue-robustness (Experiment 4), QC-aware correction (Experiment 7),
and now MOFA+ factor discovery all converge on a real, distributed,
not-purely-QC-driven signal. Remaining before this is publication-grade:
Phase 6 mechanistic interpretation (tissue -> pathway -> biology mapping
for Factor2 as well, not just Factor1), Phase 7 cell-level resolution
(needs single-cell datasets, not yet pulled), and Phase 8 independent/
human validation (still blocked on OSD-904-916's usable mRNA arm and on
acquiring OSD-420/690/402/403 and Inspiration4/Twins data, none of which
are in this repo yet).

## Addendum 2026-07-19 (same day, continued) — NMF and Sparse PCA, two more discovery methods

Per explicit instruction, ran the two remaining discovery methods from
the original plan against the same QC-corrected 6-tissue matrix MOFA+
used, for direct comparability across all four methods (PCA, MOFA+,
NMF, Sparse PCA).

**NMF** (`src/state_experiment10_nmf.py`): NMF needs non-negative input,
which is why it was skipped for Experiment 2 -- fixed properly this time
by min-shifting each feature (column) by its own minimum across mice
(preserves all relative differences, only moves the zero point), rather
than skipping it again. 5 components requested. **NMF1 (p=0.023) and
NMF2 (p=0.0095) both separate flight from ground** (NMF5 marginal,
p=0.0315, with only 5 components at n=24, worth noting but not
over-weighting). NMF2 (strongest) is again broadly distributed across
tissues (Liver 24%, Cerebrum 18%, WAT 17%, Spleen 16%, BAT 16%, Temporal
Bone 10%) and categories (lipid synthesis 12% highest, then
neuroinflammatory/synaptic stress 10%, bone/mineral 9%, interferon 9%,
no category above ~12%) -- a third independent method landing on the
same "distributed, multi-organ, multi-category" picture as PCA and
MOFA+, not a single dominant tissue or pathway family.

**Sparse PCA** (`src/state_experiment11_sparse_pca.py`): alpha selected
by the smallest grid value keeping every component's nonzero-feature
count <=15 (declared before inspecting which features got selected,
not tuned to a target answer) -- alpha=3.0, giving SPC1 11 nonzero
features. **SPC1 separates flight from ground very strongly (p=0.0005,
effect size -2.96)** -- the strongest single-component result across
all four methods. Its minimal 11-feature set is genuinely coherent and
specific: **6 of 11 features are cholesterol biosynthesis/homeostasis,
spread across Liver, brown adipose, white adipose, and Spleen**, plus
Liver interferon-alpha/gamma response (2 features) and White adipose
inflammatory/neuroinflammatory signaling (2 features). Full list and
loadings: `results/state_matrix/experiment11_sparsepca_best_component_features.csv`.

**Reading all four discovery methods together:** PCA, MOFA+, and NMF
each independently converge on a broad, multi-tissue, multi-category
signal (no one tissue or pathway family dominant). Sparse PCA, asked
specifically for the *minimal* defining feature set, converges on a much
more specific and interpretable hypothesis: **cross-tissue cholesterol
biosynthesis/homeostasis coordination (Liver + both adipose depots +
Spleen), linked to an interferon/inflammatory component in Liver and
White adipose.** This is a concrete, testable candidate signature --
narrower and more mechanistically actionable than "a distributed
multi-organ state," and a natural target for Phase 6's tissue -> pathway
-> biology mapping. (Liver's continued prominence here still carries its
documented QC caveat, though this analysis already used the QC-corrected
data throughout, unlike the original raw-data driver ranking.)

## Addendum 2026-07-19 (same day, continued) — Factor2 and Factor3 interpretation

Per explicit instruction, ran the same tissue/category composition
analysis Experiment 9 ran for Factor1 alone on Factor2 (significant,
p=0.008/0.0125 by two different tests, see below) and Factor3 (marginal,
p=0.065) (`src/state_experiment12_factor2_interpret.py`).

**Factor2: dominated by White Adipose Tissue (65% of variance), Liver
(26%) also contributing; everything else negligible.** Top loadings are
almost entirely WAT, and almost entirely immune/stress in direction:
strong *negative* loadings on microglial activation, inflammatory
response, TNF-alpha/NF-kB signaling, interferon gamma/alpha response,
p53/DNA-damage, and ROS pathway; *positive* loadings on cholesterol
homeostasis/biosynthesis and TCA cycle/respiratory electron transport
(all WAT), plus Liver ECM/collagen and glycolysis. Category composition:
~45% combined across neuroinflammatory/synaptic stress (17%),
inflammatory signaling (16%), and interferon response (12%). **Reads as
a white-adipose-centered inflammatory/interferon axis, counterposed
against WAT's own metabolic (cholesterol/mitochondrial) programs** --
biologically distinct from Factor1's broader, more metabolically-led
cross-tissue signature.

**Genotype check, done and corrected before overclaiming:** raw
group-means suggested a genotype split on Factor2 (Nrf2KO +0.30 vs. WT
-0.30) that looked tempting to call "Nrf2-dependent," especially given
Factor2's ROS/inflammatory loadings. **A formal `factor ~
C(genotype)*C(flight)` OLS test says otherwise: genotype main effect
p=0.366, genotype:flight interaction p=0.647 -- neither significant**,
for any of Factor1/2/3. Per this project's own standing rule ("NRF2 is
only named in a claim if a formal genotype interaction survives"),
**Factor2 is not currently called genotype-dependent** -- the
suggestive raw means do not survive a real test. (For reference, only
Factor1's flight main effect reached significance in this same OLS
frame, p=0.019, consistent with -- though a different, more conservative
test than -- its permutation p=0.006.)

**Factor3 (marginal, p=0.065, not significant at 0.05 -- reported for
completeness, not as a finding):** dominated by Temporal Bone (90% of
variance). Top loadings span neuroinflammatory/synaptic stress,
antioxidant stress, interferon response, apoptosis, ECM, vascular/
coagulation, tissue repair, and **bone/mineral homeostasis specifically
(RUNX2 bone development)** -- i.e. if this factor were significant, it
would read as a bone-remodeling-linked stress/immune axis, matching the
plan's "neuro-skeletal adaptation axis" hypothesis. Not claimed as a
result given p=0.065; flagged as a specific, testable prediction for
follow-up (e.g. more permutations, or revisiting after other tissues'
QC status is refined) rather than either dismissed or reported as real.

Full tables: `results/state_matrix/experiment12_factor{2,3}_tissue_composition.csv`,
`_category_composition.csv`, `_top_programs.csv`.

## Addendum 2026-07-19 (same day, continued) — Adaptation State Score: true LOMO refit + predictability

Per explicit instruction, went beyond the bootstrap already done
(100% direction-stable, Experiment 9) to a proper leave-one-mouse-out
validation: **refit MOFA+ 24 times**, once per held-out mouse (not just
dropping a row from already-computed scores) (`src/state_experiment13_score_validation.py`).
Handled the factor-identifiability problem this creates (a fresh fit's
"Factor1" has no guaranteed correspondence to the original one) by
matching each refit's factors against the original Factor1's loadings
via correlation, sign-flipping as needed.

**Result: 100% direction-stability across all 24 true refits** (every
held-out fit shows the same-sign flight-ground difference, range -0.85
to -1.12), and the matched factor is almost always literally Factor1
itself (22 of 24 refits; the other 2 matched Factor2/Factor3 instead,
still at correlation 0.86-0.97 to the original Factor1). Mean
|match correlation| across all 24 refits: 0.96. **This is a stronger
validation than resampling already-fit scores** -- it shows the factor
itself, not just its score, reliably re-emerges from independent
subsets of the data.

**Predictability** (does the Adaptation State Score alone classify
flight vs. ground?): leave-one-mouse-out logistic regression on Factor1
alone gives **62.5% accuracy, AUC=0.722**. Reported honestly, not
inflated: this is real, above-chance discrimination, but modest at the
individual-mouse level -- consistent with a robust *group-level*
separation (which is what every permutation test in this project has
actually tested) that doesn't translate into strong single-mouse
classification given normal biological variability and only 5 latent
factors. Full results: `results/state_matrix/experiment13_lomo_refit_results.csv`,
`experiment13_score_validation_summary.csv`.

## Addendum 2026-07-19 (same day, continued) — candidate regulator analysis: HIF1A stands out

Per the plan's request for a DoRothEA/PROGENy/VIPER-style regulator
analysis: a full genome-wide TF-activity inference pipeline was not
installed/validated (substantial undertaking on its own); substituted
with a declared, targeted proxy (`src/state_experiment14_regulators.py`):
scored each of the plan's 5 candidate regulators' **mouse** target-gene
sets (TRRUST database via Enrichr) with the same ssGSEA machinery used
for every other program score in this project, per tissue, then
correlated against Factor1 and Factor2. Candidates: NRF2 (NFE2L2),
HIF1A, PPAR (PPARA+PPARG+PPARD), FOXO (FOXO1+FOXO3), NF-kB (NFKB1+RELA).
This is real, run against actual expression data, but is a targeted
5-candidate substitute for genome-wide regulon inference -- declared as
such, not represented as a full VIPER/DoRothEA run.

**HIF1A stands out clearly as the strongest and most consistent
correlate of Factor1**, negatively, across nearly every tissue: Spleen
r=-0.81, brown adipose r=-0.74, white adipose r=-0.68, Liver r=-0.52,
Temporal Bone r=-0.44. No other candidate regulator comes close to this
level of cross-tissue consistency for Factor1 -- NFkB, NRF2, and PPAR
each correlate moderately in 1-2 tissues (|r| 0.39-0.54) but not
uniformly. **This reads as: HIF1A-target-gene activity is broadly
suppressed (or its targets broadly down) wherever Factor1/the
Adaptation State Score is elevated (i.e. in flight mice), across most
of the primary tissue panel** -- a specific, mechanistically plausible,
testable candidate (HIF1A governs oxygen-sensing and metabolic
adaptation, directly relevant to a spaceflight physiological context),
though this is a correlational proxy-score association, not a validated
causal regulator call.

Factor2's regulator correlations are more tissue-specific and mixed
(Spleen PPAR r=-0.64, Liver NF-kB r=+0.59, White adipose HIF1A r=-0.59
and NF-kB r=-0.58) -- consistent with Factor2 already being a more
WAT-localized, inflammation-specific axis rather than a single
dominant regulator's story. Full correlation table:
`results/state_matrix/experiment14_regulator_factor_correlations.csv`;
per-mouse regulator scores: `experiment14_regulator_scores.csv`.

## Addendum 2026-07-19 (same day, continued) — HIF1A directionality resolved: flight increases it

Per explicit instruction (Phase 1, step 3 of the "strengthen HIF1A"
plan): does spaceflight raise or lower HIF1A activity itself?
(`src/state_experiment15_hif1a_direction.py`, same within-genotype
permutation scheme as everywhere else in this project.)

**Spaceflight increases HIF1A-target activity in most tissues**: Spleen
(+1.40, p=0.0005), brown adipose (+0.93, p=0.019), white adipose (+0.91,
p=0.026), Temporal Bone (+0.76, p=0.0675, marginal). Liver is a small,
non-significant increase (+0.25, p=0.543); Cerebrum is the only tissue
showing a (non-significant) decrease (-0.48, p=0.266).

**Important sign-convention note, checked to avoid a false
contradiction:** Experiment 14's regulator-factor correlations were
computed against the *raw* MOFA Factor1 (which is *lower* in flight
mice, by construction of how MOFA happened to orient it), giving
HIF1A's reported negative correlations (Spleen r=-0.81 etc.). The
interpretable **Adaptation State Score is the sign-flipped version of
Factor1** (oriented so higher = more flight-like). Recomputing HIF1A's
correlation against that sign-corrected score gives the expected
**positive** correlations (Spleen r=+0.82, BAT r=+0.74, WAT r=+0.68,
Liver r=+0.52, Temporal Bone r=+0.44) -- fully consistent with the
directionality result above, not contradictory. **The clean statement:
spaceflight increases both the Adaptation State Score and HIF1A
activity, and the two are positively associated across tissues** --
matching the plan's "spaceflight activates hypoxia-like adaptation"
model over the alternative "suppresses oxygen-response signaling" one.

## Addendum 2026-07-19 (same day, continued) — expanded regulator panel: HIF1A confirmed as the strongest

Per explicit instruction (Phase 1, step 1 of the "strengthen HIF1A"
plan): expanded the candidate panel from 5 to 13 regulators spanning
oxygen/metabolism (HIF1A, HIF2A/EPAS1, PGC1A/PPARGC1A, SREBF1, SREBF2,
PPARA, PPARG -- now scored individually, not pooled), stress (NRF2,
ATF4, XBP1), and immune (STAT1, IRF7, NF-kB) categories
(`src/state_experiment16_expanded_regulators.py`), same TRRUST-mouse +
ssGSEA method as Experiment 14.

**HIF1A remains the clear strongest regulator for Factor1**, ranked by
mean |correlation| across all 6 primary tissues:

| Regulator | Mean \|corr\| | Tissues with \|corr\|>0.5 |
|---|---|---|
| **HIF1A** | **0.575** | **4 of 6** |
| PPARA | 0.394 | 1 of 6 |
| NF-kB | 0.234 | 1 of 6 |
| HIF2A | 0.233 | 0 of 6 |
| PGC1A | 0.229 | 0 of 6 |
| PPARG | 0.212 | 0 of 6 |
| NRF2 | 0.210 | 0 of 6 |
| (SREBF1, IRF7, SREBF2, ATF4, FOXO, XBP1, STAT1 all below 0.20) | | |

HIF1A's mean correlation is ~46% higher than the runner-up (PPARA) and
roughly 2.5x its own paralog HIF2A/EPAS1 -- **this is not a coincidental
correlation among several similar hypoxia/metabolic regulators; HIF1A
specifically stands apart from the rest of the oxygen-sensing/metabolic
family it belongs to.** Full table:
`results/state_matrix/experiment16_factor1_regulator_ranking.csv`;
per-tissue correlations: `experiment16_expanded_regulator_factor_correlations.csv`.

## Addendum 2026-07-19 (same day, continued) — gene-level enrichment: Hypoxia is universal

Per explicit instruction (Phase 1, step 2 of the "strengthen HIF1A"
plan): a materially stronger test than correlating pathway scores
(Experiment 14/16) -- for each tissue, every detected gene's own
expression was correlated against the Adaptation State Score across the
24 mice, producing a ranked list, then tested via real GSEA
(`gseapy.prerank`, 1000 permutations) against **independent** gene sets
never used to build any score in this project: Hallmark Hypoxia,
Hallmark Glycolysis, Hallmark Angiogenesis (standard MSigDB), and
HIF1A's own TRRUST-mouse target list (`src/state_experiment17_gene_enrichment.py`).

**Hallmark Hypoxia is significantly enriched in every single one of the
6 primary tissues** (NES 1.58-2.49, FDR q<0.024 in all six; strongest in
Spleen NES=2.49, weakest but still significant in Cerebrum NES=1.58).
**This is the single most cross-tissue-universal result in the entire
project** -- more consistent even than HIF1A's own direct target genes,
which are significantly enriched in 3 of 6 tissues (Spleen q=0.0019,
Liver q=0.0069, BAT q=0.0035; not significant in Temporal Bone, White
adipose, Cerebrum) -- the same three tissues that also showed the
clearest HIF1A-directionality increase with flight (Experiment 15).

Glycolysis is significantly enriched in Spleen and Liver only (q=0.003,
0.048); not significant or slightly reversed elsewhere. **Angiogenesis
is directionally split by tissue**: significantly *positive* in the
metabolic/immune tissues (BAT q=0.0024, Spleen q<0.001) but
significantly *negative* in the neural/skeletal tissues (Cerebrum
q=0.012, Temporal Bone q=0.021) -- a genuinely interesting tissue-
dependent pattern, not yet explained, flagged as a specific target for
follow-up rather than glossed over.

**Reading all three HIF1A-related analyses together (regulator
correlation, directionality, gene-level GSEA): this is now the best-
supported specific mechanistic hypothesis in the project.** A broadly
distributed hypoxia-response transcriptional signature accompanies the
Adaptation State Score across virtually the entire tissue panel, with
HIF1A's own direct targets and the flight-associated increase in HIF1A
activity concentrated in a consistent subset of tissues (Spleen, Liver,
BAT). This is real, independently-converging, gene-level evidence -- but
still a correlational, cross-sectional association, not a causal or
perturbation-based test. Full results:
`results/state_matrix/experiment17_gene_level_enrichment.csv`.

## Addendum 2026-07-19 (same day, continued) — Factor2 completed; Factor3 formally tested (null); Factor4/5 genotype finding surfaced

Per explicit instruction to finish characterizing Factor2 and Factor3
before Phase 2. Built a proper permutation-based battery testing flight
main effect, genotype main effect, and genotype x flight interaction
for every factor (`src/state_experiment18_factor_effects.py`) --
generalizing the flight-only test already used, with a symmetric
genotype-permutation scheme and a full-relabeling permutation test for
the interaction term.

**Results for all 5 factors:**

| Factor | Flight p | Genotype p | Interaction p |
|---|---|---|---|
| Factor1 | **0.006** | 0.641 | 0.576 |
| Factor2 | **0.0085** | 0.082 | 0.700 |
| Factor3 | 0.0685 | 0.350 | 0.328 |
| Factor4 | 0.762 | **0.032** | 0.115 |
| Factor5 | 0.629 | **0.021** | 0.278 |

**Factor2: complete.** Confirmed flight-associated (p=0.0085), genotype
main effect not significant (p=0.082 -- a trend, not a finding), no
interaction. Regulator analysis: averaged across all 6 tissues, HIF1A
(0.391) and NF-kB (0.373) edge out STAT1 (0.348) -- but Factor2 is 65%
White Adipose Tissue by construction, so the tissue-specific reading
matters more than the cross-tissue mean here: **STAT1 in WAT alone is
the single strongest correlate of any regulator-tissue-factor
combination found for Factor2 (r=-0.78)**, and STAT1 is the canonical
interferon-response transcription factor -- mechanistically coherent
with Factor2's already-established interferon/inflammatory character.
Stability: **100% bootstrap and 100% leave-one-mouse-out (score-level)
direction-stability.** Full data:
`results/state_matrix/experiment19_factor2_regulator_ranking.csv`,
`experiment19_factor2_stability.csv`.

**Factor3: formally tested, does not pass any of the three tests.**
Flight p=0.0685 (marginal, not significant), genotype p=0.350 (not
significant), interaction p=0.328 (not significant). Per the decision
framework this test was run to resolve, **this is Outcome C: Factor3
does not clearly associate with any experimental variable tested**, and
should not (yet) be reported as a "skeletal stress adaptation axis"
despite its interesting-looking Temporal-Bone/bone-mineral loadings
(Experiment 12) -- those loadings describe what the factor *contains*,
not that it *matters* to flight or genotype. Further biological
characterization (enrichment, regulator analysis, tissue-origin
confirmation) would currently be exploratory-only work on an
unassociated axis, not the same kind of finding Factor1/2 represent.
**Not yet decided whether to invest further here** -- see the
project's own next-step note below.

**Incidental discovery, worth surfacing rather than only reporting the
null:** **Factor4 (p=0.032) and Factor5 (p=0.021) both show a
significant genotype main effect**, with no flight or interaction
effect -- i.e. **Nrf2 genotype creates a distinct baseline latent-state
signature, but it lives in Factor4/5, not in Factor1/2/3.** This is a
real, previously-uncharacterized finding (neither factor has had its
tissue/category composition examined yet) and is arguably a more
promising "Outcome B" candidate (per the plan's own framing: "genetic
background creates a different baseline physiological state") than
continuing to invest in the statistically null Factor3.

## Addendum 2026-07-19 (same day, continued) — Factor4/5 fully characterized: a genotype-specific, tissue-localized pair

Per explicit instruction, dropped the statistically null Factor3 and
characterized Factor4/5 instead (both significant for genotype only:
Factor4 p=0.032, Factor5 p=0.021; no flight or interaction effect --
Experiment 18). Same composition/regulator/stability methods as
Factor1/2 (`src/state_experiment20/21/22_*.py`).

**Factor4: 87% Brown Adipose Tissue.** Higher in Nrf2KO than Wild Type
(means +0.40 / -0.40). Top loadings are almost entirely BAT, and almost
entirely *elevated* in Nrf2KO: Interferon Gamma/Alpha Response,
Microglial Cell Activation, Inflammatory Response, TNF-alpha/NF-kB
signaling, RUNX2 bone-development/osteoblast genes, p53, apoptosis.
Category composition: interferon response (20%), inflammatory
signaling (15%), bone/mineral (15%), neuroinflammatory stress (12%).
**Reads as: losing Nrf2 shows up as elevated inflammatory/interferon
signaling specifically in BAT** -- exactly the direction expected from
NRF2's known role as a master anti-inflammatory/antioxidant-defense
regulator (its loss should relieve suppression of inflammatory
programs). Top regulator correlate: **NF-kB in BAT (r=0.59)** -- NRF2
itself correlates only moderately in BAT (r=0.31) and is inconsistent in
direction/magnitude across other tissues (Cerebrum r=-0.35, Liver
r=-0.11, Spleen r=+0.26) -- **not a single clean "smoking gun" NRF2
signal, reported honestly rather than oversold** as one, though NF-kB's
top position is itself mechanistically sensible (NRF2 and NF-kB have a
well-documented antagonistic relationship in the literature).
Stability: bootstrap 99.9%, LOMO (score-level) 100%.

**Factor5: 88% Temporal Bone.** Also higher in Nrf2KO (+0.41 / -0.41).
Dominated overwhelmingly by bone/mineral homeostasis (69% of variance):
RUNX2-regulates-osteoblast-differentiation and RUNX2-regulates-bone-
development are the two largest loadings by a wide margin (both
~+1.2, i.e. elevated in Nrf2KO), alongside *lower* Reactive Oxygen
Species Pathway activity in Nrf2KO (-0.49) plus lower platelet/
coagulation, glycolysis, and PI3K/AKT/mTOR signaling. **Reads as:
Nrf2KO mice show elevated RUNX2/osteoblast-differentiation programs in
Temporal Bone, coupled with lower expression of the (substantially
NRF2-target-overlapping) "ROS Pathway" gene set** -- the latter is
actually the more mechanistically expected NRF2 direction (Hallmark ROS
Pathway substantially overlaps NRF2's own antioxidant target genes, so
lower expression in a Nrf2 knockout is coherent), while the RUNX2/bone-
formation association is a specific, literature-plausible but not
previously established-in-this-project link between Nrf2 status and
skeletal remodeling. Top regulator correlates: ATF4 in Spleen (r=0.47),
HIF2A in Spleen (r=-0.44); **NRF2 itself is strongest in Liver
(r=-0.40)** -- directionally sensible (lower NRF2-target activity
tracking higher Factor5/Nrf2KO status) but in a tissue that isn't
Factor5's dominant one (Temporal Bone), so a secondary/cross-tissue
association, not a direct explanation of the bone-localized signal
itself. Stability: bootstrap 99.8%, LOMO (score-level) 100%.

**Net: Factor4 and Factor5 together describe a genuinely new, robust,
tissue-localized pair of genotype-specific findings** -- distinct from
the flight-associated Factor1 (broad, HIF1A/hypoxia-linked) and Factor2
(WAT-localized, STAT1/interferon-linked). Both are extremely stable and
both show biologically coherent (if not perfectly clean single-
regulator) directionality. This matches the plan's own "Outcome B"
framing: **Nrf2 genetic background creates a distinct baseline
physiological state, expressed specifically in BAT (immune/inflammatory)
and Temporal Bone (skeletal remodeling/antioxidant balance)**, entirely
independent of the flight response. Full tables:
`results/state_matrix/experiment20_factor{4,5}_*.csv`,
`experiment21_factor4_5_regulator_correlations.csv`,
`experiment22_factor4_5_stability.csv`.

## Addendum 2026-07-19 (same day, continued) — does Nrf2 modify the flight response? Answer: no, at every level tested

Per explicit instruction: five analyses testing whether Nrf2 genotype
changes the amplitude/direction of the flight-associated Factor1/2
response, rather than just creating its own separate baseline signature
(Factor4/5, already established).

**Analysis 1 (`src/state_experiment23_geno_flight_interaction.py`):**
formal `FactorScore ~ Genotype*Flight` OLS with effect sizes and 95% CIs
for Factor1/2/4/5. **No factor shows a significant genotype:flight
interaction** (Factor1 p=0.576, Factor2 p=0.700, Factor4 p=0.115,
Factor5 p=0.278, all permutation p-values). One technical note worth
flagging: for Factor4, the OLS "genotype" coefficient (p=0.73, testing
the simple effect at the Ground reference level) disagrees with the
already-validated marginal permutation test (p=0.032, Experiment 18/22)
-- these are different quantities (simple effect at one factor level vs.
pooled marginal effect), not a contradiction; the marginal/permutation
test remains authoritative for "genotype main effect," as used
throughout this project.

**Analysis 2 (`src/state_experiment24_reaction_norms.py`,
`figures/reaction_norms_factor1_2_4_5.png`):** Factor1's lines are
visibly near-parallel (WT and Nrf2KO both drop by a similar amount,
Ground->Flight) -- consistent with no interaction. Factor2's lines show
a slight visual convergence (WT drops more than Nrf2KO) that is *not*
statistically supported once tested formally. Factor4 shows the most
visually diverging lines of the four (WT decreasing, Nrf2KO increasing)
-- the closest to an interaction pattern found anywhere in this round,
though still short of significance (p=0.115) and for a genotype-
associated, not flight-associated, factor.

**Analyses 3+4 (`src/state_experiment25_hypoxia_score.py`,
`state_experiment26_pathway_interactions.py`):** pathway-level
genotype x flight tests, reusing already-scored data throughout (only
Hallmark Hypoxia needed fresh ssGSEA scoring; HIF1A/STAT1/NF-kB target
scores and the Hallmark programs already existed from earlier work).
Tested 6 Factor1-biology pathways (Hallmark Hypoxia, HIF1A targets,
Glycolysis, Cholesterol Homeostasis, Cholesterol Biosynthesis,
Oxidative Phosphorylation) and 5 Factor2-biology pathways (Interferon
Alpha/Gamma Response, STAT1 targets, NF-kB Hallmark pathway, NF-kB
targets) across all 6 primary tissues (66 tests total). **Uncorrected,
3 tests looked significant, all in Liver** (Hypoxia p=0.019, Glycolysis
p=0.0073, NF-kB pathway p=0.0064) -- but **none survive BH-FDR
correction within their family** (min q=0.263 for the 36-test Factor1
family, min q=0.191 for the 30-test Factor2 family). With 66 uncorrected
tests at alpha=0.05, ~3.3 false positives are expected by chance alone
-- getting exactly 3 hits, all failing correction, is the textbook
signature of multiple-testing noise, not a real Liver-specific
genotype-by-flight effect. **Reported as a checked-and-ruled-out
finding, not a discovery.** The two specific headline tests requested
(STAT1 in White Adipose, NF-kB targets in Brown Adipose) both show
non-significant interactions (p=0.235, p=0.172) -- NF-kB targets in BAT
do show a significant flight main effect (p=0.0037, i.e. flight raises
NF-kB activity in BAT regardless of genotype), consistent with
Factor4's already-established BAT/inflammatory character being flight-
responsive in its own right, on top of its genotype baseline shift.

**Analysis 5 -- scenario classification:**

| Factor | Flight | Genotype | Interaction | Pathway-level interaction (FDR-corrected) |
|---|---|---|---|---|
| Factor1 | **Significant** | No | No | No (0/36 survive) |
| Factor2 | **Significant** | Trend only (p=0.082) | No | No (0/30 survive) |

**Scenario 1 (Nrf2-independent adaptation) is the supported conclusion
for both Factor1 and Factor2.** The HIF1A/hypoxia-linked metabolic
adaptation (Factor1) and the WAT/STAT1-linked interferon-inflammatory
program (Factor2) both occur in a flight-dependent, genotype-independent
manner -- at the latent-factor level, in the reaction-norm plots, and
at the individual pathway level across all 6 tissues after correcting
for multiple testing. **Scenario 2 (Nrf2 buffers/constrains the
inflammatory response) is not supported** despite being a priori
plausible and despite Factor2's visually suggestive (but not
significant) reaction norm. **Scenario 3 (Nrf2 required for adaptation)
is not supported at all** -- no interaction anywhere approaches
significance for Factor1. The genuinely Nrf2-dependent findings in this
project remain exactly where they were already established: Factor4
(BAT, immune) and Factor5 (Temporal Bone, skeletal) -- a *baseline*
genotype effect, not a modifier of the flight response. Full results:
`results/state_matrix/experiment23_factor_interaction_effects.csv`,
`experiment26_pathway_interaction_tests.csv`.

## Addendum 2026-07-19 (same day, continued) — Phase 2 (regulatory analysis) completed; Phase 3 (Two-Axis Adaptation Map) built

**Phase 2 completion**: the existing 13-regulator panel (Experiment 16)
already covered most of the user's requested Factor1/2 list; 5 were
missing and scored fresh (`src/state_experiment27_more_regulators.py`):
LXR, IRF1, STAT2, IRF9, CEBPB. **Limitation, declared not assumed**: LXR
is requested as one entity but TRRUST only has NR1H3 (LXR-alpha) mouse
targets, not NR1H2 (LXR-beta) in either species -- scored as NR1H3
alone. STAT2 and IRF9 have no mouse TRRUST entry; scored via their human
target list, ortholog-matched by uppercasing (same convention as HSF1
earlier in this project).

**Final 18-regulator ranking** (`src/state_experiment29_final_regulator_ranking.py`,
`results/state_matrix/experiment29_final_regulator_correlations.csv`):

*Factor1* -- metabolic: PPARA (0.394) > PPARG (0.212) > SREBF1 (0.196) >
SREBF2 (0.178) > FOXO (0.165) > LXR (0.129). Stress: **HIF1A (0.575)**
>> NRF2 (0.210) > ATF4 (0.174). Immune: NF-kB (0.234) > IRF7 (0.189) >
IRF1 (0.159) > STAT1 (0.085). **HIF1A remains the single strongest
regulator across all three categories combined** -- stronger than the
best metabolic (PPARA) or immune (NF-kB) candidate, confirming the
earlier finding now against the complete requested panel.

*Factor2* -- interferon: **STAT1 (0.348), STAT2 (0.250), and IRF9
(0.247) are the top three**, well ahead of IRF7 (0.166). **These three
specifically form the canonical ISGF3 complex** (the STAT1-STAT2-IRF9
heterotrimer that drives type-I interferon-stimulated gene
transcription) -- a strong, unprompted biological coherence check: the
regulator panel independently recovered the correct textbook complex
for an interferon-response factor, rather than an arbitrary top-3.
Adipose inflammation: NF-kB (0.373) > PPARG (0.274) > CEBPB (0.171).

**Phase 3 -- Two-Axis Adaptation Map** (`src/state_experiment28_two_axis_map.py`,
`figures/two_axis_adaptation_map.png`): per-mouse scatter, Factor1 (x)
vs. Factor2 (y), colored by flight and shaped by genotype. **Ground
(blue) and flight (red) mice separate visibly along Factor1**; **WT and
Nrf2KO do not form distinct sub-clusters within either flight group** --
consistent with, and a direct visual confirmation of, the already-
established formal finding that neither factor shows a genotype
interaction. The plot was built to show whatever the data actually
contains, not to illustrate a divergence the statistics didn't support.

**Phase 4 (single-cell resolution) and Phase 5 (human translation)
remain genuinely blocked** -- no scRNA-seq dataset (e.g. OSD-402/403) or
human dataset (Inspiration4/Twins) has been acquired into this repo.
Not attempted, not fabricated.

## Addendum 2026-07-19 (same day, continued) — HIF1A x cholesterol/lipid remodeling link tested

User-requested mechanistic follow-up: does HIF1A explain the Sparse-PCA
cholesterol signature (Experiment 11's SPC1, dominated by Liver/BAT/WAT
Cholesterol Homeostasis and Cholesterol Biosynthesis loadings)?
(`src/state_experiment30_hif1a_cholesterol.py`.)

**Score-level correlation** (`results/state_matrix/experiment30_regulator_cholesterol_correlations.csv`):
across all 18 tissue x cholesterol-program/SPC1 combinations tested per
regulator, **HIF1A has the highest mean |r| (0.407)**, ahead of PPARA
(0.313), SREBF2 (0.311), NRF2 (0.227), PPARG (0.206), LXR (0.186), and
SREBF1 (0.175). But its strongest individual correlations are with SPC1
(the composite) in Spleen (r=-0.79), white adipose (r=-0.73), and brown
adipose (r=-0.72) — not same-tissue with the Liver cholesterol programs
where the signature is strongest. **SREBF2 shows the expected same-
tissue, positive-sign relationship in Liver** (r=0.92 with Cholesterol
Biosynthesis, r=0.90 with Cholesterol Homeostasis, r=0.86 with SPC1) —
the single strongest correlation in the whole table, and a useful
positive control: the pipeline correctly recovers the textbook master
regulator of cholesterol biosynthesis when the relationship is genuinely
direct. **LXR (NR1H3), the other half of the user's hypothesized
SREBF2/LXR link, is the weakest regulator tested** (mean |r|=0.186;
best single value r=0.52 in white adipose). Declared limitation: these
are the single best-of-18 correlations per regulator, exploratory and
uncorrected for multiple testing — not a confirmatory battery like
Experiment 18/26's permutation tests.

**Gene-level overlap** (`results/state_matrix/experiment30_gene_overlaps.csv`):
HIF1A's 21 TRRUST mouse target genes share **zero genes** with the
85-gene Cholesterol Homeostasis + Cholesterol Biosynthesis union, and
zero with the triple intersection (HIF1A targets x cholesterol genes x
Liver Factor1-top genes). Only 5 of HIF1A's 21 targets (BSG, CREBBP,
MT1, PFKFB3, SERPINE1) are themselves strongly Factor1-loaded in Liver,
and none of those 5 are cholesterol genes. By contrast, 49 of the 85
cholesterol genes are strongly Factor1-loaded in Liver (expected, since
Liver cholesterol programs dominate Experiment 11's SPC1).

**Conclusion, stated at the strength the data support**: HIF1A's
activity score is statistically associated with the organism-wide
cholesterol-dominated composite (SPC1), consistent in direction with
HIF1A rising in flight (established previously) and largely tracking a
cross-tissue signature rather than a single-tissue one. But there is
**no evidence of a direct transcriptional path** from HIF1A to the
sterol-biosynthesis genes themselves (zero curated target overlap) —
unlike SREBF2, whose relationship to the cholesterol programs is both
statistically strong and mechanistically expected. The honest framing is
"HIF1A activity co-varies with organism-wide cholesterol remodeling,
independent of any direct transcriptional control of cholesterol genes,"
not "HIF1A drives cholesterol remodeling via SREBF2/LXR." A conceptual
summary figure (`figures/hif1a_cholesterol_network.png`) presents these
numbers as a labeled diagram with the negative gene-overlap finding
stated in the figure itself, not smoothed over.

## Addendum 2026-07-19 (same day, continued) — what connects HIF1A and cholesterol? mTORC1 identified as the primary bridge candidate

Direct follow-up to the previous addendum's "two coordinated-but-
distinct programs" reframing: if HIF1A and SREBF2/cholesterol are not
directly linked, what intermediate node explains their coordination?
(`src/state_experiment31_hif1a_cholesterol_bridge.py`.) Four literature-
motivated candidates tested: PPARA and FOXO (already in the regulator
panel, TRRUST-scored), plus two non-TF pathway proxies scored fresh via
ssGSEA since AMPK/mTOR are kinase signaling nodes, not single TFs with
curated target lists -- **AMPK signaling** (Reactome "Energy Dependent
Regulation of mTOR by LKB1-AMPK," the literal AMPK-mTOR energy-sensing
pathway) and **mTORC1 signaling** (MSigDB Hallmark "mTORC1 Signaling").

**Three converging lines of evidence identify mTORC1 signaling as the
strongest bridge candidate**, especially in white and brown adipose
tissue (the same tissues where HIF1A's correlation with the SPC1
cholesterol composite was strongest in Experiment 30):

1. **Score correlation**: mTORC1 signaling correlates with *both* sides
   -- HIF1A (r=-0.58 WAT, -0.50 BAT, same tissue) and the cholesterol
   axis (r=0.75 WAT vs. SPC1, r=0.78 WAT vs. Liver SREBF2; r=0.59-0.67
   in BAT). Mean bridge score (|r vs HIF1A| x max(|r vs SPC1|, |r vs
   SREBF2-Liver|)) ranks it first (0.184), ahead of PPARA (0.144), AMPK
   signaling (0.092), and FOXO (0.041).
2. **Partial-correlation mediation**: controlling for mTORC1 shrinks
   the raw HIF1A-vs-SPC1 correlation by **25% in white adipose** (r:
   -0.730 -> -0.546) and **16% in brown adipose** (r: -0.716 -> -0.602).
   PPARA gives smaller, more uniform shrinkage across every tissue
   (6-11%); FOXO gives ~0% or slightly negative shrinkage (not
   supported as a bridge despite a nominal 4-gene TRRUST overlap with
   the cholesterol set that does not manifest statistically).
3. **Gene-level**: unlike HIF1A's zero-gene overlap with the
   cholesterol set (Experiment 30), the **Hallmark mTORC1 Signaling
   gene set directly shares 20 of 85 cholesterol-program genes**,
   including nearly the entire core sterol-biosynthesis cascade
   (HMGCR, HMGCS1, SQLE, IDI1, DHCR7, DHCR24, SC5D, CYP51A1, EBP,
   TM7SF2) plus LDLR. AMPK signaling shares zero genes with either
   HIF1A targets or cholesterol genes -- its BAT-specific mediation
   signal (24% shrinkage, comparable to mTORC1's own BAT number) is
   activity-level only, not gene-level.

**Biological plausibility, stated as such and not overclaimed**: this
pattern -- HIF1A up correlating with mTORC1 signaling down, and mTORC1
signaling correlating positively with, and sharing core enzymes with,
the cholesterol-biosynthesis program -- is consistent with established
literature (the HIF1A/REDD1-TSC1/2-mTORC1 inhibitory axis under
hypoxia, and mTORC1's well-documented role in driving SREBP-dependent
lipogenic/sterol gene transcription). This is **module-score correlation
and partial correlation on bulk tissue data, not a formal causal
mediation analysis** -- there is no exogenous perturbation of mTORC1 or
AMPK in this dataset, so the finding supports plausibility, not proof.
Updated network figure: `figures/hif1a_cholesterol_bridge_network.png`
(the original simpler two-axis figure from Experiment 30 is retained
unmodified as the prior round's record, not overwritten).

## Addendum 2026-07-19 (same day, continued) — Tier 2: human astronaut validation (Inspiration4), and an environment fix

Per the re-prioritized validation plan (mouse bulk -> mouse single-cell
-> human validation, reordered by actual data accessibility rather than
the originally assumed order), ran the human-validation piece first
since it was immediately actionable while the mouse scRNA download
(Tier 1, next section) was in progress. (`src/human_validation_inspiration4.py`.)

**Environment note**: upgrading `scanpy` (1.9.8 -> 1.12.2, required to
work with the already-installed modern `anndata` 0.13.2, itself pinned
by `pydeseq2`/`genomap`) pulled in `numpy` 2.4.6 as a transitive
dependency. Verified immediately afterward that every existing
pipeline component still works unchanged: `pydeseq2`-based
`normalize_tissue`, `gseapy` ssGSEA, `mofapy2`, `sklearn`, `statsmodels`,
`h5py` all import and run correctly post-upgrade. `anndata` itself was
left untouched (downgrading it would have broken `pydeseq2`, used by
every experiment in this project).

**OSD-570 (Inspiration4 PBMC snRNA/snATAC) roadblock resolved by
inspection, as planned**: the public file listing has no raw per-cell
matrix, only Seurat `FindMarkers` differential-expression tables (Gene,
p_val, avg_log2FC, pct.1, pct.2, p_val_adj, Cell Type), one row set per
PBMC cell type (B Cell, CD14+/CD16+ Monocyte, CD4+/CD8+ T Cell,
Dendritic Cell, NK Cell, Other, Other T Cell, PBMC Pseudobulk) per
comparison (I4-FP1: R+1 vs pooled preflight; I4-FP2: all postflight vs
preflight; plus recovery/longitudinal contrasts I4-RP1-3, I4-LP1-3).
De novo per-cell module scoring is **not** possible from this file, but
it directly answers the Factor2 question it was chosen for.

**Part 1 -- STAT1/STAT2/IRF9 (ISGF3) by PBMC cell type**: only STAT1
passed Seurat's |log2FC|>=0.25 filter (STAT2 and IRF9 did not clear
this threshold in any cell type -- a real filtering limitation, not
evidence of no change). STAT1 is significantly **up** at R+1 vs.
preflight in PBMC Pseudobulk (log2FC=0.35, adj.p=4.6e-152), CD8+ T Cell
(log2FC=0.29, adj.p=2.3e-13), and Other T Cell (log2FC=0.28,
adj.p=9.0e-4); present but not significant in "Other" (log2FC=0.32,
adj.p=0.44). Not detected as passing the cutoff in monocytes, dendritic
cells, NK cells, B cells, or CD4+ T cells -- consistent with a
T-cell-weighted (not monocyte/DC-weighted) STAT1 signal in this
dataset, a more specific answer than the mouse-side ISGF3 finding could
give alone.

**Part 2 -- HIF1A/glycolysis proxies (Factor1)**: HIF1A, EPAS1, VEGFA,
and EPO were **not detected** in this ~1765-protein plasma proteomics
panel (a real mass-spec coverage limitation, not a null result --
stated as such, not silently treated as absence of effect). Of the
proxies that were detected: LDHA trends down (logFC=-0.57 I4-FP1,
-0.47 I4-FP2, neither surviving FDR), PGK1 near zero. Lactic Acid
trends down in the same early comparisons but **reverses to +0.79
logFC in I4-RP3** (R+45/R+82 vs R+1) and Cholesterol shows a
significant acute increase (+1.40 logFC, adj.p=0.014, I4-FP1) that
does not persist to I4-FP2. These are small-panel, non-FDR-robust
signals in an underpowered (N=4) human cohort -- reported descriptively,
not as confirmation of the mouse Factor1 signature.

**Part 3 -- full interferon family + VEGF, longitudinal (Alamar NULISA
panel, 407 analytes, real per-sample values, not pre-computed DE)**:
values are already log2-scale NPQ (confirmed by the narrow ~10-16
range shared across analytes of very different absolute abundance), so
log2FC = direct post-minus-pre difference. IFNA1/IFNA13, IFNA2, IFNB1,
IFNG, and IFNW1 show small, mostly-negative mean log2FC postflight vs.
preflight (N=4 astronauts) -- **not** supporting a sustained serum
interferon-protein elevation at these longitudinal timepoints, which is
not a contradiction of the STAT1/PBMC finding but a distinct
observation: cell-intrinsic STAT1 transcriptional upregulation does
not require elevated circulating IFN ligand, and the acute R+1
transcriptional signal may not persist to when serum was pooled/
averaged across the longitudinal timepoints tested here. **VEGFD is the
one standout**: **all 4/4 astronauts moved in the same (positive)
direction** (log2FC +0.77, +1.23, +0.52, +1.41; mean +0.98, roughly a
2-fold increase), Wilcoxon p=0.125 -- the smallest possible two-sided
p-value obtainable at N=4, i.e. the strongest signal this sample size
can produce. VEGFA/VEGFC show no such consistency. VEGFD is a
hypoxia-inducible angiogenic factor in the same family as HIF1A's
canonical target VEGFA -- directionally consistent with, though not
proof of, a real human Factor1-like hypoxia/stress response.

**OSD-571/OSD-575 file-listing evaluation (as requested)**: both
contain genuinely usable processed data, not raw instrument files.
OSD-571 gave the proteomics/metabolomics DE tables used in Part 2.
OSD-575 gave the Comprehensive Metabolic Panel (no lipid/cholesterol
columns -- a declared gap) and the Alamar panel used in Part 3.
Summary figure: `figures/human_validation_inspiration4_summary.png`.

## Addendum 2026-07-19 (same day, continued) — mTORC1 mechanistic architecture: four user-directed analyses

Deep dive into whether mTORC1 (Experiment 31's top bridge candidate) is
a genuine, non-redundant node or just a restatement of HIF1A.
(`src/state_experiment32_mtorc1_mechanism.py`,
`figures/mtorc1_mechanism_summary.png`.)

**Analysis 1 -- mTORC1 vs. Factor1, all 6 tissues**: confirms Experiment
31's finding as its own systematic test. Strong in white adipose
(r=0.663), brown adipose (r=0.574), Liver (r=0.417); weak/null in
Temporal Bone (0.114), Spleen (0.045), Cerebrum (-0.001).

**Analysis 2 -- Factor1 ~ HIF1A + mTORC1 + SREBF2, per tissue, with a
nested-model (drop-mTORC1) comparison**: this is the direct test of
"is mTORC1 just another name for HIF1A," and the answer is
tissue-specific, not uniform. **mTORC1 adds significant unique variance
only in white adipose tissue** (delta R^2=0.115, mTORC1 coefficient
p=0.029, on top of an R^2=0.468 HIF1A+SREBF2 baseline). Brown adipose
and Temporal Bone are borderline (delta R^2=0.067-0.112, p=0.07-0.09).
**Critically, in Liver -- where SREBF2 is the dominant, expected
cholesterol driver -- mTORC1 adds essentially nothing** (delta
R^2=0.002, p=0.77) once HIF1A and SREBF2 are already in the model, and
Spleen/Cerebrum show the same near-null pattern. Read honestly: mTORC1
is a real, tissue-specific bridge -- strongest in adipose tissue --
not a universal substitute for HIF1A everywhere Factor1 appears.

**Analysis 3 -- upstream regulators (DDIT4/REDD1, TSC2, RHEB, AKT
pathway)**, scored as direct normalized expression (DDIT4/TSC2/RHEB --
these are pathway components, not TFs with curated target lists) or
ssGSEA (AKT pathway, Hallmark "PI3K/AKT/mTOR Signaling"): **TSC2 gives
the cleanest, most mechanistically consistent signal -- negatively
correlated with mTORC1 signaling in all 6 of 6 tissues tested**
(r=-0.36 to -0.90, mean |r|=0.584), exactly matching TSC2's known
biological role as a direct mTORC1 inhibitor (higher TSC2 -> more
inhibition -> lower mTORC1 activity). DDIT4/REDD1 correlates with HIF1A
as the classical hypoxia-response literature predicts (mean |r|=0.336,
best in brown/white adipose) but is a weaker, less consistent
correlate of mTORC1 itself (mean |r|=0.180) -- plausibly because
REDD1's inhibition of mTORC1 acts post-translationally, so REDD1 mRNA
level needn't track the mTORC1 transcriptional output score. RHEB is
mixed-sign across tissues (4 negative, 2 positive) -- RHEB activity is
governed mainly by GTP-loading (a post-translational switch), so its
mRNA level is a poor activity proxy, a declared limitation. AKT pathway
is moderately consistent (mean |r|=0.362), strongest in Temporal Bone
(r=0.796) and Cerebrum (r=0.568).

**Analysis 4 -- mTORC1 vs. the immune axis (STAT1, NFkB, Factor2)**:
mTORC1 does connect to the immune axis, but in a complementary tissue
pattern to its metabolic bridge role -- strongest in **Spleen** (STAT1
r=0.308, Factor2 r=0.614), **Liver** (NFkB r=0.614, Factor2 r=0.581),
and **Temporal Bone** (STAT1 r=0.862, NFkB r=0.781) -- i.e. the
immune-relevant/bone-marrow-containing tissues -- rather than adipose
tissue, where the metabolic/cholesterol bridge was strongest. This is
a coherent picture: **mTORC1's role is tissue-context-dependent**,
touching the metabolic axis where metabolic tissue dominates (adipose,
Liver) and the immune axis where immune tissue dominates (Spleen, bone
marrow), rather than being a single uniform master switch.

**Stated at the strength the data support, per the standing caution**:
"mTORC1 emerges as a candidate regulatory bridge linking HIF1A-
associated stress adaptation with SREBF2-driven cholesterol
remodeling, in a tissue-specific (strongest in adipose) manner, and
plausibly extends to immune remodeling in immune-relevant tissues" --
**not** "mTORC1 controls spaceflight adaptation." No perturbation of
mTORC1/AKT/AMPK exists in this dataset; every result here is
correlational/regression-based on bulk tissue module scores.

## Addendum 2026-07-19 (same day, continued) — Tier 1: mouse single-cell mapping (OSD-402/403)

Which cells generate Factor1 and Factor2? Built a mouse bone marrow
scRNA atlas from OSD-402 (femur) + OSD-403 (humerus), RRRM2 mission,
16 mice (8 flight/8 ground, young+old), STARsolo GeneFull-quantified,
`filtered/` (cell-called) matrices only.
(`src/mouse_scrna_atlas.py`, `src/mouse_scrna_factor_modules.py`.)

**Atlas**: 182,469 raw cells -> 168,245 after QC (min 200 genes, max
6000 genes, pct_mt<15, min 500 counts) -> 46 Leiden clusters ->
annotated to 10 populations via declared marker-gene panels (celltypist
is not installed in this environment; this is the same "declared
substitute" convention used for regulator-activity scoring throughout
this project): Neutrophil/Granulocyte (42,576), Monocyte/Macrophage
(39,746), B Cell (35,279), HSC/Progenitor (11,897), Dendritic Cell
(11,810), Erythroid (8,254), T Cell (7,272), NK Cell (5,542),
Megakaryocyte (4,021), Stromal/Osteolineage (1,848).

**Environment fix, logged for reproducibility**: `sc.pp.neighbors`'s
default UMAP-based connectivity path imports `umap-learn`, which
imports `tensorflow` at its package root -- and the already-upgraded
numpy 2.x breaks tensorflow's compiled extensions. Scanpy caught this
internally and completed with a fallback; neighbors/leiden/UMAP all
completed successfully (confirmed by inspecting the saved processed
atlas's `obsm['X_umap']` and cluster assignments directly, not just
trusting the printed log). Separately, `atlas.write_h5ad()` failed the
first time because two marker-panel category names contained "/"
("HSC/Progenitor", "Stromal/Osteolineage" -- HDF5 disallows "/" in
group keys); fixed by renaming to underscore-separated names and
re-running only the annotation step against the already-saved processed
atlas, not recomputing the expensive QC/PCA/neighbors/leiden/UMAP steps.

**Factor1 module (HIF1A TRRUST targets + Hallmark Hypoxia + Hallmark
Glycolysis + Cholesterol Homeostasis/Biosynthesis genes, 409/426 genes
found) is highest in Neutrophil/Granulocyte (mean score 0.135) and
Monocyte/Macrophage (0.131)**, followed by Dendritic Cell, Stromal/
Osteolineage, HSC/Progenitor; lowest in B Cell, NK Cell, Erythroid.
This matches established immunometabolism literature (neutrophils and
monocytes/macrophages are the most glycolysis-dependent, hypoxia-
tolerant immune populations; HIF1A is specifically required for
neutrophil survival/function in hypoxic marrow niches) -- an
unprompted biological coherence check, not fit to the data.

**Factor2 module (STAT1 mouse + STAT2/IRF9 human-ortholog TRRUST
targets + Hallmark Interferon Alpha/Gamma Response, 236/253 genes
found) is highest in T Cell (mean score 0.246)**, followed closely by
Monocyte/Macrophage (0.223) and Dendritic Cell (0.222). **This
converges directly with the human OSD-570 finding from the same day's
earlier addendum**, where STAT1 was significantly up specifically in
CD8+ T cells and "Other T Cell" (not monocytes/DCs) -- T cells emerging
as a leading carrier of the ISGF3/interferon signature in *both* the
mouse bone marrow scRNA data and the independent human PBMC dataset is
a genuine cross-species, cross-dataset convergence, not something
either analysis was built to produce.

**Flight vs. ground, by cell type -- corrected for pseudoreplication**:
naive cell-level Cohen's d (thousands of cells per group) showed
several apparent effects (largest: Erythroid Factor1 module, d=+0.39),
but cells within a mouse are not independent samples. Aggregating to
one mean score per mouse x tissue x cell type (true N=16 mice, 8
flight/8 ground) and permuting the flight/ground label across *mice*
(2,000 permutations, same discipline as every bulk permutation test in
this project): **no cell type shows a significant flight-vs-ground
difference for either module** (all permutation p>0.46,
`results/mouse_scrna/factor_module_mouse_level_permutation_test.csv`).
**The valid, well-powered conclusion from this dataset is about cell-
type identity (which cells carry each signature), not about a flight-
induced change within cell types** -- the latter would need more mice
or a different design to detect reliably, and the cell-level Cohen's d
numbers must not be read as evidence of a real flight effect.

**Declared limitation, as anticipated in the original plan**: bone
marrow contains no hepatocytes or adipocytes, so it cannot speak to
Factor1's Liver/BAT/WAT-dominant loadings directly -- only to the
immune/progenitor compartment within bone marrow.

Figures: `figures/mouse_scrna_factor_module_by_celltype.png`,
`figures/mouse_scrna_umap_factor_modules.png`.

## Addendum 2026-07-19 (same day, continued) — deep human Factor1 validation: genuinely mixed, not a clean confirmation

User-directed priority: strengthen the human bridge for Factor1
(ranked more important than further mouse analysis). Four analyses,
reusing the exact Factor1_module (426 genes: HIF1A TRRUST targets +
Hallmark Hypoxia + Hallmark Glycolysis + Cholesterol Homeostasis/
Biosynthesis) and Factor2_module (253 genes) already built for the
mouse single-cell mapping -- the same object, not a fresh list.
(`src/human_factor1_deep_validation.py`,
`figures/human_factor1_deep_validation_summary.png`.)

**Part 1 -- plasma proteomics GSEA (OSD-571, full unfiltered
~1765/1520-protein panel, genuine `gseapy.prerank`)**: **null**. Neither
Factor1 (NES=-0.97 I4-FP2, NOM p=0.50) nor Factor2 (NES=0.75, p=0.83)
module shows significant enrichment in either the acute (I4-FP1) or
pooled-postflight (I4-FP2) comparison. Stated plainly: the whole-panel
plasma proteome does not show coordinated Factor1 module enrichment.

**Part 2 -- PBMC snRNA cell-type-resolved permutation enrichment
(OSD-570)**: since Seurat's FindMarkers output here is pre-filtered to
|avg_log2FC|>=0.25 (declared in the sheet itself), formal GSEA's
whole-transcriptome null doesn't apply; instead permuted random gene
sets from the DE table's own gene universe as the background (declared
limitation: this background is itself a filtered subset, not the full
transcriptome). **Factor2 module is significantly DOWN in myeloid cells
(monocytes+DC)** in both I4-FP1 (p=0.015) and I4-FP2 (p=0.023) --
**this reinforces, not contradicts, the T-cell-specific interferon
story**: if the ISGF3/interferon signal is genuinely T-cell-centered
(as the earlier STAT1-in-T-cells finding and the mouse Factor2-highest-
in-T-cells finding both indicate), myeloid cells showing a *relative
down-shift* in the same gene module is the complementary, expected
pattern, not a contradiction. **Factor1 module in myeloid cells is
borderline** (p=0.075, I4-FP1) -- not significant at conventional
threshold; the Priority-4 "Factor1 specifically in myeloid cells"
prediction is **not clearly confirmed** at the human PBMC level with
this restricted-background test. All other cell-group/module/
comparison combinations are non-significant (p>0.12).

**Part 3 -- extended Alamar panel, HIF1A-network serum proteins (EPO,
GDF15, FGF21, FTH1, N=4 astronauts)**: **does not support simple
HIF1A-network activation**. EPO (the single most classic HIF1A target
gene in existence) shows no consistent direction (3/4 subjects down,
mean log2FC=-0.12, Wilcoxon p=0.625). **GDF15 and FGF21 -- both
integrated mitochondrial/metabolic stress hormones that typically
*increase* under ground-based metabolic stress -- instead *decrease* in
all 4/4 astronauts** (GDF15 mean log2FC=-0.33, FGF21 mean log2FC=-0.29,
both Wilcoxon p=0.125, the strongest possible signal at this N). This
is a genuinely unexpected, noteworthy finding that complicates rather
than confirms a simple "hypoxia/metabolic stress response activates in
human spaceflight" narrative -- reported as such, not smoothed over.
FTH1 also trends down (3/4 subjects, p=0.25). Combined with the
earlier finding that VEGFD increases in all 4/4 astronauts, the serum-
protein picture is genuinely mixed: one hypoxia-adjacent factor up
(VEGFD), two metabolic-stress hormones down (GDF15, FGF21), one
classic HIF1A target with no clear direction (EPO).

**Part 4 -- plasma metabolomics, glycolysis intermediates + cholesterol
(OSD-571, full 655-metabolite panel, no filtering)**: **Cholesterol is
significantly up acutely** (I4-FP1, logFC=+1.40, adj.p=0.014 --
consistent with the already-reported finding and the strongest, most
FDR-robust piece of Factor1 human evidence in this whole round).
**Pyruvate is significantly down, in both the acute comparison
(I4-FP1, logFC=-1.58, adj.p=0.007) and early recovery (I4-RP3,
logFC=-1.34, adj.p=0.038)** -- a real, FDR-surviving, twice-replicated
signal, but its direction (down, not up) is ambiguous for a simple
"glycolysis increased" interpretation (could reflect altered flux,
e.g. faster downstream conversion, rather than reduced glycolysis).
Other glycolysis intermediates (glucose, 3-phosphoglycerate,
2-phosphoglyceric acid, lactate) show non-significant trends in both
directions across comparisons, not surviving FDR.

**Honest synthesis, stated at the strength the data support**: the
**cholesterol/lipid remodeling piece of Factor1 has the clearest human
support** (cholesterol up acutely, FDR-robust; consistent with the
mouse SREBF2/cholesterol axis). VEGFD (hypoxia-adjacent) is
consistently up. But the **classical HIF1A/EPO/glycolysis piece is not
cleanly confirmed** -- EPO shows no clear direction, GDF15/FGF21 move
in the *opposite* direction from a naive stress-activation model,
pyruvate decreases rather than increases, and whole-panel/whole-
transcriptome enrichment tests are null. The correct claim is: **"the
lipid/cholesterol remodeling component of the mouse Factor1 signature
shows the clearest, most consistent evidence of translating to human
spaceflight; the hypoxia/glycolysis component does not replicate
cleanly in blood/PBMC at this sample size (N=4 astronauts) and shows
some directionally unexpected results (GDF15, FGF21) that warrant
follow-up rather than dismissal."** This is a materially different,
more honest statement than "Factor1 is conserved in humans," and is
reported as such rather than forced into the cleaner narrative the
mouse-side mechanistic work might suggest.

## Addendum 2026-07-19 (same day, continued) — declared limitation: no matched human multi-organ dataset

Codifying a point raised in discussion, for direct use in the
manuscript's limitations section. **Correct statement**: "We did not
identify human astronaut datasets with matched multi-organ
transcriptomic profiling comparable to the mouse OSD-457 dataset."
**Incorrect, not to be used**: "Human organ data does not exist" --
restricted-access or future NASA/other archives may hold such data;
this is a statement about what a systematic search of OSDR's public
holdings (OSD-569/570/571/574/575) turned up, not a claim about the
universe of all human spaceflight data anywhere.

What was actually found, publicly: peripheral blood (OSD-569),
PBMC/immune cells (OSD-570), plasma (OSD-571), serum (OSD-575) -- no
astronaut dataset offering the mouse study's "open the body and sample
every organ" design (liver, adipose, spleen, bone, brain-adjacent
tissue, all same animals). This asymmetry is close to structurally
unavoidable for any human cohort (astronauts cannot undergo invasive
multi-organ biopsy), not a gap specific to how this search was
conducted -- worth stating explicitly since a reviewer could otherwise
read the mouse/human contrast as an incomplete literature search rather
than a real design constraint most spaceflight human-validation studies
share.

**Manuscript-ready framing**: "A limitation of human translation is the
absence of publicly available longitudinal multi-organ transcriptomic
datasets from astronauts that are directly comparable to the mouse
multi-tissue atlas. Therefore, we evaluated conservation of molecular
programs rather than direct tissue-to-tissue correspondence. Human
validation was performed using available peripheral blood and plasma
datasets, focusing on conserved pathway-level signatures rather than
organ-specific replication." Every human-validation addendum in this
document (STAT1/ISGF3, mTORC1/HIF1A/cholesterol, VEGFD, GDF15/FGF21,
etc.) should be read under this framing: **mouse = organ-resolved
discovery; human = non-invasive translational validation of molecular
programs, not organ-matched replication.** Do not claim or imply a
mouse-liver-to-human-liver (or any other organ-to-organ) comparison was
performed anywhere in this project -- it was not, and could not be,
with the datasets available.

## Addendum 2026-07-20 — three remaining "nice to have" items: OSD-569 whole blood, OSD-574 skin spatial, and a master cross-dataset table

Completed the three items left open from the manuscript-review round.
(`src/human_osd569_longread_validation.py`,
`src/human_osd574_spatial_validation.py`,
`src/human_master_validation_table.py`.)

**OSD-569 (Inspiration4 whole blood, direct long-read RNA-seq) --
previously only its CBC data had been used.** The same file also
contains a genuine per-sample gene-count matrix (featureCounts +
salmon quantification, 4 astronauts x 4 timepoints: L-92, L-44, L-3,
R+1) that had gone unused. This is the most direct test possible of the
project's original human-translation question: ENSEMBL IDs were mapped
to gene symbols via a fresh Ensembl BioMart query (`pybiomart`,
86,411-gene reference table), salmon-quantified abundance was
log2-transformed, and the Factor1/Factor2 gene modules were scored
per sample by ssGSEA -- i.e., the *exact* mouse-side scoring method
applied directly to real human per-sample data, not a proxy. Result:
**null for both modules** (Factor1 mean diff NES=+0.033, Factor2
+0.026; both mixed-direction, 2/4 astronauts up and 2/4 down; Wilcoxon
p=0.625 for each). A cleanly negative, well-powered-by-method (if
still N=4) result, reported as such.

**OSD-574 (Inspiration4 deltoid skin, NanoString GeoMx spatial
transcriptomics) -- newly acquired.** The distributed DE table (R+1 vs
L-44, DESeq2-style: baseMean/log2FoldChange/lfcSE/stat/pvalue/padj) is
filtered to nominally-detectable genes per layer (max padj 0.36-0.59
depending on sheet), the same situation as OSD-570's snRNA table, so
enrichment was tested by the same permutation-against-own-gene-universe
method already established for that precedent, across 5 skin
layers/regions (outer epidermis OE, inner epidermis IE, outer dermis
OD, vasculature VA, combined OE+IE). **Factor1 module is significantly
below its own background in outer epidermis (p=0.039) and combined
OE+IE (p=0.013), and borderline in vasculature (p=0.070) -- all in the
*down* direction**, not up; **Factor2 module is significantly below
background in outer dermis (p=0.011)**. Both null in the remaining
layer/module combinations. **Data-deposit issue, declared**: the
sheet labeled "All" ("All Skin Layers, OE+IE+OD+VA") is numerically
identical to the "VA" (vasculature-only) sheet for every shared gene
(max difference 5e-10, floating-point noise) despite its label --
almost certainly a mislabeling in the source deposit, not an
independent combined-layer result. Treated as a duplicate of VA, not
double-counted, and flagged in the output rather than silently trusted.

**Master cross-dataset table**: consolidated all 18 dataset x tissue x
module human-validation results produced across this project (OSD-570,
571, 575, and the two new additions above) into one reference table
(`results/human_validation/master_cross_dataset_factor_validation_table.csv`,
`figures/human_master_cross_dataset_validation.png`). Tally: 5 rows
support Factor1/Factor2, 7 are null/not confirmed, 3 show a
directionally unexpected (opposite-of-hypothesized) result. This
numeric summary is the most honest single-sentence characterization of
human translation available from this project to date: **components of
the Factor1/Factor2 programs are detectable in some human compartments
(T-cell STAT1, plasma cholesterol, serum VEGFD) but the overall
cross-dataset picture is a minority-of-tests-supportive, majority-null-
or-unexpected pattern, not a broad confirmation** -- exactly the
"partially conserved" framing already adopted in the manuscript,
now with the full evidentiary accounting behind it rather than only
the previously-reported subset.

## Addendum 2026-07-20 (same day, continued) — technical review round: seven confirmed findings, all fixed in code and manuscript

A detailed, reviewer-style technical critique of the manuscript draft identified seven specific findings, each verified against the actual code/data before any fix was applied (all seven confirmed accurate):

1. **Human permutation batteries were reported as significant without multiplicity correction.** `human_master_validation_table.py` now applies BH-FDR within the OSD-570 (12-test) and OSD-574 (11-test, excluding the "All" sheet duplicate of "VA") permutation families; every row from those batteries is now labeled nominal-only regardless of raw $p$, and `methods.tex`/`results.tex`/`discussion.tex` describe them accordingly. The human-validation section of the manuscript is now explicitly framed as exploratory once correction is applied.
2. **The abstract's "robust to exclusion of any single tissue" claim conflated PCA-level and per-factor robustness.** `state_experiment4_tissue_robustness.py` only refits PCA/multivariate permutation tests per tissue-exclusion variant; MOFA+ was never refit per exclusion. `abstract.tex`, `results.tex` (heading, Fig. 1 caption, and the paragraph following MOFA+ decomposition), and the Fig. 1 caption were all corrected to scope the robustness claim to the PCA-level signal, with an explicit sentence noting per-factor robustness was not separately tested.
3. **The master validation table's old tally didn't sum correctly (5+7+3=15$\ne$18) and was hardcoded text, not read from source CSVs, despite its docstring's claim otherwise.** `human_master_validation_table.py` was rewritten so every row (OSD-569/570/571/574/575) is derived at run time from each analysis's own result CSVs, with an exhaustive, catch-all `bucket()` classifier (fixes a real 42-vs-43 undercount caught during testing). New total: **43 rows** (22 nominal-only, 12 null, 4 support, 4 unexpected-direction, 1 ambiguous), regenerated as `figures/human_master_cross_dataset_validation.png` and now included as Fig. 8 in `results.tex`.
4. **OSD-570 STAT1 rows mixed pseudobulk and cell-level statistical units; extreme adjusted $p$-values (e.g. ~1e-152) are cell-level, not astronaut-level ($N=4$), evidence.** `methods.tex` and `results.tex` now explicitly flag the CD8$^+$/other-T-cell STAT1 tests as cell-level, pseudoreplication-sensitive, and weight the PBMC pseudobulk result (which does collapse to one value per astronaut) as the more conservative, directly interpretable statistic.
5. **The leave-one-mouse-out "predictability" test reused the full-dataset-derived adaptation score before LOMO logistic regression** (`state_experiment13_score_validation.py`, the classifier itself is honestly cross-validated but its input feature is not re-derived per fold). This is distinct from the genuinely leak-free true-refit LOMO stability analysis (lines 84-119 of the same file, which does refit MOFA+ fresh on 23 mice each time) -- both `methods.tex` and `results.tex` now separate these two analyses explicitly and describe the predictability figure (62.5% accuracy, AUC~0.72) as an internal separability measure, not a nested/leakage-free prediction.
6. **Six methods/implementation mismatches, all corrected:** (a) `phase2_pathway_scores.py` does DESeq2-style median-of-ratios + log2 manually, no `pydeseq2` import anywhere -- `methods.tex`/`code_availability.tex` no longer claim PyDESeq2's own VST, and the now-orphaned `muzellec2023pydeseq2` bib entry was removed; (b) `state_experiment8_mofa.py` defaults to `seed=42`, confirmed via `grep` that every call site uses the default -- `methods.tex` no longer claims seed=0 for MOFA+; (c) the interaction permutation in `state_experiment18_factor_effects.py` is full joint relabeling of (genotype, flight), not Freedman-Lane residual permutation -- `methods.tex` corrected; (d) the regulator panel is 19 regulators, not 18 -- fixed in `results.tex` (two mentions), the Table 1 caption, and `methods.tex`; (e) `requirements.txt` was missing `scanpy`, `anndata`, `openpyxl`, `pybiomart`, `igraph`, `leidenalg` -- all added at their exact installed versions; (f) TRRUST/Hallmark gene-set fetches were live over the network on every run -- `mouse_scrna_factor_modules.py` now checks for and loads a frozen cache (`config/factor_gene_modules_frozen.json`) before fetching, only fetching and freezing on first run, verified to reproduce identical gene counts (Factor1: 426, Factor2: 253).
7. **`sample_map.py` silently ignored a requested tissue absent from the data and silently resolved duplicate mouse-tissue rows via `aggfunc="first"`.** `build_sample_map()` now raises `ValueError` for both conditions before pivoting; verified no regression against existing `PRIMARY_TISSUES`/`ALL_TISSUES` usage (24x9, 24x11 shapes unchanged) and that a deliberately invalid tissue name now raises correctly.

**Additional manuscript-language fixes applied across `abstract.tex`, `introduction.tex`, `results.tex`, `discussion.tex`, `code_availability.tex`:** "mediation analysis" replaced throughout with "conditional-association (partial-correlation) analysis" (cross-sectional partial correlations show an association survives conditioning, not that the conditioning variable causally mediates it); "statistically independent factors" replaced with "distinct latent factors, uncorrelated by construction" (MOFA factors are orthogonal by model construction, which is not the same claim as formally tested statistical independence); OSD-574 (skin) added to the Introduction's dataset list, Methods, and Data availability (it was previously used in Results but absent from all three); Reference 3 (`overbey2024inspiration4`) corrected to the real citation, Overbey et al., *Nature* 632:1145-1154 (2024), doi:10.1038/s41586-024-07639-y; Figure 5 was regenerated to replace the pseudoreplicated cell-level Cohen's-$d$ panel with the already-computed mouse-level ($N=16$) difference and its 95% bootstrap CI per cell type (all CIs cross zero, consistent with the existing "all permutation $p>0.46$" text) -- `mouse_scrna_factor_modules.py`'s `mouse_level_pseudobulk_test()` now also returns bootstrap CIs, and `plot_module_summary()` takes the mouse-level report instead of plotting raw cell-level Cohen's $d$.

**NC-readiness items addressed:** abstract trimmed from ~358 to ~200 words; Results subsection headings shortened to under ~60 characters each; the GDF15/FGF21 `\todo{}` citation resolved with two genuine references (Luan et al. 2019, *Cell*; Badman et al. 2007, *Cell Metabolism*); a corresponding-author placeholder line added to `main.tex` (cannot fabricate a real email); data-availability's accession-list `\todo{}` resolved by finalizing the list. Four `\todo{}` placeholders remain by necessity (repository URL, funding/acknowledgements, author contributions, competing interests) -- these require information only the human authors can supply and are not fabricated.

## Addendum 2026-07-21 — item 4 above (2026-07-20) superseded: "PBMC pseudobulk" is not verified astronaut-level evidence either

A later review round (2026-07-21) correctly identified that item 4's fix, above, was itself wrong. It treated the OSD-570 "PBMC Pseudobulk" cell-type label as guaranteeing a collapsed, one-value-per-astronaut statistic, and had `results.tex`/`discussion.tex`/the Fig. 6 caption/`human_validation_inspiration4.py`'s plotting code all describe it as "the more conservative, directly interpretable" STAT1 result, weighted more heavily than the CD8$^+$/other-T-cell rows. Checked directly against `results/human_validation/human1_stat_isgf3_by_celltype.csv`: the PBMC-Pseudobulk-labeled row's own adjusted $p$-value is $4.65\times10^{-152}$ -- just as impossible for a true $N=4$-astronaut test as the CD8$^+$ T cell ($2.27\times10^{-13}$) and "other T cell" ($8.97\times10^{-4}$) rows (the smallest two-sided $p$ obtainable anywhere else in this study at $N=4$ is 0.125). The cell-type label alone cannot be trusted to indicate the true replication unit. Fixed throughout: Fig. 6's STAT1 panel now hatches all four bars uniformly (no bar singled out as "safe"); `results.tex`, `discussion.tex`, and the Fig. 6 caption now say all three STAT1 rows are unverified-unit, pseudoreplication-sensitive evidence, none presented as astronaut-level support.

While tracing this, two more bugs surfaced in `human_master_validation_table.py`:
- **A relevant fourth row, "Other T Cell," was hardcoded out of the master table's STAT1 rows** (`for cell_type in ["CD8+ T Cell", "PBMC Pseudobulk"]`) with no comment explaining the omission, even though the manuscript's own prose already discusses "other T cell" alongside the other two. Added; master table total moves from 43 to **44** rows (propagated through `abstract.tex`, `results.tex`, `discussion.tex`).
- **The `bucket()` verdict classifier used naive substring matching** (`if "supports" in v.lower()`), so the STAT1 rows' own caveat text (which happened to contain the word "Supports") and a non-significant $N=4$ Alamar marker (VEGFD, $p=0.125$, whose verdict text also said "Supports") were both silently counted in the "Supports (source-level-corrected, direction-consistent)" bucket alongside the genuinely adjusted cholesterol result -- the script's own printed summary said "5" supporting rows where the manuscript's hand-written prose correctly said "1." Fixed by rewording the underlying verdict strings (no more bare "Supports"/"unexpected" for non-significant or unverified-unit rows) and reordering `bucket()`'s checks so the more specific, more caveated patterns are matched first. Rerunning now prints a summary that exactly matches the manuscript's hand-written breakdown (22 nominal / 12 null / 1 support / 1 ambiguous-direction / 3 unverified-unit / 1 directionally-consistent-non-significant / 4 directionally-unexpected-non-significant = 44).

Also fixed in the same pass: Fig. 5's own plot title said "permutation $p>0.46$" while `results.tex` said "$p\geq0.4458$" -- neither matched the current, freshly reran (seed=0, deterministic) CSV, whose true minimum is $p=0.4518$; all three now agree. Fig. 1's pipeline box claimed both factors were "robust to tissue exclusion" as a blanket statement, contradicting Factor 2's own documented QC-/WAT-dependence described everywhere else in the manuscript; reworded to point at panel b's per-factor detail instead. Fig. 1's overall title and panel c title said "cellular origin" and "human translational validation," both stronger than what the underlying analyses support (expression-context localization, not lineage tracing; exploratory compatibility testing, not validation) -- reworded to "cell-type expression context" and "exploratory human comparison."

## Phase 1 — QC audit and tissue eligibility (frozen rule)

Per tissue, fit `QC ~ genotype * flight` for every available QC variable
(library depth, mapping %, duplication, GC%, rRNA%, gene-detection rate;
RIN/extraction-batch/sequencing-batch where present in OSD-457's
metadata — not all are available, see `src/phase1_qc_audit.py` for what
was actually found). A tissue **stays in the primary network only when**:
assay preparation is consistent; no major QC variable nearly separates
one experimental group; no technical batch is confounded with
genotype-by-flight; the required animal pairing is available; count
quality is adequate. A tissue that fails is documented, not silently
dropped, and excluded per this rule — not a post hoc judgment call.

## Phase 2 — Two levels of pathway/program features

**Confirmatory feature set (~16-24 nodes)**, frozen for the primary
systems inference, defined as specific (tissue, program) pairs, not
generic per-tissue-average scores:

| Axis | Confirmatory nodes |
|---|---|
| 1. Immune-metabolic | spleen inflammatory signaling; spleen interferon signaling; liver acute-phase response; liver lipid metabolism; brown-adipose oxidative metabolism; white-adipose insulin/lipid storage |
| 2. Energy-homeostasis | liver fatty-acid oxidation; liver glycolysis/gluconeogenesis; brown-adipose thermogenesis; brown-adipose mitochondrial respiration; white-adipose lipolysis; white-adipose insulin response |
| 3. Neuro-metabolic | cerebrum oxidative stress; cerebrum synaptic/homeostatic signaling; liver mitochondrial metabolism; brown-adipose mitochondrial metabolism; white-adipose mitochondrial metabolism |
| 4. Stress-repair (cross-tissue) | oxidative stress, DNA-damage response, apoptosis, autophagy, ECM repair, tissue-remodeling — each scored per tissue across all 6 primary tissues, entered as one pooled node per program (6 programs) |

This yields exactly 6 + 6 + 5 + 6 = **23 confirmatory nodes**, within the
16-24 target. Exact gene-set assignments are in
`config/confirmatory_nodes.json` (generated once by
`src/build_confirmatory_nodes.py` and not touched afterward).

**Secondary atlas (~30-50 programs)**: reuses this session's already-
frozen 36-program, 16-family set from `../NASAOrganCordinationProject`
(Hallmark + curated Reactome/GO, covering mitochondrial respiration,
glycolysis, fatty-acid oxidation, lipid synthesis, insulin response,
inflammatory signaling, interferon response, antioxidant stress, ECM,
tissue repair, vascular/coagulation, circadian, apoptosis, DNA-damage,
bone/mineral, neuroinflammatory/synaptic-stress) — copied via
`config/secondary_atlas.json`, used only for exploratory characterization
*after* the confirmatory-node global tests pass, never as a substitute
discovery feature space.

**Two scoring methods, required to agree**: (1) mean standardized
expression of pathway genes (within tissue), (2) rank-based scoring
(singscore-style). The primary conclusion must not depend on which one
is used — see Phase 2 deliverable "score-method concordance report."

## Phase 3 — Repeated-measures mean-response atlas (baseline, not the headline)

```
score ~ genotype * flight * tissue + (1 | mouse)
```
Defines whether any headline coordination effect (Phase 4-6) occurs
alongside or independently of ordinary mean-level pathway change. A
strong systems result looks like: *network coordination changes
substantially even though individual pathway means change only modestly.*

## Phase 4 — Primary Cell Systems pilot: ground-state coordination disruption (THE GATE)

With 24 mice, group-specific network estimation is unstable, so the
primary pilot is deliberately low-dimensional and asymmetric:

1. Using only the 12 ground-control mice (genotype-adjusted/stratified),
   center each of the 23 confirmatory nodes within tissue and fit a
   regularized "normal coordination" model (shrinkage covariance or
   ridge multivariate regression) predicting each node from the rest,
   validated by leave-one-mouse-out cross-validation within the ground
   group.
2. For every mouse (ground *and* flight), compute a systemic
   dysregulation score:
   ```
   D_i = sqrt( sum_j w_j * (x_ij - xhat_ij_ground)^2 )
   ```
   where `x_ij` is mouse *i*'s observed value for node *j*, `xhat_ij_ground`
   is that node's value predicted from the ground-state model using
   mouse *i*'s other nodes, and `w_j` down-weights high-variance nodes so
   none dominates.
3. Test `D ~ genotype + flight + genotype:flight`.
4. Null: permute flight labels **within genotype**, moving each mouse's
   complete multi-tissue profile together, and **retrain the entire
   ground-state model from scratch inside every permutation** (the
   ground/flight split itself is part of what's permuted, so the model
   cannot leak flight information across the null).

**Gate criteria — continue only if all of:** global permutation p<0.05;
effect direction stable in >=80% of mouse bootstraps; removing any one
mouse does not reverse the effect; the result is not explained by one
tissue; an alternative coordination method (e.g. ridge regression vs.
shrinkage covariance) agrees. **If this gate fails, stop the project.**
Do not search for a more favorable network definition, additional
pathways, or a different algorithm.

## Phase 5 — Global differential-network test

Only runs if Phase 4 passes. 12 flight vs. 12 ground, genotype-preserving
inference, over the same 23 confirmatory nodes:
```
T_Sigma = || Sigma_flight_hat - Sigma_ground_hat ||_F
```
plus connectivity, modularity, between-axis coupling, network entropy,
and tissue-centrality changes. Null: permute flight labels within
genotype, whole-mouse blocks. **This global test must pass before any
individual edge is interpreted.**

## Phase 6 — Four prespecified axes (one FDR family)

The four axes above (immune-metabolic, energy-homeostasis, neuro-
metabolic, stress-repair), tested only after Phase 5 passes, treated as
**one confirmatory family with FDR controlled across exactly four
primary tests** — not four independent alphas. Leave-one-tissue-out
stability required per axis.

## Phase 7 — Systemic response factors

Conservative paired multi-view methods only (multilevel PCA, sparse
multiblock PLS, regularized generalized canonical correlation, tightly
constrained factor analysis) — no deep learning, no unrestricted MOFA,
no gene-level WGCNA by group, no models with many free latent
dimensions. A factor is reportable only when: stable in >=80% of mouse
bootstraps; appears under **two** reasonable factor methods (new,
stricter than this session's earlier draft); survives leave-one-mouse-out
and leave-one-tissue-out; no single pathway dominates the loading; the
genotype/flight effect's CI excludes zero.

## Phase 8 — Physiological anchoring

```
phenotype ~ genotype + flight + genotype:flight + systemic_score
```
using a small prespecified phenotype family (CBC, red-cell indices,
platelets, coagulation/fibrinolysis, body/organ weight, plasma
metabolites — from OSD-690's documented same-animal measures, subject to
verifying exact animal-level linkage first). Then explicitly **compare
predictive performance** (nested mouse-level cross-validation) of: (1)
the systemic coordination score, (2) the best single-tissue pathway
score, (3) genotype and flight alone. Call this association/prediction,
never causality. Flagship result to look for: *multi-organ coordination
predicts physiological disruption better than any individual tissue's
response.*

## Phase 9 — Freeze the discovery signature

Before opening OSD-904-916: freeze the dysregulation-score definition,
pathway memberships, feature orientations, tissue mappings, network
edges/axes, factor loadings, expected direction, and acceptance criteria.
No retraining the signature on validation data, unless a procedure here
is explicitly amended first to define a transport model.

## Phase 10 — Independent validation (OSD-904-916)

Validation hierarchy, in order: (1) flight vs. habitat ground control —
closest spaceflight-specific test; (2) habitat vs. vivarium control —
tests whether the signature is a housing artifact; (3) TERM vs. matched
controls — tests presence during flight, before reentry; (4) LAR vs.
TERM — tests whether the signature emerges, persists, or changes after
return; (5) age stratification (3 vs. 8 months) — informative, but this
project must not become another aging paper. Validated only when: the
frozen score changes in the expected direction; significant under the
prespecified contrast; direction survives animal-level bootstrap; at
least one systemic axis reproduces; not explained by housing alone;
TERM/LAR behavior is biologically interpretable. This project's
contribution must be the network-coordination dimension — GSE295428's
own paper already covers tissue-specific differences, housing effects,
and LAR/TERM expression patterns; restating those is not new.

## Phase 11 — General systems framework (packaging, not a discovery phase)

Package as a reusable paired multi-tissue workflow (working name
`OrganCoord` or `MultiTissueCoord`) accepting expression matrices by
tissue, sample metadata, subject IDs, conditions, pathway definitions,
and physiological outcomes; producing the sample-pairing audit,
tissue-specific QC, program-score matrices, repeated-measures effects,
ground-state coordination model, dysregulation scores, global
differential-network tests, axis tests, bootstrap/LOO diagnostics,
validation projections, and an HTML report. Reproducibility: Docker/
Apptainer image, pinned package versions, a workflow manager, frozen
config files, seeds, a small test dataset, unit tests. **Stubbed, not
built, in this initial pass** — see README "Status" for what's real vs.
placeholder.

## Statistical / multiple-testing families (declared up front)

- Phase 1 QC tests: per tissue, per QC variable — used for eligibility,
  not corrected as a discovery family (they gate inclusion, not claims).
- Phase 3 mean-response atlas: per confirmatory/secondary program —
  BH-FDR across the program set, reported as context, not the headline.
- Phase 4 dysregulation-score test: a single primary test (one D per
  mouse) — no correction needed, but its permutation p is the whole
  gate.
- Phase 5 global network test: a single primary test.
- Phase 6 axes: **one family of exactly four tests**, BH-FDR corrected.
- Phase 7 factors: each candidate factor's acceptance is a stability
  criterion, not a p-value family.
- Phase 8 phenotype anchoring: one family per prespecified phenotype
  list, BH-FDR corrected.

## Stopping rules

Stop after the pilot (Phase 4) if: the global coordination result is not
significant; the result depends on one mouse; it disappears under an
alternative scoring method; it depends on one tissue; tissue QC explains
the effect; no prespecified axis survives FDR (once Phase 6 is reached).
**Do not respond to a failed gate by adding pathways or network
algorithms.** If Phase 4 fails, the correct conclusion is "this dataset
does not support a stable systems-level coordination change" (Discovery
E) — report that, do not keep mining.

Continue to validation (Phase 10) only when: the global network result
(Phase 5) passes; at least one axis (Phase 6) passes FDR; the effect
survives mouse and tissue holdouts; the systemic factor (Phase 7) is
stable; physiological anchoring (Phase 8) is present or clearly feasible.

## What not to do (carried over and extended from this session's earlier drafts)

Do not: reopen the OSD-690 core-10-gene or 170-gene interaction list, or
any XBP1/Wnt/glycolysis lead; run gene-level WGCNA with six mice per
condition; infer edges without the global test passing first; call a
correlation "communication" or "signaling"; treat tissues as independent
animals; use only favorable tissues; select pathways/axes/algorithms
after looking at flight effects; present a network figure without
uncertainty or validation; force NRF2 into the headline unless a formal
network-level genotype interaction survives every rule; restate
GSE295428's own ECM-remodeling or aging conclusions as new; retrain the
frozen signature on the validation dataset without an explicit,
pre-declared transport-model amendment to this document.
