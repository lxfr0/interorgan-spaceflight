# Spaceflight Rewires Inter-Organ Coordination in a Paired Multi-Tissue Mouse Atlas

A Cell Systems/Nature Communications-oriented project asking whether
spaceflight reorganizes **coordination among organs**, not just whether
individual tissues change. **Read [`PROJECT_PROTOCOL.md`](PROJECT_PROTOCOL.md)
first** — it is the frozen preregistration (question, tissues, models,
permutation scheme, validation rules, stopping rules) and takes
precedence over anything below if they disagree.
[`NOVELTY_MATRIX.md`](NOVELTY_MATRIX.md) explains why this project does
not repeat prior findings, including this session's own earlier drafts.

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

**Phase 1 (QC audit)** — run for real. Found and root-caused a real
issue: Liver and brown adipose tissue show a flight-correlated
mapping-rate/duplication shift (BH-FDR q<0.05). Traced to GSM submission
order: **every tissue in this deposit has flight and ground samples
processed/submitted in two separate batches** — an unavoidable,
study-wide consequence of a real spaceflight mission's timeline, not a
defect specific to those two tissues. Decision (see PROJECT_PROTOCOL.md's
2026-07-19 addendum): kept the original 6 primary + 2 extended tissue
design rather than shrinking it, documented this as an irreducible
limitation, and deferred a QC-covariate sensitivity re-score to a later
pass rather than blocking on it now.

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

**Phase 4 (the pilot gate)** — implemented, debugged, and running. Two
real bugs were found and fixed before this became trustworthy: (1)
Phase 2's score-matrix rows were missing genotype/flight labels entirely
(patched retroactively rather than re-running the ~10-minute Phase 2
job); (2) `RidgeCV`'s default R² scoring is undefined for a 1-sample
leave-one-out test fold, so every single ridge fit was silently falling
back to a NaN score and emitting a warning — fixed by switching to MSE
scoring, and, separately, by fixing each node's ridge alpha once from
the true ground mice rather than re-tuning it inside every permutation
(a ~20-50x speedup, documented in the code as a deliberate, principled
simplification, not a shortcut that changes what's being tested). A
20-permutation timing test after both fixes completed in 25s (vs. an
earlier run that didn't finish in 5+ minutes for the same size) and
already showed the observed flight-vs-ground dysregulation-score
difference exceeding every null permutation. The full 2000-permutation
run was in progress at the time of writing — **check
`results/coordination/phase4_gate_summary.csv` for the final
permutation p-value before treating this as a pass**; do not proceed to
Phase 5+ without it clearing PROJECT_PROTOCOL.md's Phase 4 gate
criteria (permutation p<0.05, ≥80% bootstrap direction-stability,
survives leave-one-mouse-out, not explained by one tissue, alternative
method agrees).

**Phase 5, 6, 7** — implemented, not yet run to completion (Phase 5-6
should only be run after Phase 4's gate is confirmed passing; running
them now would violate the protocol's own sequencing rule). Phase 7's
factor-acceptance bar is stricter than this session's earlier
NASAOrganCordinationProject draft (requires agreement between PCA and
SparsePCA, not just one method).

**Phase 8 (phenotype anchoring)** — blocked, honestly: needs a
prespecified, animal-linked phenotype table not yet acquired. Refuses to
run rather than fabricate.

**Phase 9 (freeze signature)** — implemented; assembles whatever Phase
4-7 outputs exist and reports what's missing, rather than pretending
things are frozen before they're real.

**Phase 10 (independent validation)** — the metadata audit is real and
was run: 13 OSD-904-916 tissues, 749 usable ISA sample rows, 3 arms
(Space Flight/Ground Control/Vivarium Control), TERM (on-ISS, ~116
rows)/LAR (on-Earth, ~633 rows) split, 2 ages. **Important finding**: this
sample count is far larger than the ~16 mice the GEO series summary
describes for the single-cell RNA-seq arm — these ISA sheets are
dominated by the study's **miRNA-seq** assay, not scRNA-seq, and
miRNA-seq doesn't give gene-level expression this project's scoring
pipeline needs. The actual validation test functions are not built yet;
they need a pseudobulk pipeline over whichever samples turn out to be
the scRNA-seq subset, confirmed first.

**Reproducibility (Phase 11)** — `Dockerfile`, `environment.yml`,
`renv.lock` are placeholder stubs only, explicitly marked as such in
their own comments. Not validated; do not treat as a working build yet.

## Known limitations to keep in view

- The flight/batch confound described under Phase 1 applies to the
  whole dataset, not just the two flagged tissues — any flight-vs-ground
  finding here could in principle partly reflect processing batch. State
  this plainly in any eventual manuscript.
- `liver_lipid_metabolism` and 2 secondary programs were dropped by the
  scoring pipeline's gene-overlap filter; not yet root-caused.
- Phase 10's usable scRNA-seq sample size is likely much smaller than
  the raw ISA row count suggests.
