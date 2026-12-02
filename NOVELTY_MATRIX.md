# Novelty Matrix

> **Repository publication note (2026-12-02):** This historical matrix is
> included to preserve the design audit trail referenced by
> `PROJECT_PROTOCOL.md`. The current manuscript scope and executable analysis
> index are documented in `README.md` and `REPRODUCIBILITY.md`.

Frozen alongside [`PROJECT_PROTOCOL.md`](PROJECT_PROTOCOL.md), before any
analysis, summarizing what prior publications (including this session's
own sibling repos) already addressed.

**Addendum, post-2026-07-19 reframing:** this table predates the pivot
from the Phase 1-11 ground-state/dysregulation-score pipeline (see
`README.md` Status, Gate 4B not passed) to the MOFA+-based Discovery
Project (`src/state_experiment1_matrix.py` onward) that the manuscript in
`paper/` now reports. Two rows below are stale relative to that pivot and
are corrected here rather than silently rewritten, to preserve this
file's value as a genuine pre-analysis record:
- **Inspiration4 row**: says "Not used here (mouse-only project)" --
  true when frozen, false now. The Discovery Project's human-translation
  arm extensively analyzes Inspiration4 (OSD-569/570/571/574/575) as an
  exploratory conservation test of the mouse-derived Factor 1/Factor 2
  programs (Results, "Human data show partial, program-specific
  conservation"). This was a scope expansion made after this table was
  frozen, not an oversight at the time of writing.
- **OSD-904-916 row**: "not yet built" remains accurate -- the validation
  test functions themselves still don't exist. But a claim added to
  `README.md`'s Phase 10 status in an earlier pass, that this dataset was
  *blocked* because its ISA sample sheets are "dominated by miRNA-seq,
  not scRNA-seq," was itself checked directly against the GEO deposit
  (2026-07-21) and found wrong: GSE295428 is scRNA-seq only, 229 samples,
  28 organs/tissues, raw MTX/TSV matrices available, consistent with what
  this table's own row below already said when frozen. See `README.md`'s
  corrected Phase 10 entry. There is no known data-availability blocker;
  the pseudobulk/projection pipeline is simply not built yet.

| Dataset | Design advantage | Already published | Unused opportunity (this project) |
|---|---|---|---|
| **OSD-457** (MHU-3) | Same 24 mice across 9 tissues (6 primary + 2 extended used here) | Tissue-specific inflammation, immunosuppression, erythroid biology, coagulation/thrombosis, NRF2-dependent responses (MHU-3 papers) | **Ground-state coordination modeling and systemic dysregulation scoring** — a per-mouse displacement-from-normal-coordination statistic, tested before any global network or edge-level claim |
| **OSD-690** (MHU-3 marrow) | Documented same-mission hematologic/immune/coagulation phenotypes | Immunosuppression, thrombotic microangiopathy, NRF2 rescue (Shimizu et al., *Commun Biol* 2023); QC-identifiability problem documented in `../NASAImmuneProject` | Secondary phenotype anchor only (Phase 8) — marrow assay itself excluded from primary discovery per the QC-identifiability lesson, not reopened |
| **OSD-904-916 / GSE295428** | 13 organs, single-cell RNA-seq, 3-arm design (Flight/Habitat/Vivarium control), on-ISS (TERM, n=9/67 in one accession checked) vs. on-Earth (LAR, n=57/67) euthanasia, two ages | Nat Commun 2026 paper already reports systemic ECM/tissue-remodeling changes, housing effects in some organs, distinct LAR-vs-TERM expression patterns, and age-dependent vs. age-independent immune effects (no strong overall aging acceleration) | **Validation only** (Phase 10) of a network-coordination signature frozen in OSD-457 first — not a second discovery pass, not a re-report of ECM/aging/housing findings already published. No bone tissue exists here (bone-linked claims can't be validated); WAT is split into 3 depots (SCAT/GAT/MAT) needing an explicit prespecified depot-matching choice; single-cell, needs pseudobulk (not yet built); a 2026-04-22 GEO erratum reassigned some samples' labels to "unknown" — must be dropped, not silently kept |
| **`../NASAOrganCordinationProject`** (this session, same data) | Same OSD-457 resource, already built sample map, gene-ID mapping, 36-program secondary atlas, mixed-model/factor-analysis code | An unrestricted per-program 8x8 tissue-tissue correlation scan (no global test gating it), plus a preliminary (unstable, <0.8 bootstrap) 3-factor MFA-PCA run | **Not reused as a result** — this repo reuses its generic infrastructure (metadata parsing, gene mapping, permutation/bootstrap helpers) but starts network/coordination inference fresh, gated by the Phase 4 ground-state pilot before any global or edge-level test, which that repo's draft never did |
| **OSD-402-405** | Young/old, multiple immune compartments (femur, humerus, PBMC, spleen) | Marrow aging and impaired recovery (RRRM-2 preprint) | Reserved as a fallback direction only if this project's Phase 4 gate fails outright |
| **OSD-689** | Gravity x stimulation x treatment, single-cell | Inflammaging, interferon suppression, cytokines, TLR7/8, quercetin reversal | Not used here |
| **Inspiration4** | Human longitudinal multi-omics | Extensive molecular/immune atlas already published | Not used here (mouse-only project) |

## Why this rules out repeating prior work

- This project's unit of interpretation is a cross-tissue *relationship*
  and a per-mouse *displacement from a learned normal coordination
  state* — not a gene, a tissue mean, or an unrestricted correlation
  scan. None of the gene-level findings from `../NASAProject` or
  `../NASAImmuneProject` (IGFBP2, Xbp1, the OSD-690 core-10/170-gene
  interaction list) are reused or reopened.
- `../NASAOrganCordinationProject`'s own first-draft network scan and
  preliminary (unstable) factor result are explicitly **not** treated as
  a finding to build on — this project reruns the question with a
  properly gated design (ground-state model -> dysregulation score ->
  permutation gate -> global test -> axes), not a continuation of that
  draft's numbers.
- GSE295428's own paper already covers ECM remodeling, tissue-remodeling
  programs, housing effects, and age-dependent vs. age-independent
  responses across its 13 organs — this project's only legitimate use of
  that dataset is validating a signature discovered independently in
  OSD-457 first.
