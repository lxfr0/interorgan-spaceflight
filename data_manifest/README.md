# Data manifest

## Dataset and file manifest

**OSD-457** (GLDS-457), MHU-3 mission, mouse. Copied from
`../NASAImmuneProject/data/raw/OSD-457/` via `src/download_osdr.py`
(provenance: that project only used the spleen slice; see its own
`data/raw/OSD-457/` for the original download). Files copied into
`data/raw/OSD-457/` (gitignored, regenerate with
`python src/download_osdr.py 457`):

- `counts_all_tissues.csv` — 57,186 genes x 192 samples, all 9 collected
  tissues, raw counts.
- `runsheet.csv` — ISA sample sheet: mouse ID (`Source Name`), genotype,
  flight, tissue per sample.
- `qc_metrics_all.csv` — per-sample QC (library depth, mapping %,
  duplication, GC%, rRNA%, gene-detection rate; see Phase 1 QC audit for
  which of PROJECT_PROTOCOL.md's requested QC variables are actually
  present here — RIN, extraction batch, and sequencing batch are **not**
  populated in this deposit's metadata).
- `ISA/`, `ISA.zip` — full ISA-Tab investigation/study/assay metadata.

## Animal-by-tissue availability matrix

`animal_by_tissue_matrix.csv` (built by `src/sample_map.py`), verified
2026-07-19:

- 24 mice: `MHU3_FL01`-`FL12` (Space Flight), `MHU3_GC01`-`GC12` (Ground
  Control). Balanced 12 Wild Type / 12 Nrf2KO, 6/6 split within each arm.
- **Primary tissues (6, full 24-mouse coverage):** Spleen, Cerebrum,
  Liver, Temporal Bone, brown adipose tissue, white adipose tissue.
- **Extended tissues (2, partial coverage):** Kidney (12/24), Mandibular
  bone (12/24) — a real gap in the deposit, not a QC artifact; the 12
  mice covered differ between the two tissues (verified, not the same 12
  both times).
- **Excluded:** thymus (present in this deposit, n=24, but excluded per
  protocol for library-selection-method inconsistency with the
  poly(A)-selected primary/extended set); bone marrow (not part of
  OSD-457 at all — excluded in spirit per the OSD-690 QC-identifiability
  problem documented in `../NASAImmuneProject`).

## Phase 1 QC audit result (see PROJECT_PROTOCOL.md's 2026-07-19 addendum)

`tissue_eligibility.csv` and `../results/qc/phase1_qc_report.csv` (built
by `src/phase1_qc_audit.py`) show Liver, brown adipose tissue, and
Mandibular bone each have one or more QC metrics that differ by flight
status at BH-FDR q<0.05. Root-cause investigation (GSM submission-order
blocking, checked per tissue) found flight/ground processing batch is
confounded with flight status **study-wide, in every tissue** — an
irreducible feature of how a real spaceflight mission's samples are
collected, not a defect specific to these tissues. The 6 primary + 2
extended tissue design is kept as originally specified; see the addendum
for the full reasoning and the Phase 2 sensitivity mitigation.

## Study-design diagram

```
                 24 MHU-3 mice
        (12 Wild Type, 12 Nrf2-KO;
       12 Space Flight, 12 Ground Control)
                       |
   -----------------------------------------------
   |         |          |         |        |      |      |          |
Spleen   Cerebrum    Liver   Temporal  Brown WAT  White WAT  Kidney  Mandibular
(n=24)    (n=24)     (n=24)  Bone(24)  (n=24)     (n=24)    (n=12)   bone(n=12)
   \_________________________________/            \__________________/
         primary 6-tissue network                extended (+2) network

   thymus (n=24, excluded: library-selection mismatch)
   bone marrow (not in OSD-457; excluded per OSD-690 QC lesson)
```

See `NOVELTY_MATRIX.md` for what prior publications (this session's own
sibling repos, plus GSE295428) already covered, and
`PROJECT_PROTOCOL.md` for the frozen analysis plan this manifest feeds.
