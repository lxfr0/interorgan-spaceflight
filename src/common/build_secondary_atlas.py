"""One-time freeze of the Phase 2 *secondary* atlas (~30-50 programs),
per PROJECT_PROTOCOL.md's "Secondary atlas" section -- used only for
exploratory characterization after the confirmatory-node global tests
(Phase 5-6) pass, never as a substitute discovery feature space.

Reused as-is from ../NASAOrganCordinationProject (same 16 families:
mitochondrial respiration, glycolysis, fatty-acid oxidation, lipid
synthesis, insulin response, inflammatory signaling, interferon
response, antioxidant stress, extracellular matrix, tissue repair,
vascular/coagulation biology, circadian regulation, apoptosis,
DNA-damage response, bone/mineral homeostasis, neuroinflammatory and
synaptic stress) -- config/secondary_atlas.json was copied directly from
that repo's pathways/pathway_programs_frozen.json. Re-running this
script here regenerates config/secondary_atlas.json independently and
will re-fetch from Enrichr (results should match, since the frozen
selection below is unchanged).

Sources: Enrichr-hosted MSigDB_Hallmark_2020, a curated subset of
Reactome_2022 (bone/mineral and neuro-synaptic families also draw from
GO_Biological_Process_2023 since Hallmark/Reactome coverage is thin
there). Gene sets come back as human gene symbols; mouse-symbol
conversion happens later, in Phase 2 scoring.
"""

__author__ = "Alexander Rahman"
import json
import re
from pathlib import Path

import requests

ENRICHR_URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={library}"
OUT_PATH = Path(__file__).resolve().parents[2] / "config" / "secondary_atlas.json"

# {family: [(source_library, exact_or_normalized_name), ...]}. ~2-3 sets per
# family, chosen by category before any flight-effect was inspected, not by
# strength of an observed hit.
FAMILIES = {
    "mitochondrial_respiration": [
        ("MSigDB_Hallmark_2020", "Oxidative Phosphorylation"),
        ("Reactome_2022", "Citric Acid (TCA) Cycle And Respiratory Electron Transport R-HSA-1428517"),
    ],
    "glycolysis": [
        ("MSigDB_Hallmark_2020", "Glycolysis"),
        ("Reactome_2022", "Glycolysis R-HSA-70171"),
    ],
    "fatty_acid_oxidation": [
        ("MSigDB_Hallmark_2020", "Fatty Acid Metabolism"),
        ("Reactome_2022", "Mitochondrial Fatty Acid Beta-Oxidation R-HSA-77289"),
    ],
    "lipid_synthesis": [
        ("MSigDB_Hallmark_2020", "Cholesterol Homeostasis"),
        ("Reactome_2022", "Cholesterol Biosynthesis R-HSA-191273"),
    ],
    "insulin_response": [
        ("MSigDB_Hallmark_2020", "PI3K/AKT/mTOR Signaling"),
        ("Reactome_2022", "Signaling By Insulin Receptor R-HSA-74752"),
    ],
    "inflammatory_signaling": [
        ("MSigDB_Hallmark_2020", "TNF-alpha Signaling via NF-kB"),
        ("MSigDB_Hallmark_2020", "Inflammatory Response"),
        ("Reactome_2022", "Cytokine Signaling In Immune System R-HSA-1280215"),
    ],
    "interferon_response": [
        ("MSigDB_Hallmark_2020", "Interferon Alpha Response"),
        ("MSigDB_Hallmark_2020", "Interferon Gamma Response"),
    ],
    "antioxidant_stress": [
        ("MSigDB_Hallmark_2020", "Reactive Oxygen Species Pathway"),
        ("Reactome_2022", "Detoxification Of Reactive Oxygen Species R-HSA-3299685"),
    ],
    "extracellular_matrix": [
        ("Reactome_2022", "Extracellular Matrix Organization R-HSA-1474244"),
        ("Reactome_2022", "Collagen Formation R-HSA-1474290"),
    ],
    "tissue_repair": [
        ("Reactome_2022", "Signaling By TGF-beta Receptor Complex R-HSA-170834"),
        ("Reactome_2022", "TGF-beta Receptor Signaling Activates SMADs R-HSA-2173789"),
    ],
    "vascular_coagulation": [
        ("MSigDB_Hallmark_2020", "Coagulation"),
        ("Reactome_2022", "Hemostasis R-HSA-109582"),
        ("Reactome_2022", "Platelet Activation, Signaling And Aggregation R-HSA-76002"),
    ],
    "circadian_regulation": [
        ("Reactome_2022", "Circadian Clock R-HSA-400253"),
        ("Reactome_2022", "BMAL1:CLOCK,NPAS2 Activates Circadian Gene Expression R-HSA-1368108"),
    ],
    "apoptosis": [
        ("MSigDB_Hallmark_2020", "Apoptosis"),
        ("Reactome_2022", "Apoptosis R-HSA-109581"),
    ],
    "dna_damage_response": [
        ("MSigDB_Hallmark_2020", "DNA Repair"),
        ("MSigDB_Hallmark_2020", "p53 Pathway"),
    ],
    "bone_mineral_homeostasis": [
        ("Reactome_2022", "RUNX2 Regulates Bone Development R-HSA-8941326"),
        ("Reactome_2022", "RUNX2 Regulates Osteoblast Differentiation R-HSA-8940973"),
        ("Reactome_2022", "Vitamin D (Calciferol) Metabolism R-HSA-196791"),
    ],
    "neuroinflammatory_synaptic_stress": [
        ("Reactome_2022", "Neuronal System R-HSA-112316"),
        ("GO_Biological_Process_2023", "Microglial Cell Activation (GO:0001774)"),
        ("GO_Biological_Process_2023", "Regulation Of Neuroinflammatory Response (GO:0150077)"),
    ],
}


def normalize(name: str) -> str:
    return re.sub(r"\s+", " ", name).strip().lower()


def fetch_library(library: str) -> dict[str, list[str]]:
    resp = requests.get(ENRICHR_URL.format(library=library), timeout=60)
    resp.raise_for_status()
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        name, genes = fields[0], [g for g in fields[2:] if g]
        sets[normalize(name)] = (name, genes)
    return sets


def main():
    needed_libraries = {lib for entries in FAMILIES.values() for lib, _ in entries}
    cache = {lib: fetch_library(lib) for lib in needed_libraries}

    programs = {}
    missing = []
    for family, entries in FAMILIES.items():
        for library, name in entries:
            key = normalize(name)
            if key not in cache[library]:
                missing.append((library, name))
                continue
            original_name, genes = cache[library][key]
            prefix = {"MSigDB_Hallmark_2020": "HALLMARK", "Reactome_2022": "REACTOME", "GO_Biological_Process_2023": "GO"}[library]
            programs[f"{prefix}::{original_name}"] = {"category": family, "genes": genes}

    if missing:
        raise SystemExit(f"Gene set names not found, fix FAMILIES: {missing}")

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(programs, indent=1))
    by_family = {}
    for info in programs.values():
        by_family[info["category"]] = by_family.get(info["category"], 0) + 1
    print(f"Froze {len(programs)} programs across {len(by_family)} families -> {OUT_PATH}")
    for family, n in by_family.items():
        print(f"  {family}: {n}")


if __name__ == "__main__":
    main()
