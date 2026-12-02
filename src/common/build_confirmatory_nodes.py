"""One-time freeze of the Phase 2 confirmatory feature set (~16-24 nodes),
per PROJECT_PROTOCOL.md's four prespecified axes. Each node is a
(tissue, program) pair for axes 1-3, or a single program pooled across
the 6 primary tissues for axis 4 ("stress-repair"). Frozen before any
flight effect is inspected; writes config/confirmatory_nodes.json.
Re-running this script regenerates that file and invalidates any Phase 2+
results computed against a prior version.

Two gene sets could not be found under an exact name in Enrichr's
Hallmark/Reactome/KEGG libraries and were substituted with a documented,
defensible proxy rather than left out:
- "liver acute-phase response": no Reactome/Hallmark set named "acute
  phase response" exists. Substituted with KEGG's "Complement and
  coagulation cascades" -- complement and coagulation proteins are the
  classic hepatocyte-synthesized acute-phase proteins, so this is a
  reasonable proxy, not an arbitrary swap.
- "brown-adipose thermogenesis": KEGG_2021_Human's "Thermogenesis" set
  is used (not present in Hallmark/Reactome).
"""

__author__ = "Alexander Rahman"
import json
import re
from pathlib import Path

import requests

ENRICHR_URL = "https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName={library}"
OUT_PATH = Path(__file__).resolve().parents[2] / "config" / "confirmatory_nodes.json"

# {node_name: (axis, tissue_or_None_for_pooled, library, gene_set_name)}
# tissue names match src/common/sample_map.py's canonical PRIMARY_TISSUES.
NODES = {
    # Axis 1: immune-metabolic
    "spleen_inflammatory_signaling": ("immune_metabolic", "Spleen", "MSigDB_Hallmark_2020", "Inflammatory Response"),
    "spleen_interferon_signaling": ("immune_metabolic", "Spleen", "MSigDB_Hallmark_2020", "Interferon Gamma Response"),
    "liver_acute_phase_response": ("immune_metabolic", "Liver", "KEGG_2021_Human", "Complement and coagulation cascades"),
    "liver_lipid_metabolism": ("immune_metabolic", "Liver", "Reactome_2022", "Metabolism Of Lipids R-HSA-556833"),
    "brown_adipose_oxidative_metabolism": ("immune_metabolic", "brown adipose tissue", "MSigDB_Hallmark_2020", "Oxidative Phosphorylation"),
    "white_adipose_insulin_lipid_storage": ("immune_metabolic", "white adipose tissue", "MSigDB_Hallmark_2020", "Adipogenesis"),
    # Axis 2: energy-homeostasis
    "liver_fatty_acid_oxidation": ("energy_homeostasis", "Liver", "Reactome_2022", "Mitochondrial Fatty Acid Beta-Oxidation R-HSA-77289"),
    "liver_glycolysis_gluconeogenesis": ("energy_homeostasis", "Liver", "MSigDB_Hallmark_2020", "Glycolysis"),
    "brown_adipose_thermogenesis": ("energy_homeostasis", "brown adipose tissue", "KEGG_2021_Human", "Thermogenesis"),
    "brown_adipose_mitochondrial_respiration": ("energy_homeostasis", "brown adipose tissue", "Reactome_2022", "Citric Acid (TCA) Cycle And Respiratory Electron Transport R-HSA-1428517"),
    "white_adipose_lipolysis": ("energy_homeostasis", "white adipose tissue", "Reactome_2022", "NR1H2 And NR1H3 Regulate Gene Expression Linked To Triglyceride Lipolysis In Adipose R-HSA-9031528"),
    "white_adipose_insulin_response": ("energy_homeostasis", "white adipose tissue", "Reactome_2022", "Signaling By Insulin Receptor R-HSA-74752"),
    # Axis 3: neuro-metabolic
    "cerebrum_oxidative_stress": ("neuro_metabolic", "Cerebrum", "MSigDB_Hallmark_2020", "Reactive Oxygen Species Pathway"),
    "cerebrum_synaptic_homeostatic_signaling": ("neuro_metabolic", "Cerebrum", "Reactome_2022", "Neuronal System R-HSA-112316"),
    "liver_mitochondrial_metabolism": ("neuro_metabolic", "Liver", "Reactome_2022", "Citric Acid (TCA) Cycle And Respiratory Electron Transport R-HSA-1428517"),
    "brown_adipose_mitochondrial_metabolism": ("neuro_metabolic", "brown adipose tissue", "MSigDB_Hallmark_2020", "Oxidative Phosphorylation"),
    "white_adipose_mitochondrial_metabolism": ("neuro_metabolic", "white adipose tissue", "Reactome_2022", "Citric Acid (TCA) Cycle And Respiratory Electron Transport R-HSA-1428517"),
    # Axis 4: stress-repair, pooled across all 6 primary tissues (tissue=None)
    "oxidative_stress": ("stress_repair", None, "MSigDB_Hallmark_2020", "Reactive Oxygen Species Pathway"),
    "dna_damage_response": ("stress_repair", None, "MSigDB_Hallmark_2020", "DNA Repair"),
    "apoptosis": ("stress_repair", None, "MSigDB_Hallmark_2020", "Apoptosis"),
    "autophagy": ("stress_repair", None, "Reactome_2022", "Autophagy R-HSA-9612973"),
    "ecm_repair": ("stress_repair", None, "Reactome_2022", "Extracellular Matrix Organization R-HSA-1474244"),
    "tissue_remodeling": ("stress_repair", None, "Reactome_2022", "Degradation Of Extracellular Matrix R-HSA-1474228"),
}


def normalize(name: str) -> str:
    return re.sub(r"\s+", " ", name).strip().lower()


def fetch_library(library: str) -> dict[str, tuple[str, list[str]]]:
    resp = requests.get(ENRICHR_URL.format(library=library), timeout=60)
    resp.raise_for_status()
    sets = {}
    for line in resp.text.strip().split("\n"):
        fields = line.split("\t")
        name, genes = fields[0], [g for g in fields[2:] if g]
        sets[normalize(name)] = (name, genes)
    return sets


def main():
    needed_libraries = {lib for _, _, lib, _ in NODES.values()}
    cache = {lib: fetch_library(lib) for lib in needed_libraries}

    nodes_out = {}
    missing = []
    for node_name, (axis, tissue, library, set_name) in NODES.items():
        key = normalize(set_name)
        if key not in cache[library]:
            missing.append((library, set_name))
            continue
        original_name, genes = cache[library][key]
        nodes_out[node_name] = {
            "axis": axis,
            "tissue": tissue,  # None means pooled across the 6 primary tissues
            "source": f"{library}::{original_name}",
            "genes": genes,
        }

    if missing:
        raise SystemExit(f"Gene set names not found, fix NODES: {missing}")

    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(nodes_out, indent=1))
    by_axis = {}
    for info in nodes_out.values():
        by_axis[info["axis"]] = by_axis.get(info["axis"], 0) + 1
    print(f"Froze {len(nodes_out)} confirmatory nodes across {len(by_axis)} axes -> {OUT_PATH}")
    for axis, n in by_axis.items():
        print(f"  {axis}: {n}")


if __name__ == "__main__":
    main()
