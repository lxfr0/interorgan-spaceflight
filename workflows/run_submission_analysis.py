"""Reviewer-facing stage runner for the analysis reported in the manuscript.

The runner provides a single ordered index over the existing analysis scripts.
It can validate a release, list or dry-run commands, and execute selected stages
after the public datasets have been placed in the documented local paths.
"""

__author__ = "Alexander Rahman"

import argparse
import os
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Stage:
    name: str
    description: str
    commands: tuple[tuple[str, ...], ...]


def py(script: str, *args: str) -> tuple[str, ...]:
    return (sys.executable, script, *args)


STAGES = (
    Stage(
        "discovery",
        "OSD-457 QC, pathway scoring, state-matrix construction, latent factors, and robustness",
        tuple(py(script) for script in (
            "src/pipeline/phase1_qc_audit.py",
            "src/pipeline/phase2_pathway_scores.py",
            "src/discovery/state_experiment1_matrix.py",
            "src/discovery/state_experiment2_discovery.py",
            "src/discovery/state_experiment6_qc_residualization.py",
            "src/discovery/state_experiment7_qc_corrected_rerun.py",
            "src/discovery/state_experiment8_mofa.py",
            "src/discovery/state_experiment9_mofa_interpret.py",
            "src/discovery/state_experiment10_nmf.py",
            "src/discovery/state_experiment11_sparse_pca.py",
            "src/discovery/state_experiment12_factor2_interpret.py",
            "src/discovery/state_experiment13_score_validation.py",
            "src/discovery/state_experiment18_factor_effects.py",
            "src/discovery/state_experiment19_factor2_stability.py",
            "src/discovery/state_experiment23_geno_flight_interaction.py",
            "src/discovery/state_experiment34_factor2_lomo_validation.py",
            "src/discovery/state_experiment35_mofa_robustness_variants.py",
            "src/discovery/state_experiment36_loto_multiseed.py",
        )),
    ),
    Stage(
        "interpretation",
        "Regulator, gene-enrichment, HIF1A/cholesterol, and mTORC1 interpretation",
        tuple(py(script) for script in (
            "src/discovery/state_experiment14_regulators.py",
            "src/discovery/state_experiment15_hif1a_direction.py",
            "src/discovery/state_experiment16_expanded_regulators.py",
            "src/discovery/state_experiment17_gene_enrichment.py",
            "src/discovery/state_experiment25_hypoxia_score.py",
            "src/discovery/state_experiment27_more_regulators.py",
            "src/discovery/state_experiment28_two_axis_map.py",
            "src/discovery/state_experiment29_final_regulator_ranking.py",
            "src/discovery/state_experiment30_hif1a_cholesterol.py",
            "src/discovery/state_experiment31_hif1a_cholesterol_bridge.py",
            "src/discovery/state_experiment32_mtorc1_mechanism.py",
            "src/discovery/state_experiment33_mtorc1_gene_overlap_robustness.py",
        )),
    ),
    Stage(
        "single-cell",
        "Bone-marrow atlas, factor-module localization, and mouse-level robustness",
        tuple(py(script) for script in (
            "src/single_cell/mouse_scrna_atlas.py",
            "src/single_cell/mouse_scrna_factor_modules.py",
            "src/single_cell/mouse_scrna_robustness_checks.py",
        )),
    ),
    Stage(
        "replication",
        "Frozen GSE295428 projection, exact tests, specificity, and expanded tissues",
        (
            py("src/replication/gse295428_metadata_audit.py"),
            py("src/replication/gse295428_replication.py", "download"),
            py("src/replication/gse295428_replication.py", "pseudobulk"),
            py("src/replication/gse295428_replication.py", "score"),
            py("src/replication/gse295428_replication.py", "test"),
            py("src/replication/gse295428_replication.py", "sensitivity"),
            py("src/replication/gse295428_replication.py", "robustness"),
            py("src/replication/gse295428_specificity_gate.py"),
            py("src/replication/gse295428_composition_activation_analysis.py"),
            py("src/replication/gse295428_expanded_tissue_analysis.py", "download"),
            py("src/replication/gse295428_expanded_tissue_analysis.py", "pseudobulk"),
            py("src/replication/gse295428_expanded_tissue_analysis.py", "analyze"),
        ),
    ),
    Stage(
        "human",
        "Exploratory astronaut comparisons and consolidated validation table",
        tuple(py(script) for script in (
            "src/human_validation/human_validation_inspiration4.py",
            "src/human_validation/human_factor1_deep_validation.py",
            "src/human_validation/human_osd569_longread_validation.py",
            "src/human_validation/human_osd574_spatial_validation.py",
            "src/human_validation/human_master_validation_table.py",
        )),
    ),
    Stage(
        "figures",
        "Main/Supplementary figures and Source Data workbook from result tables",
        tuple(py(script) for script in (
            "src/figures/plot_study_overview.py",
            "src/discovery/state_experiment28_two_axis_map.py",
            "src/figures/plot_fig3_factor1_structure.py",
            "src/single_cell/mouse_scrna_factor_modules.py",
            "src/figures/plot_fig6_bat_replication.py",
            "src/figures/plot_fig6_expanded_forest.py",
            "src/human_validation/human_validation_inspiration4.py",
            "src/human_validation/human_factor1_deep_validation.py",
            "src/figures/plot_fig3_corrected.py",
            "src/figures/build_source_data_workbook.py",
        )),
    ),
)


REQUIRED_RELEASE_FILES = (
    "README.md",
    "REPRODUCIBILITY.md",
    "LICENSE",
    "PROJECT_PROTOCOL.md",
    "NOVELTY_MATRIX.md",
    "requirements.txt",
    "config/secondary_atlas.json",
    "config/factor_gene_modules_frozen.json",
    "config/gse295428_replication_spec.json",
    "results/state_matrix/experiment8_mofa_factor_scores.csv",
    "results/state_matrix/experiment8_mofa_loadings.csv",
    "results/state_matrix/experiment9_factor_flight_tests.csv",
    "results/state_matrix/experiment35_robustness_summary.csv",
    "results/state_matrix/experiment36_leave_one_tissue_out.csv",
    "results/mouse_scrna/factor_module_mouse_level_scores.csv",
    "results/gse295428_replication/factor1_mouse_scores.csv",
    "results/gse295428_replication/primary_exact_test.csv",
    "results/gse295428_replication/expanded_tissue_projection_results.csv",
    "results/human_validation/master_cross_dataset_factor_validation_table.csv",
)


def command_text(command: tuple[str, ...]) -> str:
    display = ("python", *command[1:]) if Path(command[0]).resolve() == Path(sys.executable).resolve() else command
    return " ".join(display)


def list_stages(stages: tuple[Stage, ...] = STAGES) -> None:
    for stage in stages:
        print(f"\n[{stage.name}] {stage.description}")
        for command in stage.commands:
            print(f"  {command_text(command)}")


def check_release() -> None:
    missing = [path for path in REQUIRED_RELEASE_FILES if not (ROOT / path).is_file()]
    for stage in STAGES:
        for command in stage.commands:
            script = command[1]
            if not (ROOT / script).is_file():
                missing.append(script)
    if missing:
        raise SystemExit("Missing required release files:\n  " + "\n  ".join(sorted(set(missing))))
    print(f"PASS: {len(REQUIRED_RELEASE_FILES)} required release files are present")
    print(f"PASS: {sum(len(stage.commands) for stage in STAGES)} indexed analysis commands resolve")
    print("PASS: reviewer-facing release layout is complete")


def selected_stages(names: list[str] | None, run_all: bool) -> tuple[Stage, ...]:
    if run_all:
        return STAGES
    wanted = set(names or [])
    return tuple(stage for stage in STAGES if stage.name in wanted)


def run(stages: tuple[Stage, ...], dry_run: bool) -> None:
    env = os.environ.copy()
    src_path = str(ROOT / "src")
    env["PYTHONPATH"] = src_path + os.pathsep + env.get("PYTHONPATH", "")
    for stage in stages:
        print(f"\n=== {stage.name}: {stage.description} ===")
        for command in stage.commands:
            print(f"> {command_text(command)}", flush=True)
            if not dry_run:
                subprocess.run(command, cwd=ROOT, env=env, check=True)


def main() -> None:
    choices = [stage.name for stage in STAGES]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true", help="List the ordered stages and commands")
    parser.add_argument("--check", action="store_true", help="Validate release files without running analyses")
    parser.add_argument("--stage", nargs="+", choices=choices, help="Run one or more named stages")
    parser.add_argument("--all", action="store_true", help="Run every stage in submission order")
    parser.add_argument("--dry-run", action="store_true", help="Print selected commands without executing them")
    args = parser.parse_args()

    if args.check:
        check_release()
    if args.list:
        list_stages()
    stages = selected_stages(args.stage, args.all)
    if stages:
        run(stages, args.dry_run)
    if not (args.check or args.list or stages):
        parser.print_help()


if __name__ == "__main__":
    main()
