"""Phase-by-phase pipeline orchestrator. See PROJECT_PROTOCOL.md for what
each phase does and the stopping/continuation rules between them.

Usage:
    python workflows/run_pipeline.py --phase 1
    python workflows/run_pipeline.py --phase 1 2 3
    python workflows/run_pipeline.py --phase all
"""

__author__ = "Alexander Rahman"
import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))


def phase0():
    print("Phase 0 is a frozen document, not code -- see PROJECT_PROTOCOL.md and NOVELTY_MATRIX.md.")


def phase1():
    from pipeline.phase1_qc_audit import run_phase1_qc_audit

    run_phase1_qc_audit()


def phase2():
    from pipeline.phase2_pathway_scores import run_phase2

    run_phase2()


def phase3():
    from pipeline.phase3_mean_response_atlas import run_phase3

    run_phase3()


def phase4():
    from pipeline.phase4_ground_state_pilot import run_phase4

    result = run_phase4()
    print(
        "\nGATE (PROJECT_PROTOCOL.md Phase 4): continue to Phase 5+ only if "
        f"permutation_p<0.05 (got {result['permutation_p']:.4f}) AND bootstrap/"
        "leave-one-mouse-out/alternative-method checks (run separately, see "
        "results/coordination/) also hold. If this fails, STOP -- do not add "
        "pathways or network algorithms to chase significance."
    )


def phase5():
    from pipeline.phase5_global_network_test import run_phase5

    run_phase5()
    print("\nOnly proceed to Phase 6 if this global test's permutation_p<0.05.")


def phase6():
    from pipeline.phase6_axis_tests import run_phase6

    run_phase6()


def phase7():
    from pipeline.phase7_systemic_factors import run_phase7

    run_phase7()


def phase8():
    from pipeline.phase8_phenotype_anchoring import anchor_test  # noqa: F401

    raise SystemExit("Phase 8 needs a prespecified phenotype table first -- see src/pipeline/phase8_phenotype_anchoring.py.")


def phase9():
    from pipeline.phase9_freeze_signature import run_phase9

    run_phase9()


def phase10():
    from pipeline.phase10_independent_validation import audit

    audit()
    print("\nOnly the metadata audit is runnable so far -- see src/pipeline/phase10_independent_validation.py.")


PHASES = {0: phase0, 1: phase1, 2: phase2, 3: phase3, 4: phase4, 5: phase5, 6: phase6, 7: phase7, 8: phase8, 9: phase9, 10: phase10}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", nargs="+", default=["all"], help="Phase number(s), or 'all'")
    args = parser.parse_args()

    phases = list(PHASES) if args.phase == ["all"] else [int(p) for p in args.phase]
    for p in phases:
        print(f"\n=== Phase {p} ===")
        PHASES[p]()


if __name__ == "__main__":
    main()
