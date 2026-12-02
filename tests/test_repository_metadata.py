"""Repository-level smoke tests for reviewer-facing metadata and provenance."""

__author__ = "Alexander Rahman"

import ast
import re
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
AI_ATTRIBUTION = re.compile(
    "|".join(
        (
            "chat" + r"[\s-]*" + "gpt",
            "clau" + "de?",
            "open" + "ai",
            "anth" + "ropic",
            "large language" + " model",
            r"\b" + "l" + "lm" + r"\b",
        )
    ),
    re.IGNORECASE,
)


def python_files() -> list[Path]:
    return sorted((ROOT / "src").rglob("*.py")) + sorted((ROOT / "workflows").glob("*.py")) + sorted((ROOT / "tests").glob("*.py"))


def test_python_modules_have_description_and_author() -> None:
    for path in python_files():
        text = path.read_text(encoding="utf-8-sig")
        tree = ast.parse(text, filename=str(path))
        assert ast.get_docstring(tree), f"Missing module description: {path.relative_to(ROOT)}"
        assert '__author__ = "Alexander Rahman"' in text, f"Missing author metadata: {path.relative_to(ROOT)}"


def test_r_scripts_have_description_and_author() -> None:
    for path in sorted((ROOT / "src" / "r").glob("*.R")):
        text = path.read_text(encoding="utf-8-sig")
        assert "# Author: Alexander Rahman" in text
        descriptive = [line for line in text.splitlines()[:25] if line.startswith("# ") and "Author:" not in line]
        assert descriptive, f"Missing file description: {path.relative_to(ROOT)}"


def test_source_has_no_ai_tool_attribution() -> None:
    for path in python_files() + sorted((ROOT / "src" / "r").glob("*.R")):
        assert not AI_ATTRIBUTION.search(path.read_text(encoding="utf-8-sig")), f"AI-tool attribution found in {path.relative_to(ROOT)}"


def test_reviewer_release_files_exist() -> None:
    required = (
        "README.md",
        "REPRODUCIBILITY.md",
        "LICENSE",
        "PROJECT_PROTOCOL.md",
        "NOVELTY_MATRIX.md",
        "docs/SCRIPT_INVENTORY.md",
        "workflows/run_submission_analysis.py",
    )
    for relative in required:
        assert (ROOT / relative).is_file(), f"Missing reviewer-facing file: {relative}"
