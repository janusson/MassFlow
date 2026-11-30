"""Configuration examples in the documentation must validate against the schema.

Release-verification regression (independent review finding C-01): several
copy-paste examples used keys that do not exist (``input.file_path``,
``similarity.tolerance_unit``) or an invalid query format, so the strict
configuration loader rejected them. Only blocks deliberately showing an error
are exempt, and they are listed explicitly.
"""

from __future__ import annotations

import copy
import re
from pathlib import Path

import pytest
import yaml

from MassFlow.config import MassFlowConfig

REPO = Path(__file__).resolve().parents[1]
SECTIONS = set(MassFlowConfig.model_fields)
BASE = {
    "project": {"output_directory": "results"},
    "input": {"input_path": "query.mzML", "library_path": "library.msp"},
}
# Blocks that intentionally demonstrate a validation error.
INTENTIONAL_ERRORS = {("docs/user-guide/configuration.md", "ms2_tolerence")}


def _config_blocks() -> list[tuple[str, int, str]]:
    files = [REPO / "README.md", *sorted((REPO / "docs").rglob("*.md"))]
    blocks = []
    for path in files:
        relative = path.relative_to(REPO).as_posix()
        if relative.startswith(
            ("docs/superpowers/", "docs/validation/release-0.1.0a1/")
        ):
            continue
        text = path.read_text()
        for match in re.finditer(r"```ya?ml[^\n]*\n(.*?)```", text, re.S):
            line = text[: match.start()].count("\n") + 1
            blocks.append((relative, line, match.group(1)))
    return blocks


@pytest.mark.parametrize(
    ("relative", "line", "block"),
    _config_blocks(),
    ids=lambda value: str(value)[:40],
)
def test_documented_configuration_examples_validate(
    relative: str, line: int, block: str
) -> None:
    data = yaml.safe_load(block)
    if not isinstance(data, dict) or not set(data) & SECTIONS:
        pytest.skip("not a MassFlow configuration block")
    if any(relative == path and marker in block for path, marker in INTENTIONAL_ERRORS):
        with pytest.raises(Exception):
            MassFlowConfig.model_validate({**BASE, **data})
        return
    assert set(data) <= SECTIONS, (
        f"{relative}:{line}: unknown sections {set(data) - SECTIONS}"
    )
    merged = copy.deepcopy(BASE)
    for section, values in data.items():
        if isinstance(values, dict):
            merged.setdefault(section, {}).update(values)
        else:
            merged[section] = values
    MassFlowConfig.model_validate(merged)
