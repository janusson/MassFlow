"""The configuration wizard writes exactly what the user explicitly chose.

Release-verification regression (independent review finding C-03): the wizard
asked for a noise threshold and a minimum peak count but never enabled the
corresponding filters, so the values were silently inert. It also described
the uncalibrated q-value cutoff as an "FDR threshold" and its default
algorithm differed from the model and ``massflow init`` default. Since the
1.0 owner decision all three default to modified cosine, and
``test_wizard_init_and_model_share_the_default_algorithm`` keeps them aligned.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import pytest
import yaml

from MassFlow import wizard
from MassFlow.config import MassFlowConfig


def _script(monkeypatch: pytest.MonkeyPatch, answers: dict[str, Any]) -> list[str]:
    """Answer prompts by substring of their text; unmatched prompts take defaults."""
    asked: list[str] = []

    def _answer(prompt: str, *args: Any, default: Any = None, **kwargs: Any) -> Any:
        asked.append(prompt)
        for fragment, value in answers.items():
            if fragment in prompt:
                return value
        return default

    for prompt_class in (
        wizard.Prompt,
        wizard.IntPrompt,
        wizard.FloatPrompt,
        wizard.Confirm,
    ):
        monkeypatch.setattr(prompt_class, "ask", staticmethod(_answer))
    return asked


def _run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, answers: dict[str, Any]
) -> dict:
    base = {"experimental spectra": "q.mzML", "reference library": "lib.msp"}
    asked = _script(monkeypatch, {**base, **answers})
    output = tmp_path / "config.yaml"
    wizard.run_config_wizard(output)
    data = yaml.safe_load(output.read_text())
    MassFlowConfig.model_validate(data)
    data["_asked"] = asked
    return data


def test_defaults_enable_no_filters_and_use_modified_cosine(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data = _run(tmp_path, monkeypatch, {})
    assert data["processing"]["filter_by_intensity"] is False
    assert data["processing"]["filter_min_peaks"] is False
    assert "noise_threshold" not in data["processing"]
    assert "min_peaks" not in data["processing"]
    assert data["similarity"]["algorithm"] == "modified_cosine"
    assert not any("FDR threshold" in prompt for prompt in data["_asked"])


def test_explicitly_requested_filters_are_enabled(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    data = _run(
        tmp_path,
        monkeypatch,
        {
            "Drop spectra with fewer": True,
            "Minimum fragment peaks": 4,
            "Enable absolute intensity filtering": True,
            "Absolute intensity threshold": 250.0,
        },
    )
    assert data["processing"]["filter_min_peaks"] is True
    assert data["processing"]["min_peaks"] == 4
    assert data["processing"]["filter_by_intensity"] is True
    assert data["processing"]["noise_threshold"] == 250.0
    config = MassFlowConfig.model_validate(
        {key: value for key, value in data.items() if key != "_asked"}
    )
    assert config.processing.filter_by_intensity is True


def test_wizard_init_and_model_share_the_default_algorithm(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """The wizard, the ``massflow init`` template and the model agree."""
    from typer.testing import CliRunner

    from MassFlow import cli
    from MassFlow.config import SimilarityConfig

    model_default = SimilarityConfig().algorithm
    assert model_default == "modified_cosine"

    template_path = tmp_path / "massflow_config.yaml"
    result = CliRunner().invoke(cli.app, ["init", "--output", str(template_path)])
    assert result.exit_code == 0, result.output
    template = yaml.safe_load(template_path.read_text())
    assert template["similarity"]["algorithm"] == model_default
    assert "search_domain" not in template["similarity"]

    data = _run(tmp_path, monkeypatch, {})
    assert data["similarity"]["algorithm"] == model_default
