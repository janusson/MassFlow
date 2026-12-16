"""Exercise the documented source-checkout tutorial with the real CLI."""

import csv
import runpy
from pathlib import Path

from typer.testing import CliRunner

from MassFlow.cli import app


def test_tutorial_regenerates_and_exports_candidates(tmp_path, monkeypatch):
    generator = (
        Path(__file__).resolve().parents[1] / "scripts/generate_tutorial_data.py"
    )
    monkeypatch.chdir(tmp_path)
    runpy.run_path(str(generator), run_name="__main__")
    inputs = sorted(Path("tutorial").glob("tutorial_*"))
    original = [path.read_bytes() for path in inputs]

    runpy.run_path(str(generator), run_name="__main__")
    assert [path.read_bytes() for path in inputs] == original

    result = CliRunner().invoke(
        app, ["annotate", "--config", "tutorial/tutorial_config.yaml"]
    )
    assert result.exit_code == 0, result.output
    output = Path("tutorial/results/tutorial_experimental_results.csv")
    with output.open(newline="") as handle:
        rows = list(csv.DictReader(handle))
    assert [row["reference_name"] for row in rows] == [
        "Testosterone",
        "Progesterone",
        "",
        "",
    ]
    assert [row["matched_peaks"] for row in rows[:2]] == ["5", "5"]
    assert {row["confidence_state"] for row in rows} == {"unavailable"}
    assert output.with_suffix(".report.yaml").is_file()
