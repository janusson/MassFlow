from __future__ import annotations

import os
from pathlib import Path
import subprocess

import pytest
import yaml


@pytest.mark.parametrize(
    ("version", "expected_prerelease"),
    [
        ("0.1.0a1", True),
        ("0.1.0b2", True),
        ("0.1.0rc1", True),
        ("0.1.0.dev1", True),
        ("0.1.0", False),
        ("0.1.0.post1", False),
    ],
)
def test_github_release_prerelease_flag(
    version: str, expected_prerelease: bool
) -> None:
    """Check the actual release step passes the appropriate GitHub flag."""
    workflow = yaml.safe_load(Path(".github/workflows/release.yml").read_text())
    steps = [step for job in workflow["jobs"].values() for step in job.get("steps", [])]
    script = next(
        step["run"] for step in steps if step.get("name") == "Publish GitHub release"
    )
    command = 'gh() { printf "%s\\n" "$@"; }\n' + script
    result = subprocess.run(
        ["bash", "-c", command],
        env={
            **os.environ,
            "VERSION": version,
            "TAG": f"v{version}",
            "GITHUB_REPOSITORY": "owner/repo",
        },
        check=True,
        text=True,
        capture_output=True,
    )
    assert ("--prerelease" in result.stdout.splitlines()) is expected_prerelease


def test_core_matchms_requirement_excludes_untested_major() -> None:
    """An unpinned install must not resolve matchms 1.x.

    Release verification of 0.1.0a1 found that a plain ``pip install`` of the
    wheel resolved matchms 1.0.0, whose ``calculate_scores`` no longer accepts
    ``references=``; every ``massflow annotate`` run then failed. The lock pins
    0.33.x, so only an unpinned (PyPI-style) install exposed it.
    """
    import tomllib

    from packaging.requirements import Requirement

    pyproject = tomllib.loads(
        (Path(__file__).resolve().parents[1] / "pyproject.toml").read_text()
    )
    matchms = next(
        Requirement(text)
        for text in pyproject["project"]["dependencies"]
        if Requirement(text).name == "matchms"
    )
    assert "0.33.1" in matchms.specifier
    assert "1.0.0" not in matchms.specifier
    # Below 0.33.1 the cosine path's sparse_array(progress_bar=...) call fails
    # (0.30.0 observed in independent review) and psims is not pulled in.
    assert "0.33.0" not in matchms.specifier
    assert "0.30.0" not in matchms.specifier
