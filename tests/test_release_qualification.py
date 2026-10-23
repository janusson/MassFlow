"""Release preparation must fail closed without publishing or trusting changed data."""

from __future__ import annotations

import hashlib
import io
import tarfile
from pathlib import Path

import pytest
import yaml

from scripts.release_qualification import unpack_benchmark


def test_release_workflow_never_publishes_on_tags() -> None:
    workflow = yaml.load(
        Path(".github/workflows/release.yml").read_text(), Loader=yaml.BaseLoader
    )
    assert set(workflow["on"]) == {"workflow_dispatch"}
    assert workflow["permissions"] == {"contents": "read"}
    assert "action-gh-release" not in str(workflow)
    assert "contents: write" not in str(workflow)


def test_bundle_checksum_is_required_before_extracting(tmp_path: Path) -> None:
    archive = tmp_path / "data.tar.gz"
    archive.write_bytes(b"changed")
    with pytest.raises(ValueError, match="checksum"):
        unpack_benchmark(archive, "0" * 64, tmp_path / "data")
    assert not (tmp_path / "data").exists()


@pytest.mark.parametrize("name", ["../outside", "/absolute"])
def test_bundle_refuses_path_escape(tmp_path: Path, name: str) -> None:
    archive = tmp_path / "data.tar.gz"
    with tarfile.open(archive, "w:gz") as handle:
        item = tarfile.TarInfo(name)
        item.size = 1
        handle.addfile(item, io.BytesIO(b"x"))
    with pytest.raises(ValueError, match="unsafe"):
        unpack_benchmark(
            archive, hashlib.sha256(archive.read_bytes()).hexdigest(), tmp_path / "data"
        )
