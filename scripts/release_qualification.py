"""Qualify a clean candidate without tags, release objects, or publication rights."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import tomllib
import zipfile
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]


def sha256(path: Path) -> str:
    """Hash a file without materializing large benchmark inputs in memory."""
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def unpack_benchmark(archive: Path, expected: str, destination: Path) -> Path:
    """Verify an approved bundle before extracting regular files under a new path."""
    if not re.fullmatch(r"[0-9a-f]{64}", expected) or sha256(archive) != expected:
        raise ValueError("benchmark bundle checksum mismatch")
    if destination.exists():
        raise ValueError("benchmark destination must be new")
    with tarfile.open(archive) as handle:
        for member in handle.getmembers():
            path = Path(member.name)
            if (
                path.is_absolute()
                or ".." in path.parts
                or not (member.isfile() or member.isdir())
            ):
                raise ValueError(f"unsafe bundle member: {member.name}")
        handle.extractall(destination, filter="data")
    roots = [p.parent for p in destination.rglob("labels.json")]
    if len(roots) != 1:
        raise ValueError("bundle must contain exactly one labelled dataset")
    for name in ("library.msp", "queries.mgf", "stats.json", "labels.json"):
        if not (roots[0] / name).is_file():
            raise ValueError(f"bundle missing {name}")
    return roots[0]


def run(command: list[str], output: Path, cwd: Path = ROOT) -> None:
    """Keep command, complete output, and exit status including failed commands."""
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as log:
        log.write(json.dumps(command) + "\n")
        log.flush()
        result = subprocess.run(
            command, cwd=cwd, stdout=log, stderr=subprocess.STDOUT, check=False
        )
        log.write(f"\nexit_code={result.returncode}\n")
    if result.returncode:
        raise RuntimeError(f"command failed ({result.returncode}); see {output}")


def artifact_contents(artifact: Path, version: str) -> dict[str, Any]:
    """Check archive metadata, license, and the installed tutorial generator."""
    if artifact.suffix == ".whl":
        with zipfile.ZipFile(artifact) as handle:
            names = handle.namelist()
            metadata = handle.read(
                next(n for n in names if n.endswith(".dist-info/METADATA"))
            ).decode()
            entry_points = handle.read(
                next(n for n in names if n.endswith("entry_points.txt"))
            ).decode()
            if "massflow = MassFlow.cli:main" not in entry_points:
                raise ValueError("missing CLI entry point")
            if "MassFlow/_tutorial_generator.py" not in names:
                raise ValueError("wheel missing tutorial generator")
    else:
        with tarfile.open(artifact) as handle:
            names = handle.getnames()
            member = handle.extractfile(
                next(n for n in names if n.endswith("/PKG-INFO"))
            )
            assert member is not None
            metadata = member.read().decode()
            if not any(n.endswith("/scripts/generate_tutorial_data.py") for n in names):
                raise ValueError("sdist missing tutorial generator")
    if f"Version: {version}\n" not in metadata or "Name: massflow\n" not in metadata:
        raise ValueError("artifact name/version mismatch")
    if not any(Path(n).name.upper().startswith("LICENSE") for n in names):
        raise ValueError("artifact missing license file")
    if (
        "Requires-Python: <3.14,>=3.13" not in metadata
        and "Requires-Python: >=3.13,<3.14" not in metadata
    ):
        raise ValueError("artifact Python contract mismatch")
    return {
        "sha256": sha256(artifact),
        "size": artifact.stat().st_size,
        "files": names,
        "metadata": metadata,
    }


def qualify_artifacts(out: Path, version: str) -> dict[str, Any]:
    """Build once and test core and all-extras wheel/sdist installs outside source."""
    run(["uv", "build", "--verbose", "--out-dir", str(out / "dist")], out / "build.log")
    constraints = out / "constraints.txt"
    run(
        [
            "uv",
            "export",
            "--frozen",
            "--all-extras",
            "--no-dev",
            "--no-emit-project",
            "--no-hashes",
            "--output-file",
            str(constraints),
        ],
        out / "export.log",
    )
    result = {}
    for artifact in sorted((out / "dist").iterdir()):
        if not (artifact.name.endswith(".whl") or artifact.name.endswith(".tar.gz")):
            continue
        info = artifact_contents(artifact, version)
        for profile in ("core", "all"):
            target = out / "installed" / artifact.name / profile
            target.mkdir(parents=True)
            with tempfile.TemporaryDirectory(prefix="massflow-installed-") as scratch:
                interpreter = Path(scratch) / "venv" / "bin" / "python"
                run(
                    ["uv", "venv", "--python", "3.13", str(Path(scratch) / "venv")],
                    target / "venv.log",
                )
                package = str(artifact) + (
                    "[chem,ml,hnsw,watch,tui]" if profile == "all" else ""
                )
                run(
                    [
                        "uv",
                        "pip",
                        "install",
                        "--python",
                        str(interpreter),
                        "-c",
                        str(constraints),
                        package,
                    ],
                    target / "install.log",
                )
                run(
                    ["uv", "pip", "check", "--python", str(interpreter)],
                    target / "dependencies.log",
                )
                # Copy the smoke checker out as well; no source directory is on sys.path.
                shutil.copy2(
                    ROOT / "scripts" / "release_smoke.py", target / "release_smoke.py"
                )
                env = os.environ.copy()
                env.pop("PYTHONPATH", None)
                with (target / "smoke.log").open("w") as log:
                    process = subprocess.run(
                        [str(interpreter), "-I", "release_smoke.py", version, profile],
                        cwd=target,
                        env=env,
                        stdout=log,
                        stderr=subprocess.STDOUT,
                        check=False,
                    )
                if process.returncode:
                    raise RuntimeError(f"installed artifact smoke failed: {target}")
                info[profile] = json.loads((target / "installed.json").read_text())
        result[artifact.name] = info
    if len(result) != 2:
        raise ValueError("exactly one wheel and sdist required")
    return result


def compare_platform_records(
    records: list[dict[str, Any]], candidate: str, version: str
) -> None:
    """Require successful Linux/macOS results for the identical artifact bytes."""
    if len(records) != 2 or {
        (r.get("system"), r.get("architecture")) for r in records
    } != {("Darwin", "arm64"), ("Linux", "x86_64")}:
        raise ValueError(
            "Linux x86_64 and macOS arm64 qualification records are required"
        )
    for record in records:
        if record.get("candidate_sha") != candidate or record.get("version") != version:
            raise ValueError("candidate SHA/version differs across platform records")
        if record.get("status") != "platform_checks_passed_awaiting_human_review":
            raise ValueError("platform qualification is incomplete or failed")
    identities = [
        {name: info["sha256"] for name, info in r.get("artifacts", {}).items()}
        for r in records
    ]
    if len(identities[0]) != 2 or identities[0] != identities[1]:
        raise ValueError("platform records qualify different artifact bytes")


def main() -> int:
    """Run local qualification and write an evidence manifest even on failure."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--sha", required=True)
    parser.add_argument("--version", required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--benchmark-bundle", required=True, type=Path)
    parser.add_argument("--benchmark-sha256", required=True)
    args = parser.parse_args()
    actual = subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()
    if not re.fullmatch(r"[0-9a-f]{40}", args.sha) or actual != args.sha:
        parser.error("candidate must be the exact full HEAD SHA")
    if subprocess.check_output(
        ["git", "status", "--porcelain"], cwd=ROOT, text=True
    ).strip():
        parser.error("candidate tree is dirty")
    version = tomllib.loads((ROOT / "pyproject.toml").read_text())["project"]["version"]
    if args.version != version:
        parser.error("candidate version mismatch")
    out = args.output.resolve()
    if out == ROOT or ROOT in out.parents or out.exists():
        parser.error("output must be a new directory outside the checkout")
    out.mkdir(parents=True)
    evidence: dict[str, Any] = {
        "candidate_sha": actual,
        "version": version,
        "platform": platform.platform(),
        "system": platform.system(),
        "architecture": platform.machine(),
        "python": sys.version,
        "uv": subprocess.check_output(["uv", "--version"], text=True).strip(),
        "started_at": time.time(),
        "status": "failed",
        "publication_approved": False,
        "lock_sha256": sha256(ROOT / "uv.lock"),
        "source_tree": subprocess.check_output(
            ["git", "rev-parse", "HEAD^{tree}"], cwd=ROOT, text=True
        ).strip(),
    }
    try:
        commands = [
            ["uv", "lock", "--check"],
            ["uv", "sync", "--all-extras", "--frozen"],
            ["uv", "run", "--no-sync", "ruff", "format", "--check", "."],
            ["uv", "run", "--no-sync", "ruff", "check", "."],
            ["uv", "run", "--no-sync", "mypy", "."],
            [
                "uv",
                "run",
                "--no-sync",
                "pytest",
                "--cov=src/MassFlow",
                "--cov-report=xml",
                "--cov-fail-under=80",
                "-v",
            ],
            ["uv", "run", "--no-sync", "pytest", "-m", "scientific", "-v"],
            ["uv", "run", "--no-sync", "pytest", "-m", "optional", "-v"],
            ["uv", "run", "--no-sync", "mkdocs", "build", "--strict"],
        ]
        for index, command in enumerate(commands):
            run(command, out / "gates" / f"{index:02d}.log")
        shutil.copy2(ROOT / "coverage.xml", out / "coverage.xml")
        evidence["artifacts"] = qualify_artifacts(out, version)
        dataset = unpack_benchmark(
            args.benchmark_bundle, args.benchmark_sha256, out / "frozen"
        )
        evidence["benchmark_bundle_sha256"] = args.benchmark_sha256
        workdir = out / "benchmark"
        workdir.mkdir()
        for name in ("library.msp", "queries.mgf", "labels.json", "stats.json"):
            shutil.copy2(dataset / name, workdir / name)
        run(
            [
                "uv",
                "run",
                "--no-sync",
                "python",
                "scripts/benchmark_real_corpus.py",
                "--workdir",
                str(workdir),
                "--keep-data",
                "--algorithms",
                "cosine",
                "--min-score",
                "0.4",
                "--min-matched-peaks",
                "3",
                "--min-query-peaks",
                "3",
                "--fdr-threshold",
                "1.0",
                "--ms1-tolerance",
                "0.02",
                "--ms2-tolerance",
                "0.02",
            ],
            out / "benchmark.log",
        )
        report = json.loads((workdir / "report.json").read_text())
        if not report["runs"] or any(
            r.get("exit_code") != 0 or "error" in r for r in report["runs"].values()
        ):
            raise ValueError("benchmark pipeline failed; preserve the report")
        evidence["benchmark_report_sha256"] = sha256(workdir / "report.json")
        evidence["benchmark_input_hashes"] = {
            n: sha256(workdir / n)
            for n in ("library.msp", "queries.mgf", "labels.json", "stats.json")
        }
        evidence["configuration_hashes"] = {
            p.name: sha256(p) for p in workdir.glob("config_*.yaml")
        }
        final_sha = subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip()
        dirty = subprocess.check_output(
            ["git", "status", "--porcelain"], cwd=ROOT, text=True
        ).strip()
        if final_sha != actual or dirty:
            raise ValueError(
                "candidate changed during qualification; all results require a fresh run"
            )
        evidence["status"] = "platform_checks_passed_awaiting_human_review"
    except Exception as error:
        evidence["error"] = str(error)
        raise
    finally:
        evidence["finished_at"] = time.time()
        (out / "qualification.json").write_text(json.dumps(evidence, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
