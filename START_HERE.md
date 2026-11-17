# Start here: MassFlow ownership transfer

Snapshot: 2026-11-10; checked-out `main` at `ffef50b`, with pre-existing uncommitted work. This is a working-tree audit, not a release certification. Read [AGENT_HANDOFF.md](AGENT_HANDOFF.md) before modifying anything.

## Reading order

1. This guide, then [AGENT_HANDOFF.md](AGENT_HANDOFF.md) for immediate hazards and prior work.
2. [PROJECT_STATE.md](PROJECT_STATE.md) for subsystem status and contradictions; [ARCHITECTURE.md](ARCHITECTURE.md) for actual paths.
3. [DECISIONS_AND_RATIONALE.md](DECISIONS_AND_RATIONALE.md) and [BACKLOG.md](BACKLOG.md) for evidence, open questions and next actions.
4. [AGENTS.md](AGENTS.md), [.github/copilot-instructions.md](.github/copilot-instructions.md), [CONTRIBUTING.md](CONTRIBUTING.md), [docs/CAPABILITY_MATRIX.md](docs/CAPABILITY_MATRIX.md), and the relevant code and tests. These existing guides contain known drift; see PROJECT_STATE before relying on specific claims.
5. For the ongoing benchmark, read the untracked [BENCHMARK_HANDOFF.md](BENCHMARK_HANDOFF.md) in full and preserve its referenced artifacts.

## Run and test

Python is **3.13 only** according to `pyproject.toml`, despite some 3.13+ documentation. With `uv` installed, use `uv sync` for development dependencies, or `uv sync --all-extras` for optional integrations. For a reproducible existing lock use `uv sync --locked` (add `--all-extras` when needed). The package entry point is `massflow = MassFlow.cli:main`.

- Discover commands: `uv run massflow --help` and `uv run massflow annotate --help`.
- A checked-in tutorial config is `tutorial/tutorial_config.yaml`; CI uses it for a smoke run. Inspect its paths before running: `uv run massflow annotate --config tutorial/tutorial_config.yaml`.
- Default tests: `uv run pytest`; focused example: `uv run pytest tests/test_fdr.py tests/test_physics_gate.py tests/test_preflight.py`.
- CI-like coverage: `uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v`.
- Static checks: `uv run ruff check .`, `uv run ruff format --check .`, `uv run mypy .`; docs: `uv run mkdocs build --strict`.
- Default pytest selection excludes tests marked benchmark, slow, or optional; consult `pyproject.toml` and CI for explicit selections. Some benchmark-directory tests are nevertheless collected by default, as explained in PROJECT_STATE.

The root `massflow_config.yaml` references external data and is not a self-contained quickstart; the wizard refuses to overwrite it without `--force`. Never use `--force` without understanding what it will replace.

## Where to work

`src/MassFlow/cli.py` and `config.py` define the interface; `workflow.py` orchestrates; `io.py` and `processing.py` handle spectra; `library.py`, `database.py`, `storage.py`, and `zarr_store.py` manage stores; `similarity.py` scores and calibrates. `tests/` is the release test root; `docs/` contains published guides; `scripts/` contains benchmarking and maintenance; `tutorial/` contains tracked smoke fixtures. Read the relevant tests first and add regression coverage for behavioral changes.

Do not casually alter scientific thresholds, q-value interpretation, decoy construction, schema, cache invalidation, peak precision, metadata preservation, or experimental-to-stable support promises. Database SQL/schema belongs in `database.py`; document migrations and test them. Preserve float64 spectrum arrays and missing scientific values as NaN. Avoid deleting local results, registered worktrees, or dirty files under the guise of cleanup.
