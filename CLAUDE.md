# CLAUDE.md

Guidance for Claude Code and coding agents working on **MassFlow**.

---

## 1. Governance & Source of Truth

- **Authoritative Specification:** [`AGENTS.md`](AGENTS.md) is the primary non-negotiable governance document for coding agents in this repository. Read and follow it for scientific, architectural, mathematical precision, and testing rules.
- **Contribution Guidelines:** See [`CONTRIBUTING.md`](CONTRIBUTING.md).
- **Product Surface & Maturity:** MassFlow is a local-first small-molecule MS/MS annotation engine (`v0.1.0`). The shipped vs experimental product surface is formally governed by [`docs/CAPABILITY_MATRIX.md`](docs/CAPABILITY_MATRIX.md).
- **Architecture Overview:** See [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) and module boundaries in `AGENTS.md` §6.2.
- **Evidence Hierarchy:** Executable behavior and passing tests outrank stale documentation or prose when they conflict. Never silently guess or resolve discrepancies: report any contradiction between docs, tests, and code to the user.

---

## 2. Environment & Validation Commands

MassFlow uses Python 3.13 pinned via `uv`.

```bash
# Environment setup
uv python pin 3.13 && uv sync
uv sync --all-extras                          # Developer convenience (optional ML/HNSW backends remain experimental)

# Mandatory test validation (must pass ≥80% coverage on core pipeline changes)
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v

# Fast targeted tests
uv run pytest tests/test_workflow.py -v
uv run pytest -m core -v                     # v0.1 release contract tests

# Linting & Type Checking
uv run ruff check .                          # Lint check
uv run ruff check . --fix                    # Safe automated fixes
uv run mypy .                                # Type check
pre-commit run --all-files                   # Run configured pre-commit hooks

# CLI smoke tests
uv run massflow annotate --config massflow_config.yaml
uv run massflow init --output test_config.yaml
uv run massflow db inspect <db_path>
```

---

## 3. Core Boundaries & Working Principles

- **Precision & Physics:** `float64` precision for all m/z and intensity arrays; `NaN` for missing values (never `0`); 5-ppm precursor tolerance is physically mandated for chemical structure integrity validation (`models.py`, `SpectrumMetadata`, `MolecularStructure`), whereas candidate retrieval search tolerance is governed by `ms1_tolerance` (default 0.02 Da or configurable PPM); physical-chemistry principles (isotopic distributions via `pyteomics`) must never be mocked.
- **Heavy Dependencies Are Optional:** Keep `rdkit` and ML libraries guarded via `_HAS_<EXTRA>` flags with safe fallbacks. Core spectral retrieval (`cosine`, `modified_cosine`, CSV export, SQLite DB workflows) must run cleanly without optional extras.
- **Workflow & History Hygiene:**
  - GitHub is the authoritative source for issues, pull requests, branches, commits, and engineering history.
  - Inspect existing issues, PRs, branches, and recent commits before duplicating implementation.
  - Preserve user modifications in the working tree. Distinguish pre-existing uncommitted work from agent-generated edits.
  - Prefer small, test-backed changes over broad speculative refactoring.
  - Clean up any local scratch scripts or temporary files created during your task.

---

## 4. Owner Approval Boundaries

Unless the owner explicitly instructs otherwise, Claude and automated agents must **NEVER**:

1. Merge or close pull requests or issues.
2. Publish packages to PyPI, release artifacts, or trigger production deployments.
3. Create or push Git release tags.
4. Rewrite published Git history, reset tracked shared branches, or force-push (`--force` / `--force-with-lease`).
5. Discard, overwrite, or revert uncommitted user modifications.
6. Delete stashes, backups, recovery branches, tags, or uncertain unique work.
7. Delete remote branches containing uncertain or unique work.
8. Contact external individuals, submit external communications, or make unsolicited API calls to external services.
9. Spend money or modify cloud infrastructure.

*Read-only investigation, local tests, sandboxed execution, and isolated scratch work in temporary worktrees are fully permitted.*
