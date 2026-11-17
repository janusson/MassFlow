# Agent handoff: preserve state before acting

Audit date 2026-11-10. This document captures evidence available in this session, not inaccessible prior agent memories. See [START_HERE.md](START_HERE.md), [PROJECT_STATE.md](PROJECT_STATE.md), [ARCHITECTURE.md](ARCHITECTURE.md), [DECISIONS_AND_RATIONALE.md](DECISIONS_AND_RATIONALE.md), and [BACKLOG.md](BACKLOG.md).

## Immediate risks

- Checked-out `main` is `ffef50b` (`fix: invalidate stale Zarr cache metadata on backend switch`). The locally recorded `origin/main` was `6d664a3`, 68 commits ahead during audit; no fetch was performed. Later upstream history contains relevant confidence, benchmark and documentation changes. Compare carefully before porting work; do not assume local remote-tracking refs are current or that later commits include these local edits.
- Before this handoff, `docs/CHANGELOG.md`, `mkdocs.yml`, `scripts/benchmark_metrics.py`, `scripts/benchmark_real_corpus.py`, `src/MassFlow/library.py`, `src/MassFlow/processing.py`, and `tests/test_core_internals.py` were modified. `BENCHMARK_HANDOFF.md`, `IDEA.md`, `docs/user-guide/benchmarking.md`, `drafts/`, `scripts/benchmark_reporting.py`, and `tests/test_benchmark_reporting.py` were untracked. These are user work; preserve them. The older benchmark handoff lists only a subset, so inspect the full live diff and status, not just that list.
- There are many registered worktrees and local branches. Do not clean, reset, checkout over, merge, rebase, commit, publish, prune, or delete them without authorization and a preservation plan. Inspect `git --no-pager worktree list`, each worktree's status, and reachability first.
- Scientific results are exploratory: empty decoy nulls are marked uncalibrated, and the query-best q-value is propagated to candidate rows. Do not promise candidate-level confidence or FDR control. The README and some scoring documentation overstate guarantees.

## In-flight benchmark work

[BENCHMARK_HANDOFF.md](BENCHMARK_HANDOFF.md) records the prior task, schema-v2 reporting work, detailed measurements and an unresolved LTQ zero-call discrepancy. Its `/tmp/massflow-benchmark-20261018/` artifacts may be ephemeral: check existence and provenance before relying on them, and preserve them outside temporary storage if the owner approves. The recorded 600-query runs had zero decoy competitions and are uncalibrated. Different tolerances were changed simultaneously; neither causality nor real-world identification performance follows. The older handoff reports a historical full-suite pass and 82.33% coverage on its then-current dirty tree; it is not evidence that today's tree passes.

## Validation from this audit

Independent read-only audit agents reported: focused `tests/test_fdr.py tests/test_physics_gate.py tests/test_preflight.py` **62 passed**; a default-suite attempt timed out at 120 seconds around 86% with no failure visible in captured output, not a pass. Another agent reported `uv run --locked ruff check .`, `ruff format --check .`, and `mypy .` passed, with mypy unchecked-body notes; pytest collection found 1,375 selected / 1,410 collected in the default selection. No release artifact installation, statistical validation, production benchmark, or security audit was performed here. Collection and test tools may generate ignored artifacts.

## Continuity protocol

1. Re-check `git --no-optional-locks status --short`, current revision, local remote refs, and benchmark artifact availability; do not assume this snapshot remains current.
2. Understand the user's current objective and distinguish uncommitted changes from the checked-in baseline and newer upstream. Read diffs before any edits.
3. Take the smallest evidence-based step, add focused tests, and state uncertainty. Treat historical documents as records, not proof of current behavior.
4. Refresh these handoff documents when findings or decisions change. If integrating with newer upstream, revalidate every path and discrepancy: they describe this checkout, not necessarily `origin/main`.

No documentation or local artifacts were reorganized or deleted in this handoff: ownership, historical value, and interaction with pending work are not sufficiently established. The new root architecture map supplements rather than silently replaces `docs/ARCHITECTURE.md`.
