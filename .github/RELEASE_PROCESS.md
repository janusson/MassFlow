# MassFlow release process

This document describes the **manual, qualification-first** release path. It
replaces the former tag-triggered workflow: pushing a version tag no longer
publishes anything.

## Guarantees

The release workflow (`/.github/workflows/release.yml`) is started only by
`workflow_dispatch`. Publication requires all of the following:

1. A deliberate workflow run with `action: publish`.
2. A full 40-character `candidate_sha` that is reachable from `main` or a
   `release/*` branch.
3. A `version` that exactly matches `pyproject.toml`.
4. An existing **annotated** tag `v<version>` that peels to `candidate_sha`.
5. A successful qualification job on that exact SHA.
6. The protected `release` GitHub Environment approval.
7. The exact confirmation phrase `PUBLISH <version>`.
8. Non-empty migration and rollback notes.
9. PyPI publication through GitHub OIDC Trusted Publishing from the same
   protected publish job. No long-lived API token or password is used.
10. The publish job uploads only the exact wheel and sdist built and verified by
    qualification. It never rebuilds a distribution for upload.

A tag alone cannot publish, and a branch push cannot publish. The workflow has
no `push` trigger.

## 1. Prepare and qualify a candidate

1. Finish the code and evidence on `main` or a `release/*` branch. Do not qualify
   a feature-branch commit.
2. Set the release version in `pyproject.toml`.
3. Assemble the independent qualification evidence: full-suite result,
   scientific-validation result, packaging/installed-wheel smoke, and the frozen
   benchmark result if the candidate changes scoring, preprocessing, retrieval,
   ranking, confidence, or reported metrics. The evidence must be reachable at
   an `https://` URL or a committed `docs/` path.
4. Run the workflow in `qualify` mode before creating a version tag (UI or CLI).
   For `0.1.0a1`, set `candidate_sha` to the full SHA that landed on `main`
   and `evidence_url` to the durable evidence location before running the command.
   ```bash
   gh workflow run release.yml --ref main \
     -f action=qualify \
     -f candidate_sha="$candidate_sha" \
     -f version=0.1.0a1 \
     -f evidence_url="$evidence_url"
   ```
   `qualify` does not publish. It checks out the exact SHA, verifies the input
   agreements, runs the lockfile/lint/type/full-coverage/scientific/core gates,
   builds the wheel and sdist, installs the wheel in a clean environment, runs a
   CLI/init/annotation smoke, records SHA-256 hashes and provenance, and uploads
   the qualified artifacts. The tag input is optional for qualification; omit
   it for this first, non-publishing run.

## 2. Review before publication

Review the qualification job output and the uploaded `release-candidate`
artifact. Confirm:

- The candidate SHA and version match the intended release.
- The full suite and scientific tests passed.
- The wheel and sdist hashes in `dist/SHA256SUMS` match the provenance file.
- The installed-package smoke used the lock-exported runtime requirements,
  resolved MassFlow from `site-packages`, imported the shipped streaming
  protobuf resources, passed `uv pip check`, and wrote a result CSV.
- The exact qualified wheel and sdist hashes in `SHA256SUMS` match
  `release-provenance.json`; only those two files are staged for PyPI.
- The evidence URL is complete and does not rely on an uncommitted local run.

### Acceptance evidence beyond the automated gates

A green `qualify` job covers only what it runs. Before accepting a candidate,
the owner also confirms the following for the same SHA and version. Missing or
failed evidence blocks acceptance; uncalibrated or negative outcomes are
recorded as such, never relabelled as passed.

- The frozen measured-data (MassBank) benchmark was rerun on the exact candidate
  tree, with per-query differences from the frozen baseline reported. It is
  required unless the owner waives it explicitly in the approval record.
- The documentation build (`mkdocs build --strict`, run by the `docs` workflow,
  not by `release.yml`) passed for the candidate.
- Migration and rollback notes are specific to the candidate. The workflow
  checks only that they are non-empty.
- Evidence is archived durably. Workflow artifacts expire after 14 days and are
  uploaded only by successful runs, so keep failed-run diagnostics and accepted
  evidence in `docs/validation/` or another durable location.
- The workflow installs only the wheel, on Linux with Python 3.13. Other
  platforms, an sdist install and optional extras are qualified only if the
  evidence tests them explicitly.

### Which artifacts are published

`publish` mode re-runs qualification and uploads the wheel and sdist built by
**that** run. It does not reuse the files from an earlier `qualify` run. At the
`release` environment gate, compare the publish run's `SHA256SUMS` with the
accepted qualification evidence:

- The wheel is reproducible from the same SHA: its hash must match exactly.
- The sdist hash can differ even when the source is identical. Hatchling
  normalizes timestamps, owners and modes, but `build-system.requires` is not
  pinned, so the hatchling version resolved at build time sets the `PKG-INFO`
  `Metadata-Version` (for example `2.4` versus `2.5`). Untracked files that are
  not ignored are also packed into the sdist. Accept a differing sdist only
  after extracting both archives and confirming that the only difference is the
  `Metadata-Version` line in `PKG-INFO`.

The `release` environment requires a reviewer. The owner must choose one of two
auditable approval models before publication:

**Option A — independent reviewer (preferred).** Add a second maintainer as a
required reviewer and enable `prevent_self_review: true`. This is the strongest
separation of duties.

**Option B — solo-maintainer auditable approval.** Keep the required-reviewer
environment but allow owner self-approval. Before running `publish`, record an
approval in a GitHub issue/PR comment or a committed
`docs/release/approvals/<version>.md` containing: candidate SHA, version, tag,
qualification run URL, artifact SHA-256 values, evidence URL, migration/rollback
notes, and an explicit "approve publication" statement. Use that URL as the
`evidence_url`. This is auditable but is **not independent review**; the release
notes and readiness report must say so. Option B is an owner decision, not an
automatic bypass.

After the qualification evidence is reviewed and accepted, and the owner
approves proceeding, create and push an **annotated** tag on that exact SHA:

```bash
git tag -a v0.1.0a1 "$candidate_sha" -m "MassFlow 0.1.0a1 candidate"
git push origin v0.1.0a1
```

Pushing the tag does not run the release workflow. If the candidate SHA or
version changes, qualify and review that new candidate before creating its tag.

## 3. Publish

Only after the qualification and review are accepted, run the workflow again in
`publish` mode:

```bash
gh workflow run release.yml --ref main \
  -f action=publish \
  -f candidate_sha="$candidate_sha" \
  -f version=0.1.0a1 \
  -f allow_prerelease=true \
  -f tag=v0.1.0a1 \
  -f confirmation="PUBLISH 0.1.0a1" \
  -f evidence_url="$evidence_url" \
  -f migration_notes="<migration notes>" \
  -f rollback_notes="<rollback procedure>"
```

Publish mode runs qualification again on the same SHA. The publish job waits
for `release` environment approval, verifies the artifact hashes and annotated
tag, and creates the GitHub release. It marks alpha, beta, release-candidate,
and development versions as prereleases and attaches the wheel, sdist,
`SHA256SUMS`, and `release-provenance.json`. In the same protected job it stages
only the verified wheel and sdist and uploads them to PyPI using OIDC Trusted
Publishing. It never rebuilds or substitutes an artifact. If the GitHub release
succeeds but the PyPI upload fails, review the existing GitHub release and
artifact hashes before an owner-approved recovery. A new publish dispatch
requalifies the SHA and attempts to create the GitHub release again, which
can fail while the release already exists.

## Provenance and rollback

`release-provenance.json` records the repository, candidate SHA, version, tag,
workflow run identifiers, evidence URL, migration/rollback notes, Python and
platform, `uv.lock` and `pyproject.toml` hashes, and every artifact SHA-256.
Keep it with the release.

Rollback procedure:

1. Delete the faulty GitHub release. Do not move or reuse the published tag.
2. Yank the affected files on PyPI (do not delete/reuse the version); keep the
   GitHub release notes pointing to the yank reason.
3. Restore the previous qualified release as the supported version.
4. Fix forward with a new patch version and a new annotated tag.
5. Re-run qualification and publication through this workflow.

If the defect is a security or data-integrity issue, publish a concise advisory
and state which versions are affected. Do not claim that a successful workflow
proves a vulnerability was unreachable.

## Human prerequisites before first use

- Create the PyPI **pending publisher** for `massflow-msms`: owner
  `janusson`, repository `MassFlow`, workflow `release.yml`, environment
  `release`. See [`PYPI_TRUSTED_PUBLISHING.md`](PYPI_TRUSTED_PUBLISHING.md).
- Create/confirm the `release` GitHub Environment with a required reviewer.
  Choose Option A (independent reviewer + `prevent_self_review`) or Option B
  (solo-maintainer auditable approval) above.
- Configure the `release` environment's allowed deployment branches (the
  dispatch workflow ref) and decide whether administrator bypass is allowed.
  Naming the environment in YAML does not create these protections.
- Confirm branch protection prevents direct unreviewed pushes to `main`.
- Confirm tag protection prevents rewriting release tags.
- Confirm the qualification evidence is committed or hosted durably.
- Confirm the supported OS/Python matrix in the evidence matches the release
  notes. The current candidate has local macOS evidence and hosted Linux/macOS
  CI; Windows is not qualified unless explicitly tested.
