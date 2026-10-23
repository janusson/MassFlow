# Release qualification and manual approval

This branch prepares **1.0.0rc1**, integrating correctness PRs #101 and
#103–#107 plus the installed-tutorial fix. It is a candidate, not an official
release. Every qualification run names a complete candidate SHA and version.
A changed source commit invalidates earlier qualification results.

The release workflow accepts manual dispatch only and has read-only repository
permission. It runs checks on Linux and macOS and uploads evidence. It does not
create tags or releases, and pushing a tag cannot start it. Publication is a
separate operation that requires Eric's explicit approval of the complete
qualification record and exact wheel/sdist hashes. Never publish a rebuilt
artifact in place of the qualified bytes.

## Local qualification

From a clean candidate checkout on CPython 3.13, with `uv 0.10.2`:

```sh
# Run gates, both artifact installs, optional contracts and frozen retrieval data.
python3 scripts/release_qualification.py \
  --sha "$(git rev-parse HEAD)" --version 1.0.0rc1 \
  --benchmark-bundle /absolute/path/frozen-benchmark-2026-10-22.tar.gz \
  --benchmark-sha256 b08696596c42aed7f740cc6a7670d9babef22deb69e78ea5899aaf42bfad61ae \
  --output /absolute/path/new-qualification-directory
```

Qualification scope is macOS arm64 and Linux x86_64 on CPython 3.13. The
Linux arm64 all-extras probe failed its dependency platform check and remains
excluded. Container results record the base image/toolchain and are not
represented as completed hosted Ubuntu CI. Both platform records must name
the identical wheel and sdist hashes; a mismatch fails the workflow comparison.

The output directory must be new and outside the checkout. The runner verifies
the SHA, version and clean tree; performs the locked CI coverage, lint, type,
scientific, optional and strict documentation gates; builds the two distributions;
checks their metadata/licenses/tutorial content; installs core and all extras
from each artifact in separate clean environments outside the checkout; runs
init/tutorial/annotate/db workflows; and records the actual dependency graph.

The ML extra pins Spec2Vec to upstream compatibility revision
`9943ea151ce4629e97e924288a9a80cbab095d9e` (immutable archive and lock hash).
The released 0.9.1 package imports the removed `matchms.Spikes` type; this
upstream revision imports `matchms.Fragments`. Its production diff from the
release changes only those type references and a redundant assignment.
This is a dependency import compatibility correction; classical scoring and
benchmark thresholds are unchanged. The optional regression constructs a real
SpectrumDocument and verifies its peak tokens and float64 arrays.

Core means no extras requested. It includes RDKit transitively through matchms.
It does not mean RDKit-free. Formula-based fallback and optional-import behavior
remain exercised by the source tests. Other extras are tested by actual package
presence and the explicit optional test group. Runtime dependencies use candidate
lock constraints; build-tool versions and install output remain in the logs.

The frozen bundle contains the October 18 normalized measured-data library,
queries, labels and statistics, archived with hashes and source provenance.
It is a **newly frozen benchmark input**, not reproduction of the incomplete
October 14 archive. One historical October 14 query file was recovered by hash;
the original library and corpus remain unrecovered. Do not mix these datasets.

The runner uses the corrected reporting code: selected/rejected/searched counts,
call coverage, correct/selected, correct/searched and correct/called denominators.
It preserves every benchmark CSV, sidecar and configuration; no scientific
algorithm or threshold is tuned to improve a result. Failed pipelines fail the
qualification. Degraded or uncalibrated outcomes remain evidence for human review,
not claims of calibrated FDR control. Performance benchmarks/slow tests remain
opt-in, consistent with normal CI; this frozen measured-data retrieval run is the
release benchmark.

## Approval record

Before any publication, Eric reviews:

1. Exact candidate SHA/tree and version, lock/config/data hashes, and rollback target.
2. Complete successful Linux and macOS qualification records on that SHA,
   with skip reasons and the actual OS/architecture recorded.
3. Wheel/sdist filenames, SHA-256 values, dependency/metadata/license checks,
   CLI outputs, benchmark results and limitations.
4. Open scientific investigations and any missing historical evidence.

Record the approving human, UTC time, candidate SHA/version, both artifact hashes,
the two qualification manifests and an explicit publication authorization.
A platform record with `publication_approved: false` is never an authorization.
No job in this repository promotes a candidate automatically.

## Migration and rollback

Combined processing revision **5** covers charge/adduct consistency,
fragment-only m/z windows, per-acquisition record identity and rejection of
fractional charge metadata before integer conversion. Managed prepared
caches from independent revisions 1–4 rebuild without mixing old/new records.
External persistent `.db`, `.sqlite` and `.zarr` inputs are preserved; rebuild
from raw sources into a new path and inspect before switching `library_path`.
Building into an existing store appends and is not a repair procedure.

The pre-change source baseline is `ffef50bff913fcf400cb3de72595dab50e4f3fd8`
(version 0.1.0). Preserve the actual deployed wheel, configuration and persistent
store before upgrading. Roll back by reinstalling those preserved bytes and
restoring the previous configuration/library path. Do not downgrade a database
schema or overwrite the old store. This source baseline is not represented as
an approved prior official release; record the actual deployment's tag/commit
and artifact hashes in the final human approval record.
