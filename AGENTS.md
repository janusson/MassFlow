# AGENTS.md — AI Coding Agent Governance for MassFlow

This document governs the behavior of any AI coding assistant (Zed AI, Cursor, GitHub Copilot, Claude Code, etc.) modifying the **MassFlow** repository. It encodes non-negotiable scientific, architectural, and testing standards that **must** be followed by all automated code modifications.

---

## 0. Owner-approved product vision and completion boundary (2026-12-08)

**MassFlow is a local, chemically informed, information-theoretic MS/MS spectral library-search engine, with reproducible and inspectable analytical data.**

MassFlow is software for small-molecule tandem mass spectrometry (MS/MS), built for mass spectrometrists and analytical chemists. Its purpose is spectral library searching, comparison and reporting, not general metabolomics, autonomous identification or an open-ended research platform.

### Scientific language and impartiality

- Call acquired measurements, spectra, peak arrays and metadata **data**. Call calculated quantities scores, matches, diagnostics, candidate rankings or analytical results. Use provenance for recorded input, processing and execution history.
- Do not frame mass spectrometry data or computed results as “evidence” for a predetermined conclusion. Keep observations, calculations, assumptions and chemical interpretations distinct. Verification evidence, test results and evidence for scientific claims remain legitimate terms; do not rewrite historical records or rename public schema fields mechanically.
- Similarity is not chemical identity or identification probability. Do not imply calibrated FDR, universal instrument performance or experimentally confirmed structures. Preserve uncertainty, exclusions, ambiguity and missingness.

### Frozen 1.0 scope

- Local, deterministic open-format MS/MS ingestion, processing, SQLite library management, exhaustive scoring within declared eligibility constraints, CSV results and reproducible provenance.
- Modified cosine is the intended default, subject to qualification; retain cosine as a supported baseline. Qualify weighted and unweighted spectral entropy similarity as the advanced information-theoretic method. Explicit identity/hybrid search semantics; do not silently broaden precursor eligibility.
- Compare greedy and optimal peak assignment using existing implementations where appropriate; retain the simpler method if additional complexity is not justified. Report directly attributable fragment matches, intensity coverage, mass errors, acquisition metadata, and distinguish spectrum/ion/compound-level ranking where qualified. No arbitrary score fusion or unvalidated identification claims.
- Preserve float64 spectral precision, explicit units and the existing 5 ppm chemical-metadata consistency policy (not a universal instrument tolerance).
- Finish the existing engineering convergence candidate, reconcile actual documentation/packaging and qualify the agreed scoring/reporting scope. Freeze a rights-cleared validation corpus and protocol; benchmark and independently review the exact candidate. Complete installed wheel/sdist, CLI tutorial, CI, reproducibility, and manual release approval gates.
- Existing experimental ML, HNSW, networking, streaming, alternative storage, TUI expansion, vendor conversion, calibrated FDR and prospective mixture studies are not 1.0 work. No new algorithms, infrastructure, interfaces, dependencies or research tracks beyond the agreed scope without explicit owner authorization.

### Definition of done — then stop

Use one sequential integration candidate, not parallel feature PRs. Preserve existing owner work and coordinate with active implementers. Fix demonstrated blockers; do not manufacture additional tasks, audits or optimization targets. Final independent review (Claude or another independent reviewer) must be tied to the exact candidate, with findings limited to release-blocking defects and the frozen contract. Passing required tests and installed-artifact qualification, accepted benchmark results/limitations, accurate documentation and explicit owner release approval complete 1.0. After publication, stop active development; only owner-authorized maintenance or security fixes are in scope. Do not start a 1.1 roadmap or automatic follow-on research.

The current alpha capability matrix and historical qualification records describe shipped behavior, not completion of the 1.0 vision. Entropy search and any default change must not be advertised as implemented before qualification.

---

## 1. Core Philosophy

### 1.1 Factual & Analytical Correctness Over Fluency

- Every line of generated code must be **mathematically defensible** and **scientifically grounded**. Prefer correctness over conciseness.
- **Never introduce placeholder data, mock algorithms, or approximate heuristics** into production code paths. Production code must use real physical-chemistry logic (isotopic distributions via `pyteomics`, 5-ppm precursor validation, adduct-offset lookups from `ADDUCT_OFFSETS`).
- When implementing similarity scoring, validate exact numerical outputs against hand-computed expected values (see `tests/test_mathematical_proof.py` for the pattern: pristine `matchms.Spectrum` objects with known cosine/modified-cosine scores).
- If a scientific claim requires a reference, cite it in a comment; do not invent numbers.

### 1.2 Mathematical Precision

- **All m/z and intensity values must use `float64` precision**. Never cast to `float32` or any lower-precision type.
- **Use `NaN` for missing scientific values**, never `0`. A missing precursor mass is not a zero-mass precursor.
- Retention times must always carry explicit units in variable names (e.g., `retention_time_seconds`).
- PPM calculations must use the standard formula: `|measured - theoretical| / theoretical × 1e6`.

---

## 2. Testing Enforcement

### 2.1 Mandatory Validation Command

Before any code change is considered complete, **run the full test suite with coverage**:

```bash
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v
```

This must pass with ≥80% coverage. Failure = the change is not ready.

### 2.2 Test Requirements Per Feature

Every new feature, bug fix, or behavior change **must** include:

| Test Type | Description | Pattern to Follow |
|---|---|---|
| **Unit tests** | Validate function-level correctness with hand-crafted, deterministic inputs | `tests/test_mathematical_proof.py` |
| **Boundary/failure-mode tests** | Test the edges of physical limits (5 ppm threshold, zero peaks, empty spectra, missing metadata) | `tests/test_scientific_boundaries.py`, `tests/test_scientific_failures.py` |
| **Physics validation** | Prove that precursor m/z filtering, adduct compatibility, and isotopic checks prevent physically impossible matches | `tests/test_precursor_physics.py` |

### 2.3 What Must Never Be Mocked

- **Do not mock physical chemistry principles.** Use real isotopic calculation logic from `pyteomics` (never fake an isotopic distribution).
- **Do not mock the 5-ppm validation** in `models.py` or `cheminformatics.py`. Tests must exercise the real `SpectrumMetadata.validate_precursor_mass_logic()` and `MolecularStructure.validate_and_compute_mass()` validators.
- Use **standard test molecules** for validation: caffeine (`C8H10N4O2`), aspirin (`C9H8O4`), benzene (`C6H6`), hexachlorobenzene (`C6Cl6`). These have well-known exact masses and isotopic patterns.

### 2.4 RDKit-Optional Test Pattern

When a test requires RDKit, use the established skip pattern (see `tests/test_scientific_boundaries.py`):

```python
try:
    from rdkit import Chem
    _HAS_RDKIT = True
except ImportError:
    _HAS_RDKIT = False

@pytest.mark.skipif(not _HAS_RDKIT, reason="RDKit not installed")
def test_something_requiring_rdkit():
    ...
```

Tests that **can** use formula-based fallbacks (via `pyteomics`) should have **two variants**: one using SMILES (RDKit-dependent, skipped when unavailable) and one using formula strings (always runs).

### 2.5 Pytest Markers

- `@pytest.mark.core` — must pass for the v0.1 stable release contract. Use this for tests of `cosine`, `modified_cosine`, CSV export (the `mztab` format is experimental and non-conformant), and SQLite DB workflows.
- Tests for experimental features (`spec2vec`, `ms2deepscore`, `consensus`, `cascade`, GraphML networking) should NOT be marked `core`.

---

## 3. Dependency Boundaries

### 3.1 Direct Dependency Boundaries

Do not introduce new direct core requirements for the following optional feature dependencies. The supported no-extra installation is **not RDKit-free**: the locked `matchms` dependency requires RDKit transitively. Keep MassFlow's own RDKit dependency declaration in `chem` and preserve the guarded fallback for environments where RDKit is unavailable. See [the core installation contract](docs/getting-started/installation.md#core-installation-contract).

| Extra | Packages | Guard Variable | Fallback Behavior |
|---|---|---|---|
| `chem` | `rdkit` | `_HAS_RDKIT` | Fall back to formula-based mass validation via `pyteomics`; cosine scoring continues uninterrupted |
| `ml` | `torch`, `spec2vec`, `ms2deepscore`, `gensim` | `_HAS_SPEC2VEC`, `_HAS_MS2DEEPSCORE` | Log a warning; classical scoring engines remain available |
| `watch` | `watchfiles` | Guard at import site | Only needed for `massflow watch` subcommand |

### 3.2 Mandatory Import Guard Pattern

Every optional import **must** follow this exact pattern (see `src/MassFlow/cheminformatics.py:32-42` and `src/MassFlow/models.py:22-27`):

```python
try:
    from optional_package import Something
    _HAS_OPTIONAL = True
except ImportError:  # pragma: no cover -- tested via the "no optional" CI variant
    _HAS_OPTIONAL = False
    logger.info(
        "optional_package is not installed. Install the 'extra_name' extra for "
        "feature X. Core functionality remains fully operational."
    )
```

### 3.3 Every Guarded Import Must Have a Functional Fallback

If `_HAS_RDKIT` is `False`, code paths that require RDKit must:
1. Log a `logger.debug(...)` message explaining the skip.
2. Return a safe sentinel (`None`, `[]`, or skip the check entirely).
3. **Never crash with an `ImportError` or `AttributeError`**.

Example from `cheminformatics.py:335-340`:

```python
if not _HAS_RDKIT:
    logger.debug("Tanimoto similarity skipped: RDKit not installed.")
    return None
```

---

## 4. Code Style & Typing

### 4.1 Type Hints Are Mandatory

- **All function signatures** (public and private) must include complete type hints.
- **All Pydantic model fields** must have explicit type annotations.
- Use `from __future__ import annotations` in every module.
- Use `Optional[Type]` (not `Type | None`) for pre-3.10 compatibility, or `Type | None` with the `annotations` future import.

### 4.2 Vectorization Over Loops

- **Never write explicit Python `for` loops over spectral data arrays** in performance-sensitive paths.
- Use **NumPy vectorized operations** for m/z and intensity array computations (see `similarity.py` — `_ms1_prefilter()` and `_ms1_prefilter_arrays()` for the pattern).
- Use **Polars DataFrames/LazyFrames** for multi-dimensional metadata operations (see `processing.py:process_spectra_batch()` and `io.py:_build_results_dataframe()`).
- If a loop is unavoidable (e.g., iterating over a small list of Spectrum objects to extract metadata), document why vectorization isn't applicable.

### 4.3 Naming Conventions

- Variable names must be **explicit and self-documenting**: `precursor_mz`, `retention_time_seconds`, `spectrum_peaks`, `matched_peak_count`.
- Abbreviations are only acceptable when **domain-standard**: `mz`, `rt` (in comments only, never in variable names), `ppm`, `Da`, `FDR`.
- Functions must do **one thing**. If a docstring needs the word "and" to describe the function's purpose, split the function.

### 4.4 Docstrings

- All public functions require **NumPy-style docstrings** with `Parameters`, `Returns`, and a brief `Examples` section.
- Private helpers should have at least a one-line summary docstring.

---

## 5. Scientific & Data Integrity

### 5.1 Spectrum Representation

- The canonical in-memory representation is `matchms.Spectrum`.
- **Never strip** these critical metadata fields from a Spectrum:
  - `precursor_mz`
  - `retention_time` (in seconds)
  - `adduct`
  - `compound_name`
- `matchms.Spectrum` objects are **mutable** — flag any operation that silently mutates data in-place.

### 5.2 Precursor Mass Validation (5 ppm Rule) vs Candidate Search Window

The 5-ppm tolerance is **physically mandated** and **not configurable** for **chemical structure integrity verification**:

- Enforced in `SpectrumMetadata.validate_precursor_mass_logic()` (see `models.py:178-225`) and `processing._validate_spectrum_strict_physics()`.
- Enforced in `MolecularStructure.validate_and_compute_mass()` (see `models.py:81-150`).
- Validates that declared precursor m/z matches the theoretical adduct m/z derived from the chemical formula within 5 ppm, and that declared exact mass matches the formula mass within 5 ppm.
- Supported adducts are registered in `cheminformatics.py:compute_adduct_offset()`.
- Unknown adducts or >5 ppm deviations cause `is_physically_valid = False` — this is correct behavior to prevent corrupted physical claims.

**Candidate Retrieval Search Window (`ms1_tolerance`):**
- Candidate prefiltering (`similarity.py:_ms1_prefilter()`) is distinct from structural integrity validation.
- Governed by `similarity.ms1_tolerance` (default `0.02 Da`, or user-configurable PPM window via `ms1_tolerance_unit = "ppm"`).
- Accommodates experimental instrument acquisition tolerances when pairing query spectra with reference library entries, whereas the 5 ppm rule governs internal chemical metadata consistency.

### 5.3 Isotopic Envelopes

- Theoretical isotopic distributions must be computed using `pyteomics.mass.isotopologues` (see `cheminformatics.py:get_isotopic_distribution()`).
- For highly halogenated molecules (Cl, Br), the most abundant isotopologue is often **not** M — validate that the base peak shifts correctly.

### 5.4 Input/Output Formats

- **Supported direct inputs**: mzML, mzXML, MGF, MSP, SQLite (`.db`, `.sqlite`).
- **Explicitly rejected**: vendor raw formats (`.raw`, `.d`, `.wiff`, `.lcd`, `.t2d`, `.baf`). Do not add internal conversion logic.
- **Stable outputs**: CSV with YAML provenance. The `mztab` option is an experimental, non-conformant mzTab-shaped table and is not a stable mzTab-M claim. FBMN `consensus_spectra.mgf` is **not implemented** and must not be described as a shipped output.

---

## 6. Architecture Boundaries

### 6.1 Stable vs Experimental

| Status | Features | Constraint |
|---|---|---|
| **v0.1 Stable** | `cosine`, `modified_cosine`, `massflow annotate`, `massflow db`, CSV export, SQLite libraries | Must not regress; all `@pytest.mark.core` tests must pass. `mztab` is experimental/non-conformant; optional ML/HNSW backends are unqualified |
| **Experimental** | `spec2vec`, `ms2deepscore`, `consensus`, `cascade`, GraphML networking, terminal browser | Frozen outside the 1.0 scope; no expansion without owner authorization; must not break stable paths |

### 6.2 Module Boundaries

- **All raw SQL and schema changes** live exclusively in `src/MassFlow/database.py`. Document migration notes at the top of that file.
- **File I/O** lives in `src/MassFlow/io.py`. No other module should open/write files directly.
- **Configuration** is exclusively via Pydantic models in `src/MassFlow/config.py`. No hardcoded paths or magic numbers.
- **Orchestration** lives in `src/MassFlow/workflow.py`. Individual modules should not call each other's internal functions.

### 6.3 Multiprocessing Awareness

- The parent prepares or resolves the reference store once. Only the compact `LibrarySpec` crosses the worker process boundary, not spectral arrays or a full reference library.
- Workers open the store and stream bounded reference chunks. The search engine generates deterministic per-chunk decoys; candidate and confidence aggregation must remain chunk-invariant.
- Be careful with module-level state: anything placed at module scope will be copied into every worker process.

---

## 7. Commands Quick Reference

```bash
# Environment
uv python pin 3.13 && uv sync               # core deps
uv sync --all-extras                          # developer convenience; optional backends remain experimental/unqualified

# Testing (mandatory before every change)
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v

# Single test file
uv run pytest tests/test_workflow.py -v

# Core contract tests only
uv run pytest -m core -v

# Linting & Type Checking
uv run ruff check .                          # lint
uv run ruff check . --fix                    # lint + autofix
uv run mypy .                                # typecheck
pre-commit run --all-files                   # all hooks

# CLI smoke tests
uv run massflow annotate --config massflow_config.yaml
uv run massflow init --output test_config.yaml
uv run massflow db build --input <library> --output <out.db> --config <cfg> --category library
uv run massflow db inspect <out.db>
uv run massflow db merge --inputs <a.db> --inputs <b.db> --output merged.db
```

---

## 8. Anti-Patterns (Never Do These)

| Anti-Pattern | Why It's Wrong | Correct Approach |
|---|---|---|
| Casting m/z arrays to `float32` | Loss of precision; violates 5-ppm guarantee | Always use `np.array(..., dtype=np.float64)` |
| Using `0` for missing precursor_mz | Ambiguous: a real precursor could be near zero | Use `NaN` |
| `for peak in spectrum.peaks:` in hot paths | O(n) Python overhead on large spectral arrays | Use NumPy vectorized ops or Polars |
| Importing RDKit at module top-level without a try/except | Breaks the guarded fallback if RDKit is unavailable, irrespective of the `chem` extra | Use `_HAS_RDKIT` guard pattern |
| Mocking `pyteomics.mass.calculate_mass` in tests | Defeats the purpose of physics validation | Use real formula strings (e.g., `"C6H6"`) |
| Hardcoding file paths in source | Breaks reproducibility | Use config-driven paths via `MassFlowConfig` |
| Adding SQL queries outside `database.py` | Schema changes become untraceable | Centralize all SQL in `database.py` |
| Using abbreviated variable names (`rt`, `mz_val`) | Reduces readability and maintainability | Use `retention_time_seconds`, `precursor_mz` |
| Introducing new required dependencies | Breaks users who only need the core workflow | Make it an optional extra with the guard pattern |
| Silent data mutation | `matchms.Spectrum` objects are mutable — side effects are hard to debug | Document mutations explicitly; prefer functional transformations |

---

## 9. When in Doubt

1. **Read the existing tests first.** The test files in `tests/` are the most reliable specification of expected behavior.
2. **Consult `CONTRIBUTING.md`** for development workflow, and `docs/ARCHITECTURE.md` for component responsibilities.
3. **Run the test suite** before and after your change. If coverage drops below 80%, add tests.
4. **Respect stable vs experimental boundaries.** If a change affects the v0.1 stable contract (`cosine`, `modified_cosine`, `massflow annotate`, `massflow db`), it requires extra scrutiny.
5. **Ask before guessing.** If the docs, tests, and code disagree, raise the inconsistency rather than picking one arbitrarily.
