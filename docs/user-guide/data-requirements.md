# MassFlow Data Requirements & Metadata Contract

MassFlow employs a rigid Pydantic validation layer to ensure scientific accuracy during spectral annotation. This document outlines the exact metadata requirements for user-provided spectral files (e.g., `.msp`, `.mgf`) and explains how MassFlow processes, repairs, and validates these fields.

## Supported File Formats

MassFlow requires open, vendor-neutral data formats for both query spectra and reference libraries:

*   **Supported:** `.mzML`, `.mzXML`, `.mgf`, `.msp`
*   **Unsupported:** Proprietary vendor formats (`.raw`, `.d`, `.wiff`, `.lcd`, `.t2d`). These must be converted to an open format (like `.mzML`) using tools like ProteoWizard MSConvert prior to ingestion.

## Required Metadata Fields

To successfully pass the `SpectrumMetadata` and `MolecularStructure` validation contracts, the following fields are strictly required for every spectrum:

| Field | Description | Type / Format |
| :--- | :--- | :--- |
| `precursor_mz` | The measured *m/z* of the precursor ion. | Float (e.g., `195.088`) |
| `charge` | The integer charge state of the ion. | Integer (e.g., `1`, `2`, `-1`). *Note: If missing, MassFlow will attempt to impute it.* |
| `mz_array` | Array of fragment *m/z* values. | List of finite floats. Must be strictly increasing, with no exact duplicate fragment *m/z* values. |
| `intensity_array` | Array of fragment intensities. | List of finite floats. Must match the length of `mz_array` and be positive. |

The reader quarantines spectra containing exact duplicate fragment *m/z* rows
and reports `Duplicate fragment m/z values`. Repeating a row adds no distinct ion
evidence, but could otherwise satisfy the row-based `min_matched_peaks` gate.
MassFlow does not merge these rows or infer a centroiding tolerance; resolve the
source representation before importing it. Distinct masses remain separate even
when they are closer than the scoring tolerance.

When the parser yields a spectrum containing non-finite fragment values, the
reader quarantines it and reports `Non-finite fragment m/z values` or
`Non-finite intensity values`. Positive infinity can pass ordering and
positivity checks, and an infinite intensity can corrupt normalization and
downstream similarity scores.

Managed caches built from raw libraries are rebuilt under this validation policy,
and both `massflow annotate` and `massflow db build` log the number and reason of
quarantined reference spectra and record them under `raw_ingestion_rejections` in
the `library_builds` provenance row, so a library smaller than its source file is
visible rather than silent.
Explicitly supplied native stores and spectra passed directly to the scoring API
remain caller-managed; rebuild or check them for duplicate fragment rows before
interpreting matched-peak counts as distinct ion evidence. This check does not
establish fragment identity, identification specificity, or calibrated FDR.

### mzML identity and polarity
For mzML input, MassFlow keeps each MS2 spectrum's native `id` (for example
`controllerType=0 controllerNumber=1 scan=17`) as the query identifier and
records the `positive scan` / `negative scan` term as `ionmode`. The scan
polarity takes precedence over an unsigned `charge state` in the polarity gate,
so a negative-scan query cannot be paired with a positive-mode reference. A
spectrum with no scan-polarity term and no signed charge remains
polarity-unknown and is not polarity-filtered. The reader keeps the declared
charge state; metadata cleaning (matchms `correct_charge`, part of
`clean_metadata`) then re-signs it to match `ionmode`. Polarity is read where the
mzML 1.1 mapping puts it, on the spectrum (directly or through a referenceable
parameter group, as ProteoWizard writes it). It is also read on the nested `scan`
element, where pre-1.0 and some non-conformant writers put it. Contradictory
declarations are **never resolved by picking one**. A spectrum that declares both
`positive scan` and `negative scan` (at either level), or a positive scan with a
negative signed charge, is quarantined with the reason
`Conflicting polarity metadata: …`. An unsigned `charge state=1` in a negative scan
is the converter norm and is accepted. Native IDs label queries only.
In a library they repeat across acquisitions, so the library record ID stays a
generated content/ordinal ID and the native ID is kept as the original ID. For
formats without a record identifier, the fallback label
`<file stem>_query_<n>` uses the zero-based position of the MS2 record in the
source file, counted before any spectrum is quarantined.

### Charge Imputation
If the `charge` is missing, the `matchms` filtering sequence (`make_charge_int`) will attempt to derive it. If the charge cannot be determined, the strict 5 ppm mass comparison is skipped for that spectrum (an unknown charge disables the check per the `SpectrumMetadata` contract); the spectrum remains analyzable through classical cosine scoring.

## Optional & Conditionally Required Metadata

While not strictly required for basic ingestion, the following fields unlock advanced validation, structural verification, and Machine Learning capabilities.

### 1. `adduct` and `ionmode`
MassFlow rigorously validates the relationship between `precursor_mz`, `charge`, exact mass, and the ionization adduct.

*   **`adduct`:** Must be an ionization adduct whose chemistry MassFlow recognises. The registry covers the common LC-MS adducts (`[M+H]+`, `[M-H]-`, `[M+Na]+`, `[M+NH4]+`, `[M+K]+`, `[M+Cl]-`, `[M+HCOO]-`, `[M+CH3COO]-`, multiply-charged and solvent/water-loss variants — see `docs/user-guide/validation.md` for the full table and offsets).
    *   **Notation is canonicalised, so library spellings are accepted:** `M+H`, `[M+H]1+`, `[M+H]+1`, `[m+h]+`, interior whitespace, and unbalanced brackets all resolve to `[M+H]+`; alias chemistry such as `M+FA-H` / `M+HCOOH-H` (formate), `M+OAc` / `M+Ac-H` (acetate), `M+ACN+H`, and `M-H2O+H` resolves too. The stored value is rewritten to the canonical spelling.
    *   Prose descriptions (e.g. "sodium adduct") and adducts outside the registry cannot be resolved, so strict validation fails for those spectra; normalisation never guesses, and a resolved adduct must still clear the 5 ppm tolerance.
*   **`ionmode`:** Must be exactly `"positive"`, `"negative"`, or `"neutral"`.

**Imputation Behavior:**
*   If `adduct` is missing but `ionmode` is provided, MassFlow defaults to `[M+H]+` for positive mode and `[M-H]-` for negative mode.
*   The `matchms` filter `derive_adduct_from_name` will attempt to parse the adduct from the compound name if possible.

### 2. Structural Identifiers (`smiles`, `inchi`, `inchikey`)
Structural identifiers are optional, but their presence fundamentally alters how MassFlow validates the spectrum.

#### The 5 ppm Strict Mass Validation
If a **`smiles`**, **`inchi`**, or **`formula`** is provided, MassFlow triggers rigorous structural validation:

1.  **Parsing:** The structure is parsed using RDKit (when a formula is not already declared). If the SMILES/InChI is syntactically invalid and the `matchms` repair filters could not fix it, the spectrum is flagged as physically invalid.
2.  **Theoretical Calculation:** The theoretical monoisotopic exact mass of the molecule is calculated (pyteomics from the declared formula; RDKit + pyteomics from the structure otherwise).
3.  **Conflict Checking:** If your library provides an `exact_mass` field alongside the structure, MassFlow checks for conflicts. If the provided mass deviates from the calculated mass by **> 5.0 ppm**, the spectrum is flagged as physically invalid, assuming a corrupted library entry.
4.  **Adduct Validation:** If the exact mass is known and the `adduct` is standard, MassFlow calculates the theoretical *m/z* of the precursor ion. If the experimental `precursor_mz` deviates from this theoretical *m/z* by **> 5.0 ppm**, the spectrum is flagged as physically invalid.

**Enforcement in the pipeline** — "physically invalid" spectra are rejected by the processing gate in the classical `annotate`/`db build` paths (see `docs/user-guide/validation.md`): query spectra are rejected and counted per file (an all-rejected file is an explicit failure), raw reference-library entries abort the annotate run, and `db build` quarantines them. Spectra without structural claims are exempt from the gate.

#### Isotopic Envelope Generation
When a valid **`smiles`** is present, MassFlow automatically calculates a theoretical MS1 isotopic envelope (M, M+1, M+2, etc., normalized to the base peak). This theoretical envelope acts as a ground-truth signature, used by advanced ML routing and the `ConsensusEngine` to break ties between competing MS2 fragmentation annotations. If `smiles` is missing, this advanced credibility check cannot be performed.

### 3. General Metadata
| Field | Description | Type / Format |
| :--- | :--- | :--- |
| `retention_time` | Chromatographic retention time. | Float (seconds). Known source units are converted; missing or ambiguous values stay missing. Original time evidence is retained in `retention_time_source`. |
| `exact_mass` | Provided monoisotopic mass. | Float. Will be auto-calculated if SMILES is present. |
| `formula` | Chemical formula. | String (e.g., `C8H10N4O2`). Will be auto-calculated if SMILES is present. |

## Metadata Harmonization Pipeline

During ingestion, MassFlow runs a series of `matchms` filters (configurable via `ProcessingConfig`) designed to repair common library issues before strict Pydantic validation:

1.  `default_filters`: Normalizes common keys (e.g., `mz` -> `precursor_mz`).
2.  `repair_inchi_inchikey_smiles`: Attempts to fix broken formatting in structural identifiers.
3.  `harmonize_undefined_*`: Cleans up undefined strings (e.g., "N/A", "null") in structural fields.
4.  `derive_formula_from_name` & `derive_adduct_from_name`: Attempts to extract missing data from the `compound_name` string.

If these filters cannot repair a non-standard entry, and it lacks the critical fields (or violates the 5 ppm physics check when structural identifiers are present), the spectrum is rejected by the strict processing gate: counted per query file (see the [failure model](results.md)), fatal for raw reference libraries during `annotate`, and quarantined during `db build`.
