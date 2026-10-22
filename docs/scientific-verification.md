# Independent numerical reference verification

## Design and execution plan

This bounded laboratory checks MassFlow's existing public numerical interfaces
against independent constants, elementary arithmetic, and deterministic
metamorphic properties. It adds no production chemistry or dependencies. The
reference cases are constructed mathematical inputs, never measured spectra.
The baseline is `ffef50bff913fcf400cb3de72595dab50e4f3fd8`.

- [x] Freeze source-attributed constants and explicit numerical tolerances in
  `tests/fixtures/verification/nist-2026-10.json`.
- [x] Exercise formula/adduct masses, the theoretical denominator of ppm error,
  the repository's 5 ppm acceptance policy, charge spacing, halogen binomial
  envelopes, and exhaustive tiny spectra whose peak assignments are unique.
- [x] Exercise scaling, symmetry, translation, missing-value propagation,
  float64 preservation, and input immutability without copying production
  matching or isotopologue-generation code into the oracle.
- [x] Demonstrate selected tests reject temporary realistic mutations, restoring
  production files immediately afterward; retain any genuine oracle failure.
- [x] Add a bounded PR/manual/weekly workflow with JUnit artifacts; run the
  mandatory full coverage, Ruff, and mypy gates on the final tree.

## Evidence boundary

Passing proves agreement only for the stated mathematical domains and tolerance
budgets. It does not establish experimental mass accuracy, identification,
ionization probability, isotope abundance in an actual sample, calibrated FDR,
or clinical/regulatory validity. The 5 ppm threshold is repository policy, not a
universal physical law. No experimental fixture or spectrum is generated here.

Open defects have separate owners: PR #103 (charge/adduct contradiction), #104
(mixed direct/neutral-loss prefilter recall), #105 (precursor removal by the
fragment window), and #101 (missing precursor ingestion). This suite does not
fix or reimplement those paths. Missingness checks here cover ppm NaN
propagation and the existing search result boundary.

## Independent references

The JSON stores source decimal strings, isotope mass uncertainties, and the
published representative isotopic compositions. It is reviewed and versioned;
tests neither fetch live values nor read pyteomics mass tables for expectations.
Sources were inspected on 2026-10-22 UTC:

- NIST *Atomic Weights and Isotopic Compositions*: [H](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=H),
  [C](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=C),
  [N](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=N),
  [O](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=O),
  [Na](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Na),
  [Cl](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Cl),
  [Br](https://physics.nist.gov/cgi-bin/Compositions/stand_alone.pl?ele=Br).
- NIST [2022 CODATA electron mass in u](https://physics.nist.gov/cgi-bin/cuu/Value?meu%7Csearch_for=mass+of+electron).

Mass references sum source constants with `Decimal`, then apply signed electron
corrections and divide by absolute charge. This checks conventional atomic-mass
adduct arithmetic; electron binding energies are outside the current API.
CHNO/Na mass comparisons allow 0.2 microdalton absolute error for differences
between historical dependency tables and the pinned reference. Bromine isotope
positions allow 10 microdaltons: the displayed Br mass uncertainties are
1.4 microdaltons per atom, and tested formulas have up to six atoms. Isotope
intensities allow 2 parts per million absolute relative abundance, above the
API's six-decimal rounding quantum. Chlorine positions use a tighter
1-microdalton allowance for rounding and table differences. These are software agreement budgets, not
sample or instrument uncertainty estimates.

For a two-isotope element, the independent reference is the closed-form
binomial probability `choose(n,k) p_light**(n-k) p_heavy**k`; normalize by its
largest term. This avoids production isotopologue enumeration and nominal-mass
binning. Six Cl atoms have their base peak at one heavy atom (M+2), whereas six
Br atoms have theirs at three heavy atoms (M+6).

Exhaustive scoring checks enumerate all 49 nonempty pairs of three-bin peak
subsets for each classical scorer. Widely spaced bins guarantee a unique
assignment; the modified-cosine cases have only shifted matches. The oracle is
the Decimal vector inner product divided by both Euclidean norms. This does
not assert greedy assignment is globally optimal for ambiguous spectra.

## Run and retain results

```bash
uv sync --frozen
uv run pytest tests/test_verification_references.py -v --junitxml=verification-junit.xml
uv run pytest --cov=src/MassFlow --cov-report=xml --cov-fail-under=80 -v
uv run ruff check .
uv run mypy .
```

The dedicated workflow runs on pull requests, manual dispatch, and weekly on
Monday at 08:17 UTC. It has read-only repository permissions, a 15-minute
timeout, no network-dependent oracle, and uploads JUnit plus runtime versions
for 14 days even on failure. Scheduled runs use the default branch; the draft
PR alone does not activate that schedule. Existing CI retains the full release
coverage gate. A failed scientific assertion stays a failure: investigate the
oracle and implementation, record provenance and owner, and do not loosen its
tolerance or add an xfail merely to make CI green.

## Mutation sensitivity record

On 2026-10-22 UTC, three temporary production mutations were tested against the
real public APIs in separate pytest processes. Each mutation produced exit 1
with scientific assertion failures, then the original source was restored
byte-for-byte. No mutation or production fix is committed with this suite.

| Temporary mutation | Focused selector (`pytest tests/test_verification_references.py -q -k ...`) | Result |
| --- | --- | --- |
| Divide ppm error by measured m/z instead of theoretical m/z | `test_ppm_uses_theoretical_denominator` | 3 failed |
| Add signed electron mass instead of subtracting it from atomic adduct mass | `test_formula_adduct_mass_against_nist_decimal_arithmetic` | 48 failed |
| Normalize isotope abundances by the lowest-mass bin instead of the largest bin | `test_halogen_envelope_against_closed_form_binomial` | 3 failed, 3 passed |

These are sensitivity checks, not discovered production defects. The passing
single-atom and Cl2 cases in the third probe are expected: their most abundant
isotope bin is already M. Br2, Br6, and Cl6 detect the mutation.

## Local verification record

Verified on macOS arm64 with Python 3.13.12 on 2026-10-22 UTC, from this isolated
worktree and its installed `src/MassFlow` package. Dependencies came from
`uv sync --frozen --extra chem --extra tui --extra watch`; no ML extras were
needed. The dedicated reference workflow uses the locked core dependency set.

| Command | Result |
| --- | --- |
| Mandatory coverage command above, before changes | 1,356 passed, 7 skipped, 35 deselected; 82.39% coverage |
| `uv run pytest tests/test_verification_references.py -v --junitxml=...` | 222 passed in 6.10 seconds |
| Mandatory coverage command above, final tree | 1,578 passed, 7 skipped, 35 deselected; 82.68% coverage |
| `uv run ruff check .` | Passed |
| `uv run ruff format --check .` | 137 files already formatted |
| `uv run mypy .` | No issues in 146 source files; existing untyped-body notes |
| Workflow YAML parse and `git diff --check` | Passed |

The baseline reported 79 warnings and the final suite 81, including SQLite
unclosed-connection resource warnings. The focused reference run reported no
warnings. These local results do not establish GitHub-hosted workflow execution;
the PR and scheduled workflow still need to run there. The primary dirty
checkout and all unrelated worktrees were preserved.
