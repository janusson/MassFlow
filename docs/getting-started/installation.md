# Installation

MassFlow requires **Python 3.13** (`>=3.13,<3.14`); Python 3.14 is not qualified. It relies heavily on standard scientific Python libraries (like `numpy`, `polars`, and `matchms`) and is explicitly designed to remain lightweight and dependency-minimal.

---

## Dependency Policy & Recommendation

The MassFlow project uses `pyproject.toml` and `uv.lock` as the single source of truth for packaging, versioning, and dependencies.

**Using `uv` is strictly recommended** to ensure you are running MassFlow in a fully reproducible, isolated virtual environment without encountering complex OS-specific dependency conflicts.

### Installing with `uv`

If you haven't already, install [uv](https://github.com/astral-sh/uv).

Then, clone the repository and sync the environment:

```shell
git clone https://github.com/janusson/MassFlow.git
cd MassFlow
uv python pin 3.13
uv sync
```

This will automatically create a `.venv` directory, resolve the locked dependencies, and install MassFlow as an editable CLI tool.

### Core installation contract

The core install is **not** RDKit-free. The locked `matchms` dependency requires
`rdkit>=2024.3.5`, so `uv sync` or `pip install massflow-msms` installs RDKit
transitively even when no extra is selected. The `chem` extra declares MassFlow's
own direct RDKit requirement; it does not add or remove RDKit from the transitive
core resolution.

MassFlow retains guarded fallbacks when RDKit is unavailable, but that is not the
supported core installation contract with the current lockfile. A genuinely
RDKit-free core installation is not claimed.

The PyPI distribution name is `massflow-msms`. The installed import package is `MassFlow` and the command-line entry point is `massflow`; neither public interface is renamed by the distribution name.

The locally tested contract is Python 3.13 on macOS arm64 and Linux. A clean
no-extra wheel install was verified to import MassFlow from `site-packages`,
expose the CLI, and install RDKit transitively. Windows is not qualified.

### Optional features

PyTorch/gensim/spec2vec/ms2deepscore (`ml`), hnswlib (`hnsw`), watchfiles
(`watch`), Textual (`tui`), and MassFlow's direct chemistry APIs (`chem`) are
available as explicit extras:

```shell
# Machine-learning packages (not usable with the locked matchms; see below)
uv sync --extra ml

# MassFlow direct chemistry APIs (RDKit is already present transitively in core)
uv sync --extra chem

# HNSW approximate candidate retrieval (hnswlib)
uv sync --extra hnsw

# File-watching mode (`massflow watch`)
uv sync --extra watch

# Interactive terminal console (`massflow tui`)
uv sync --extra tui
```

(Zarr needs no extra: it is always installed as a core dependency.)

Only the default/core install is release-qualified. Optional extras are
experimental/optional and are not exercised by the 0.1.0a1 release qualification;
`ml` and `hnsw` in particular are unqualified backends.

The `ml` extra installs, but `spec2vec` 0.9.1 cannot be imported with the locked
`matchms` 0.33.1, so the Spec2Vec and MS2DeepScore engines still refuse to run.

Extras can be combined, e.g. `uv sync --extra ml --extra hnsw`. The equivalent `pip` syntax is `pip install -e ".[ml,hnsw]"`.

You can now run MassFlow commands natively via `uv run`:

```shell
uv run massflow --help
```

---

## Alternative Installation (Standard `pip`)

If you cannot use `uv`, you can install MassFlow directly using standard `pip` within a virtual environment. However, you will not benefit from the strict dependency locking provided by `uv.lock`.

```shell
git clone https://github.com/janusson/MassFlow.git
cd MassFlow

# Create a virtual environment
python3.13 -m venv .venv
source .venv/bin/activate  # On Windows, use `.venv\Scripts\activate`

# Install the package
pip install -e .
```

You can now run MassFlow directly:

```shell
massflow --help
```

---

## Development Installation

If you intend to contribute to MassFlow or run the automated test gate, you need to install the development dependencies (such as `pytest` and `pytest-cov`).

Using `uv` (recommended):
```shell
# Developer convenience only; this does not qualify optional extras.
uv sync --all-groups --all-extras
uv run pytest
```

Using `pip`:
```shell
pip install -e .
pip install -e ".[chem,ml,hnsw,watch,tui]"  # optional extras as needed
```

## Reproducible Environments

MassFlow treats dependency reproducibility as a first-class property:

- **`uv.lock` is committed.** The lockfile pins the exact resolved versions
  of every dependency (including transitive ones) for the supported Python
  version.
- **Supported Python version:** 3.13 (`requires-python = ">=3.13,<3.14"`,
  `.python-version`).
- **CI installs strictly from the lockfile** (`uv sync --frozen`) and fails
  when the lockfile is out of date (`uv lock --check`).

Two people checking out the same commit therefore recreate the same
environment with:

```shell
git checkout <commit>
uv sync --frozen
```

The resolved dependency versions and the committed lockfile's SHA-256 are
recorded in every run's provenance file (`run_provenance.json`), so a given
result can always be traced back to the exact software environment that
produced it.
