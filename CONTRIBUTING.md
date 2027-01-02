# Contributing to ITU-Rpy

We welcome all contributions to grow and improve ITU-Rpy—whether filing bug reports, improving documentation, adding tests, or submitting patches for new or fixed behavior. This guide covers everything you need to get started.

## Development Setup

ITU-Rpy requires **Python >= 3.10** (see [`pyproject.toml`](pyproject.toml)).

Fork the repository on [GitHub](https://github.com/inigodelportillo/ITU-Rpy/), clone your fork, and create a branch off `master`:

```bash
git clone https://github.com/<your-username>/ITU-Rpy.git
cd ITU-Rpy
git checkout -b my-change origin/master
```

Install the package in editable mode with the development dependencies (`pytest`, `pytest-xdist`, `pytest-cov`, `ruff`, `mypy`, `matplotlib`, `cartopy`, `pandas`, `build`, and `twine`):

```bash
pip install -e ".[dev]"
```

Or with [`uv`](https://docs.astral.sh/uv/):

```bash
uv pip install -e ".[dev]"
```

To build the documentation locally as well, include the `docs` extra:

```bash
pip install -e ".[dev,docs]"
```

## Code Quality and Type Checks

CI runs the following checks in [`.github/workflows/build.yml`](.github/workflows/build.yml) (configured in [`ruff.toml`](ruff.toml) and [`pyproject.toml`](pyproject.toml)):

```bash
# Lint (target Python 3.10, line length 127)
ruff check .

# Check formatting (or drop --check to auto-format)
ruff format --check .
ruff format .

# Static type checking (public APIs and core modules)
mypy
```

Note on `mypy`: internal versioned `_ITU*` classes in `itur/models/` are excluded from `disallow_untyped_defs`, while public module-level wrapper functions and core modules (`itur/_typing.py`, `itur/data_registry.py`, `itur/data_manager.py`, `itur/utils.py`, `itur/plotting.py`, and `itur/__init__.py`) are fully annotated and type-checked.

## Running Tests

Tests live under [`test/`](test/), with deterministic property/invariant fuzz tests under [`test/fuzz/`](test/fuzz/).

```bash
# Run the full test suite in parallel (matches CI)
pytest -n auto --dist=worksteal

# Run with coverage (matches the CI Python 3.12 job)
pytest -n auto --dist=worksteal --cov=itur --cov-report=xml

# Run a single model test module or validation subset
pytest test/itu618_test.py
pytest test/ITU_validation_test.py -k "618"

# Run the fuzz test suite or a single fuzz module
pytest test/fuzz/
pytest test/fuzz/test_fuzz_itu618.py
```

[`test/conftest.py`](test/conftest.py) automatically saves and restores all global ITU-R model versions around every pytest test (and `HermeticTestCase` in [`test/hermetic.py`](test/hermetic.py) provides the same guarantee for `unittest` subclasses), so tests using `change_version()` do not leak state.

### Known Bugs and Strict `xfail`

Confirmed bugs discovered by the fuzz suite in [`test/fuzz/`](test/fuzz/) are marked with `@pytest.mark.xfail(..., strict=True)` so CI stays green while strictly tracking known issues. When you fix a bug covered by one of these tests, remove the `xfail` marker in the same PR (strict mode will fail if a passing test is still marked `xfail`).

## Dataset Management

ITU-Rpy splits its datasets into two groups (see [`pyproject.toml`](pyproject.toml) and [`itur/data_registry.py`](itur/data_registry.py)):

- **Bundled datasets** (`530`, `676`, `678`, `839`, `1853`) are shipped directly inside the Python wheel.
- **Large digital map datasets** (`453`, `836`, `837`, `840`, `1510`, `1511`, `2145`) remain checked into `itur/data/` in git as the canonical source for GitHub Release archives (`data-v1` / `data-v2`) and are downloaded on first use via `pooch` when running from an installed wheel.

When working from a git checkout, [`itur/data_manager.py`](itur/data_manager.py) reads files directly from `itur/data/` before checking the cache or network, so no download is required to run tests locally.

### CLI Commands

[`itur/__main__.py`](itur/__main__.py) provides commands to manage the local cache (useful when testing an installed wheel or preparing an offline environment):

```bash
# Download all external datasets (or specify dataset IDs, e.g. 840 836)
python -m itur download all
python -m itur download 840 836

# Re-download even if cached / show progress bars (requires tqdm)
python -m itur download all --force --progressbar

# Print or clear the local cache directory
python -m itur cache-dir
python -m itur clear-cache
```

### Environment Variables

- `ITUR_OFFLINE=1` (also accepts `true` or `yes`, case-insensitive) — disable network dataset downloads. Useful when verifying offline or wheel behavior.
- `ITUR_DATA_DIR` — override the local cache directory (defaults to `pooch.os_cache("itur")`).
- `ITUR_DATA_BASE_URL` — override the base download URL for dataset archives (useful when testing against a local server).

### Packaging Dataset Archives (Maintainers)

Maintainers build deterministic `.tar.gz` archives and `SHA256SUMS.txt` from `itur/data/` using [`scripts/package_datasets.py`](scripts/package_datasets.py) (also invoked by [`.github/workflows/publish-data-release.yml`](.github/workflows/publish-data-release.yml)):

```bash
# Package all external datasets into dist_data/
python scripts/package_datasets.py

# Package specific datasets into a custom output directory
python scripts/package_datasets.py 840 2145 --out-dir dist_data
```

Do not commit generated archives (`dist_data/`) or build outputs (`dist/`). [`pyproject.toml`](pyproject.toml) excludes archived `recs/` files from package distributions, and CI checks that built wheels and sdists stay under 5 MB.

## Building the Documentation

Install the documentation dependencies and build with warnings treated as errors (matching the `docs` job in [`.github/workflows/build.yml`](.github/workflows/build.yml)):

```bash
pip install -e ".[docs]"
sphinx-build -W --keep-going -b html docs docs/_build/html
```

Docstrings use NumPy style and are rendered with `sphinx.ext.napoleon` (configured in [`docs/conf.py`](docs/conf.py)).

## Pull Request and Style Conventions

- Branch off `master` and open a pull request against `master`. Changes are reviewed before merging.
- Keep `ruff check .`, `ruff format --check .`, `mypy`, relevant tests, and the Sphinx docs build passing.
- Follow existing repository conventions and [PEP 8](https://peps.python.org/pep-0008/) / [PEP 257](https://peps.python.org/pep-0257/).
- Document new features and ITU-R recommendations with NumPy-style docstrings, type annotations on public module-level wrappers, and examples where appropriate.
- Add unit tests for new behavior or bug fixes, and preserve existing validation and fuzz coverage (updating strict `xfail` markers when fixing known bugs).
- Keep PRs focused and avoid committing generated files such as `dist/`, `dist_data/`, or `docs/_build/`.

## Bug Reports and Feature Requests

If you encounter a problem with ITU-Rpy or have an idea for a new feature, please submit it to the [GitHub issue tracker](https://github.com/inigodelportillo/ITU-Rpy/issues).

Including a link to the relevant source files and, when possible, a minimal reproducible example will help us investigate and fix the issue quickly.

## Improving Documentation

ITU-Rpy welcomes documentation contributions in both categories:

- **API reference**: generated from NumPy-style [docstrings](https://peps.python.org/pep-0257/) in the ITU-Rpy source code.
- **Narrative documentation**: tutorials, guides, and validation pages located in the [`docs/`](docs/) directory of the repository.
