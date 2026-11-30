# Contributing to `q2-eskape`

Thank you for your interest in contributing to `q2-eskape`! We welcome contributions from bioinformaticians, microbiologists, infection-control and built-environment researchers, and developers.

---

## How to Contribute

### 1. Reporting Bugs
- Search existing [GitHub Issues](https://github.com/LaBiOmicS/q2-eskape/issues) to verify the bug hasn't been reported.
- Open a new issue using the **Bug Report** template.
- Include full CLI command invocations, the QIIME 2 version, the taxonomy database used, and complete error tracebacks.

### 2. Suggesting Features
- Open an issue using the **Feature Request** template.
- Provide the microbiological or pharmacological rationale, with references.

### 3. Submitting Pull Requests (PRs)
1. Fork the repository and create a feature branch:
   ```bash
   git checkout -b feature/my-new-feature
   ```
2. Install the package in editable mode inside an official QIIME 2 environment (2026.10 or amplicon 2024.10), with the test tools from `environment.yml`:
   ```bash
   conda env update -n qiime2-2026.10 --file environment.yml
   conda activate qiime2-2026.10
   pip install -e . --no-deps
   qiime dev refresh-cache
   ```
3. Write clean, PEP 8 compliant code and add unit tests under `q2_eskape/tests/`.
4. Run the tests and the linter locally:
   ```bash
   pytest && flake8
   ```
5. Commit your changes with informative commit messages and push to your fork.
6. Submit a Pull Request targeting the `main` branch.

---

## Code Style & Testing
- Code formatting follows PEP 8 (maximum line length 99, see `.flake8`).
- Ensure all public functions have descriptive docstrings.
- PRs will only be merged if all GitHub Actions CI checks pass on both supported QIIME 2 releases.
- `q2_eskape/data/eucast_intrinsic_weights.tsv` is generated, not edited by hand: change `scripts/extract_eucast_weights.R`, re-run it and commit both. Every row must name the EUCAST table that supports it in `eucast_rule_source`.
- New synonyms or species complexes in `synonyms_and_complexes.tsv` must follow EUCAST or a cited taxonomic source.
- Record user-visible changes in `CHANGELOG.md`.
