# Contributing to PME-toolkit

Thank you for your interest in contributing to **PME-toolkit**.

The project is currently developed primarily as a research software repository, but contributions and suggestions are welcome.

---

# Types of contributions

Contributions may include:

* bug reports
* documentation improvements
* benchmark extensions
* code improvements
* Python and MATLAB implementation contributions
* additional test cases

---

# Community discussions

Use [GitHub Discussions](https://github.com/cnr-inm-mao/pme-toolkit/discussions) for usage questions, methodological exchange, preliminary ideas and research applications. Use Issues for reproducible problems or concrete enhancements.

Please follow the [community code of conduct](CODE_OF_CONDUCT.md). The [roadmap](ROADMAP.md) summarizes current capabilities and community priorities.

---

# Reporting issues

Please use the GitHub **Issues** tab to report:

* bugs
* unexpected behavior
* documentation inconsistencies
* installation or execution problems

When reporting an issue, please include:

* operating system
* MATLAB or Python version
* exact command used
* error message (if any)

---

# Development workflow

The recommended workflow is:

1. Fork the repository
2. Create a feature branch

```
git checkout -b feature/my_feature
```

3. Implement the change
4. Run tests
5. Open a pull request

---

# Code style

## MATLAB

* follow MATLAB package structure (`+pme`)
* avoid global variables
* keep functions small and modular
* document functions with MATLAB help blocks

## Python

* follow PEP8 where applicable
* place code under `python/src/pme_toolkit/`
* include tests when adding functionality

---

# Testing

Before submitting a pull request, please run the repository tests.
Run the following commands from the repository root.

### MATLAB

```
matlab -batch "run('tests/matlab/run_tests.m')"
```

### Python

```
python -m pip install -e './python[dev]'
python -m pytest tests/python -q
```

### Documentation

```sh
python -m pip install mkdocs mkdocs-material
python -m mkdocs build --strict
```

Pull requests build the documentation without publishing it. Changes merged
into `main` are published only after the strict build succeeds.

---

# Benchmarks and datasets

When adding new benchmark cases:

* place them under `benchmarks/`
* include a README describing the case
* document dataset dependencies in `databases/`
* set `solver` explicitly (`auto` for the usual workflow), along with `CI`
* keep MATLAB/Python input semantics aligned and describe the validation
  actually performed for the case

Large datasets should **not be stored directly in Git**.

---

# License

By contributing to this project you agree that your contributions will be released under the repository license (MIT).

