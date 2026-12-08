# Contributing to topotherm

Thank you for considering a contribution! For major changes, please open an
issue first to discuss what you would like to change. Bug reports and small
PRs are welcome directly.

Full guidelines: [docs/source/contribute.rst](docs/source/contribute.rst)

## Quickstart

```bash
git clone https://github.com/jylambert/topotherm.git
cd topotherm

# create & activate an environment (conda/mamba recommended)
mamba env create -f environment.yml -n topotherm-dev
mamba activate topotherm-dev

# install in editable mode with dev & docs extras
pip install -e ".[dev,docs]"

# install pre-commit hooks (lint + format on every commit)
pre-commit install
```

## Before opening a PR

```bash
ruff check .
pytest
```

Both must pass. Currently they run in CI on Python 3.10 to 3.15.
