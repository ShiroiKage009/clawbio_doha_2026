"""Fixtures for the exomiser-prioritizer tests; helpers are in exo_test_helpers.py."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

# --import-mode=importlib (pytest.ini) puts no test folder on sys.path; the helper module has a
# name unique across skills.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from exo_test_helpers import load  # noqa: E402


@pytest.fixture(scope="session")
def parse():
    return load("exo_parse")


@pytest.fixture(scope="session")
def runner():
    return load("exo_runner")


@pytest.fixture(scope="session")
def skill():
    return load("exomiser_prioritizer")


@pytest.fixture(scope="session")
def cio():
    return load("exo_contract_io")
