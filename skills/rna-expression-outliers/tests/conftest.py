"""Fixtures for the rna-expression-outliers tests; helpers are in reo_test_helpers.py."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

# --import-mode=importlib (pytest.ini) puts no test folder on sys.path; the helper module has a
# name unique across skills.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from reo_test_helpers import load  # noqa: E402


@pytest.fixture(scope="session")
def matrix():
    return load("reo_matrix")


@pytest.fixture(scope="session")
def outrider():
    return load("reo_outrider")


@pytest.fixture(scope="session")
def skill():
    return load("rna_expression_outliers")


@pytest.fixture(scope="session")
def cio():
    return load("reo_contract_io")


@pytest.fixture(scope="session")
def defaults(skill):
    return skill.load_defaults(None)
