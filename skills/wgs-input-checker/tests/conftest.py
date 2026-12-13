"""Fixtures for the wgs-input-checker tests; helpers are in wic_test_helpers.py."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

# --import-mode=importlib (pytest.ini) puts no test folder on sys.path; the helper module has a
# name unique across skills.
sys.path.insert(0, str(Path(__file__).resolve().parent))

from wic_test_helpers import DEMO_CASE, load  # noqa: E402


@pytest.fixture(scope="session")
def vcf():
    return load("wic_vcf")


@pytest.fixture(scope="session")
def alignment():
    return load("wic_alignment")


@pytest.fixture(scope="session")
def pedigree():
    return load("wic_pedigree")


@pytest.fixture(scope="session")
def inputs():
    return load("wic_inputs")


@pytest.fixture(scope="session")
def checks():
    return load("wic_checks")


@pytest.fixture(scope="session")
def estimates():
    return load("wic_estimates")


@pytest.fixture(scope="session")
def qc():
    return load("wic_qc")


@pytest.fixture(scope="session")
def mr():
    return load("wic_must_review")


@pytest.fixture(scope="session")
def outputs():
    return load("wic_outputs")


@pytest.fixture(scope="session")
def cio():
    return load("wic_contract_io")


@pytest.fixture(scope="session")
def defaults():
    return load("wic_config").load_defaults()


@pytest.fixture()
def demo_dir():
    return DEMO_CASE
