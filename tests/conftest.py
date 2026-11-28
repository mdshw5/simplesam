import importlib.util
from pathlib import Path

import pytest


@pytest.fixture(scope="session")
def simplesam_module():
    spec = importlib.util.spec_from_file_location(
        "simplesam_module",
        Path(__file__).resolve().parents[1] / "simplesam.py",
    )
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module
