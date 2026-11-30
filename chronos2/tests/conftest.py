import pytest


def pytest_configure(config):
    config.addinivalue_line("markers", "slow: calibration/recovery simulations (minutes)")


def pytest_collection_modifyitems(config, items):
    if "slow" in (config.getoption("-m") or ""):
        return
    skip = pytest.mark.skip(reason="slow: run with -m slow")
    for it in items:
        if "slow" in it.keywords:
            it.add_marker(skip)
