from importlib.metadata import version

import bohaemia


def test_installed_package_has_version() -> None:
    assert version(bohaemia.__name__)
