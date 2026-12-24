from importlib.metadata import version

import renewcast


def test_public_api():
    assert set(renewcast.__all__) == {"Delay", "__version__"}


def test_version_matches_installed_metadata():
    assert renewcast.__version__ == version("renewcast")
