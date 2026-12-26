from importlib.metadata import version

import renewcast


def test_public_api():
    assert set(renewcast.__all__) == {
        "ConstantReproductionNumber",
        "Delay",
        "LognormalPrior",
        "Model",
        "__version__",
        "simulate_outbreak",
        "simulate_continuation",
    }


def test_version_matches_installed_metadata():
    assert renewcast.__version__ == version("renewcast")
