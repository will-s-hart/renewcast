from importlib.metadata import version

import renewcast


def test_public_api():
    assert set(renewcast.__all__) == {
        "ConstantReproductionNumber",
        "Delay",
        "Fit",
        "GammaPrior",
        "LognormalPrior",
        "Model",
        "ModelFitter",
        "PiecewiseReproductionNumber",
        "__version__",
        "compute_additional_case_risk",
        "compute_additional_transmission_risk",
        "fit_model",
        "fit_windowed_reproduction_number",
        "simulate_outbreak",
        "simulate_continuation",
    }


def test_version_matches_installed_metadata():
    assert renewcast.__version__ == version("renewcast")
