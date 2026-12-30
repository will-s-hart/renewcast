"""Renewal-equation modeling of infectious disease outbreaks."""

from importlib.metadata import version as _version

from renewcast.delays import Delay
from renewcast.estimation import fit_windowed_reproduction_number
from renewcast.fitting import ModelFitter, fit_model
from renewcast.model import (
    ConstantReproductionNumber,
    GammaPrior,
    LognormalPrior,
    Model,
    PiecewiseReproductionNumber,
)
from renewcast.results import Fit
from renewcast.risk import (
    compute_additional_case_risk,
    compute_additional_transmission_risk,
)
from renewcast.simulation import simulate_continuation, simulate_outbreak

__all__ = [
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
    "simulate_continuation",
    "simulate_outbreak",
]

__version__ = _version("renewcast")
