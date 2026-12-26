"""Renewal-equation modeling of infectious disease outbreaks."""

from importlib.metadata import version as _version

from renewcast.delays import Delay
from renewcast.model import ConstantReproductionNumber, LognormalPrior, Model
from renewcast.risk import (
    compute_additional_case_risk,
    compute_additional_transmission_risk,
)
from renewcast.simulation import simulate_continuation, simulate_outbreak

__all__ = [
    "ConstantReproductionNumber",
    "Delay",
    "LognormalPrior",
    "Model",
    "__version__",
    "compute_additional_case_risk",
    "compute_additional_transmission_risk",
    "simulate_continuation",
    "simulate_outbreak",
]

__version__ = _version("renewcast")
