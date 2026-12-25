"""Renewal-equation modeling of infectious disease outbreaks."""

from importlib.metadata import version as _version

from renewcast.delays import Delay
from renewcast.simulation import simulate_continuation, simulate_outbreak

__all__ = ["Delay", "__version__", "simulate_continuation", "simulate_outbreak"]

__version__ = _version("renewcast")
