"""Renewal-equation modeling of infectious disease outbreaks."""

from importlib.metadata import version as _version

from renewcast.delays import Delay

__all__ = ["Delay", "__version__"]

__version__ = _version("renewcast")
