"""Model descriptions and their timing and prior validation."""

from __future__ import annotations

from dataclasses import dataclass, field
from math import inf
from numbers import Real
from typing import TYPE_CHECKING, Literal, Protocol

from renewcast.delays import Delay

if TYPE_CHECKING:
    from pytensor.tensor import TensorVariable

type _Timing = Literal["symptom_onset", "serial_interval"]


@dataclass(frozen=True, kw_only=True)
class LognormalPrior:
    """Describe a lognormal prior for the reproduction number.

    Parameters
    ----------
    median : float
        Finite median in secondary infections per primary case under
        constant conditions.
    percentile_2_5 : float
        Finite 2.5th percentile in the same units, strictly between zero
        and the median.
    """

    median: float
    percentile_2_5: float

    def __post_init__(self) -> None:
        """Validate the original-scale prior parameters."""
        if not (
            isinstance(self.median, Real)
            and isinstance(self.percentile_2_5, Real)
            and 0 < self.percentile_2_5 < self.median < inf
        ):
            raise ValueError("Use finite values with 0 < percentile_2_5 < median.")


@dataclass(frozen=True, kw_only=True)
class ConstantReproductionNumber:
    """Describe a reproduction number shared across days.

    Parameters
    ----------
    prior : LognormalPrior
        Prior on the reproduction number in secondary infections per
        primary case under constant conditions.
    """

    prior: LognormalPrior

    def __post_init__(self) -> None:
        """Validate the prior for a constant reproduction number."""
        if not isinstance(self.prior, LognormalPrior):
            raise TypeError("Supply a LognormalPrior for prior.")


@dataclass(frozen=True, kw_only=True)
class Model:
    """Describe a case-driven Poisson model with complete reporting.

    Parameters
    ----------
    reproduction_number_model : ConstantReproductionNumber or callable
        A built-in description or a custom function with keyword-only
        arguments `n_groups` and `n_days`. The fitter expects the function
        to return a finite, nonnegative tensor of shape (group, day).
        Construction stores the function for fitting.
    timing : {"symptom_onset", "serial_interval"}
        Which delays specify the timing of transmission and onset.
    incubation_period : Delay, optional
        Infection to onset in days, starting at lag 1 or later. Required
        for symptom-onset timing only.
    onset_to_transmission : Delay, optional
        Onset to transmission in days, starting at lag 0 or later. Required
        for symptom-onset timing only.
    serial_interval : Delay, optional
        Parent onset to child onset in days, starting at lag 1 or later.
        Required for serial-interval timing only.
    transmission_variation : {"none"}, optional
        Poisson transmission conditional on the onset history and daily R.
    reporting_probability : float, optional
        Fraction of onsets reported. The only supported value is 1.0.
    """

    reproduction_number_model: ConstantReproductionNumber | _CustomReproductionNumber
    timing: _Timing
    incubation_period: Delay | None = None
    onset_to_transmission: Delay | None = None
    serial_interval: Delay | None = None
    transmission_variation: Literal["none"] = "none"
    reporting_probability: float = 1.0
    # Internal order matches the likelihood and simulator: transmission, then incubation.
    _timing_delays: tuple[Delay, Delay] = field(init=False, repr=False, compare=False)

    def __post_init__(self) -> None:
        """Validate the model and resolve the delays used in calculations."""
        if self.reproduction_number_model is ConstantReproductionNumber:
            raise TypeError(
                "Set reproduction_number_model to an instance created with "
                "ConstantReproductionNumber(prior=...)."
            )
        if not (
            isinstance(self.reproduction_number_model, ConstantReproductionNumber)
            or callable(self.reproduction_number_model)
        ):
            raise TypeError(
                "Supply a ConstantReproductionNumber or a callable for "
                "reproduction_number_model."
            )
        if (
            not isinstance(self.transmission_variation, str)
            or self.transmission_variation != "none"
        ):
            raise ValueError(
                "Use transmission_variation='none' for Poisson transmission."
            )
        if (
            not isinstance(self.reporting_probability, Real)
            or self.reporting_probability != 1.0
        ):
            raise ValueError("Use reporting_probability=1.0 for complete reporting.")
        object.__setattr__(self, "_timing_delays", self._resolve_timing_delays())

    def _resolve_timing_delays(self) -> tuple[Delay, Delay]:
        if not isinstance(self.timing, str) or self.timing not in (
            "symptom_onset",
            "serial_interval",
        ):
            raise ValueError("Choose timing 'symptom_onset' or 'serial_interval'.")
        if self.timing == "serial_interval":
            if (
                not isinstance(self.serial_interval, Delay)
                or self.serial_interval.first_lag < 1
                or self.incubation_period is not None
                or self.onset_to_transmission is not None
            ):
                raise ValueError(
                    "For serial_interval timing supply only serial_interval "
                    "starting at lag 1 or later."
                )
            return self.serial_interval, Delay(first_lag=0, pmf_vec=[1])

        if self.serial_interval is not None:
            raise ValueError("Omit serial_interval for symptom_onset timing.")
        if (
            not isinstance(self.incubation_period, Delay)
            or self.incubation_period.first_lag < 1
        ):
            raise ValueError("Supply incubation_period starting at lag 1 or later.")
        if (
            not isinstance(self.onset_to_transmission, Delay)
            or self.onset_to_transmission.first_lag < 0
        ):
            raise ValueError("Supply onset_to_transmission starting at lag 0 or later.")
        return self.onset_to_transmission, self.incubation_period


class _CustomReproductionNumber(Protocol):
    def __call__(self, *, n_groups: int, n_days: int) -> TensorVariable: ...
