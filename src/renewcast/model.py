"""Model descriptions and their timing and prior validation."""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass, field
from math import inf
from numbers import Integral, Real
from typing import TYPE_CHECKING, Literal, Protocol

import numpy as np
from numpy.typing import ArrayLike, NDArray

from renewcast.delays import Delay

if TYPE_CHECKING:
    from pytensor.tensor import TensorVariable

type _Timing = Literal["symptom_onset", "serial_interval"]


@dataclass(frozen=True, kw_only=True)
class GammaPrior:
    """Describe a gamma prior for a window's reproduction number.

    Parameters
    ----------
    mean : float
        Positive finite mean in secondary infections per primary case
        under constant conditions.
    sd : float
        Positive finite standard deviation in the same units.
    """

    mean: float
    sd: float

    def __post_init__(self) -> None:
        """Validate the original-scale prior moments."""
        for name, value in (("mean", self.mean), ("sd", self.sd)):
            if (
                isinstance(value, (bool, np.timedelta64))
                or not isinstance(value, Real)
                or not 0 < value < inf
            ):
                raise ValueError(f"Supply a finite positive {name} for GammaPrior.")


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
class PiecewiseReproductionNumber:
    """Describe independent constant reproduction numbers over successive periods.

    Parameters
    ----------
    change_days_vec : sequence of int
        Strictly increasing first days of new periods after day 0.
    priors : sequence of LognormalPrior
        One independent prior per period in chronological order, starting
        with the period that includes day 0.
    """

    change_days_vec: Sequence[int]
    priors: Sequence[LognormalPrior]

    def __post_init__(self) -> None:
        """Validate and retain immutable copies of the period definitions."""
        change_days_vec = tuple(self.change_days_vec)
        priors = tuple(self.priors)
        if not change_days_vec or any(
            isinstance(day, bool) or not isinstance(day, Integral) or day <= previous
            for day, previous in zip(
                change_days_vec, (0, *change_days_vec[:-1]), strict=True
            )
        ):
            raise ValueError(
                "Use strictly increasing positive integers in change_days_vec."
            )
        if len(priors) != len(change_days_vec) + 1 or not all(
            isinstance(prior, LognormalPrior) for prior in priors
        ):
            raise ValueError("Supply one LognormalPrior per period in priors.")
        object.__setattr__(self, "change_days_vec", change_days_vec)
        object.__setattr__(self, "priors", priors)


@dataclass(frozen=True, kw_only=True)
class Model:
    """Describe a case-driven Poisson model with complete reporting.

    Parameters
    ----------
    reproduction_number_model : ConstantReproductionNumber, PiecewiseReproductionNumber or callable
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

    reproduction_number_model: (
        ConstantReproductionNumber
        | PiecewiseReproductionNumber
        | _CustomReproductionNumber
    )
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
        if (
            self.reproduction_number_model is ConstantReproductionNumber
            or self.reproduction_number_model is PiecewiseReproductionNumber
        ):
            raise TypeError(
                "Set reproduction_number_model to an instance created with "
                "ConstantReproductionNumber(prior=...) or "
                "PiecewiseReproductionNumber(change_days_vec=..., priors=...)."
            )
        if not (
            isinstance(
                self.reproduction_number_model,
                (ConstantReproductionNumber, PiecewiseReproductionNumber),
            )
            or callable(self.reproduction_number_model)
        ):
            raise TypeError(
                "Supply a ConstantReproductionNumber, PiecewiseReproductionNumber or a callable for "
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
        object.__setattr__(
            self,
            "_timing_delays",
            _resolve_timing_delays(
                timing=self.timing,
                serial_interval=self.serial_interval,
                incubation_period=self.incubation_period,
                onset_to_transmission=self.onset_to_transmission,
            ),
        )


def _resolve_timing_delays(
    *,
    timing: _Timing,
    onset_to_transmission: Delay | None,
    incubation_period: Delay | None,
    serial_interval: Delay | None,
) -> tuple[Delay, Delay]:
    if not isinstance(timing, str) or timing not in (
        "symptom_onset",
        "serial_interval",
    ):
        raise ValueError("Choose timing 'symptom_onset' or 'serial_interval'.")
    if timing == "serial_interval":
        if (
            not isinstance(serial_interval, Delay)
            or serial_interval.first_lag < 1
            or incubation_period is not None
            or onset_to_transmission is not None
        ):
            raise ValueError(
                "For serial_interval timing supply only serial_interval "
                "starting at lag 1 or later."
            )
        return serial_interval, Delay(first_lag=0, pmf_vec=[1])

    if serial_interval is not None:
        raise ValueError("Omit serial_interval for symptom_onset timing.")
    if not isinstance(incubation_period, Delay) or incubation_period.first_lag < 1:
        raise ValueError(
            "For symptom_onset timing supply incubation_period starting at lag 1 or later."
        )
    if (
        not isinstance(onset_to_transmission, Delay)
        or onset_to_transmission.first_lag < 0
    ):
        raise ValueError(
            "For symptom_onset timing supply onset_to_transmission starting at lag 0 or later."
        )
    return onset_to_transmission, incubation_period


def _validate_onset_counts(*, onset_counts_vec: ArrayLike) -> NDArray[np.float64]:
    if np.ma.is_masked(onset_counts_vec):
        raise ValueError("Supply onset_counts_vec without missing days.")
    onset_counts_vec = np.asarray(onset_counts_vec)
    if (
        onset_counts_vec.ndim != 1
        or onset_counts_vec.size == 0
        or onset_counts_vec.dtype.kind not in "iuf"
        or not np.all(
            np.isfinite(onset_counts_vec)
            & (onset_counts_vec >= 0)
            & (onset_counts_vec == np.floor(onset_counts_vec))
        )
    ):
        raise ValueError(
            "Provide onset_counts_vec as a nonempty vector of nonnegative integer counts."
        )
    return onset_counts_vec.astype(np.float64)


class _CustomReproductionNumber(Protocol):
    def __call__(self, *, n_groups: int, n_days: int) -> TensorVariable: ...
