"""Conditional Poisson likelihood for a single series of observed onsets."""

from __future__ import annotations

from typing import TYPE_CHECKING, Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import gammaln, xlogy

from renewcast.delays import Delay, _apply_delay

if TYPE_CHECKING:
    from pytensor.tensor import TensorVariable

_Timing = Literal["symptom_onset", "serial_interval"]


def compute_poisson_log_likelihood(
    *,
    onset_counts_vec: ArrayLike,
    reproduction_number_vec: ArrayLike,
    timing: _Timing,
    onset_to_transmission: Delay | None = None,
    incubation_period: Delay | None = None,
    serial_interval: Delay | None = None,
) -> float:
    """Evaluate the Poisson onset log likelihood conditional on day-0 onsets.

    Assume one group, complete reporting, and no earlier infections or later
    imports. All vectors index consecutive days starting at day 0 and
    must have a value for every day. Masked days raise ValueError.

    Parameters
    ----------
    onset_counts_vec : array-like
        One-dimensional vector of observed nonnegative integer onset counts,
        including trailing zeros.
    reproduction_number_vec : array-like
        One-dimensional finite, nonnegative R path with one value per day.
        Each value multiplies infectiousness on the day of infection.
    timing : {"symptom_onset", "serial_interval"}
        Whether to separate infection and onset.
    onset_to_transmission : Delay, optional
        For symptom-onset timing, onset to transmission in days from lag 0
        or later.
    incubation_period : Delay, optional
        For symptom-onset timing, infection to onset in days from lag 1 or
        later.
    serial_interval : Delay, optional
        For serial-interval timing, parent onset to child onset in days from
        lag 1 or later.

    Returns
    -------
    float
        Sum of conditional log probabilities on days 1 onward. A positive
        onset count at zero expected onsets gives negative infinity.
    """
    onset_counts_vec = _validate_onset_counts(onset_counts_vec=onset_counts_vec)
    if np.ma.is_masked(reproduction_number_vec):
        raise ValueError("Supply reproduction_number_vec without missing days.")
    reproduction_number_vec = np.asarray(reproduction_number_vec)
    if (
        reproduction_number_vec.shape != onset_counts_vec.shape
        or reproduction_number_vec.dtype.kind not in "iuf"
        or not np.all(
            np.isfinite(reproduction_number_vec) & (reproduction_number_vec >= 0)
        )
    ):
        raise ValueError(
            "Provide reproduction_number_vec with one finite, nonnegative "
            "number for each onset day."
        )

    onset_to_transmission, incubation_period = _timing_delays(
        timing=timing,
        onset_to_transmission=onset_to_transmission,
        incubation_period=incubation_period,
        serial_interval=serial_interval,
    )
    n_days = onset_counts_vec.size
    infectiousness_vec = _apply_delay(
        values_vec=onset_counts_vec,
        delay=onset_to_transmission,
        n_input_days=n_days,
        n_output_days=n_days,
    )
    expected_infections_vec = (
        reproduction_number_vec.astype(np.float64) * infectiousness_vec
    )
    expected_onsets_vec = _apply_delay(
        values_vec=expected_infections_vec,
        delay=incubation_period,
        n_input_days=n_days,
        n_output_days=n_days,
    )[1:]
    onset_counts_vec = onset_counts_vec[1:]
    return float(
        np.sum(
            xlogy(onset_counts_vec, expected_onsets_vec)
            - expected_onsets_vec
            - gammaln(onset_counts_vec + 1)
        )
    )


def build_poisson_log_likelihood(
    *,
    onset_counts_vec: ArrayLike,
    reproduction_number_vec: TensorVariable,
    timing: _Timing,
    onset_to_transmission: Delay | None = None,
    incubation_period: Delay | None = None,
    serial_interval: Delay | None = None,
) -> TensorVariable:
    """Build the scalar Poisson onset log likelihood for a PyMC potential.

    The expression conditions on day-0 onsets for one group. It assumes
    complete reporting, no earlier infections, and no later imports.
    Masked onset counts raise ValueError.

    Parameters
    ----------
    onset_counts_vec : array-like
        One-dimensional vector of observed nonnegative integer onset counts
        for consecutive days starting at day 0, including trailing zeros.
    reproduction_number_vec : TensorVariable
        A vector with one finite, nonnegative R value per onset day, supplied
        by the R model. R applies on the day of infection.
    timing : {"symptom_onset", "serial_interval"}
        Whether to separate infection and onset.
    onset_to_transmission : Delay, optional
        For symptom-onset timing, onset to transmission in days from lag 0
        or later.
    incubation_period : Delay, optional
        For symptom-onset timing, infection to onset in days from lag 1 or
        later.
    serial_interval : Delay, optional
        For serial-interval timing, parent onset to child onset in days from
        lag 1 or later.

    Returns
    -------
    TensorVariable
        Scalar sum of conditional log probabilities on days 1 onward. A
        positive onset count at zero expected onsets gives negative infinity.
    """
    import pytensor.tensor as pt

    onset_counts_vec = _validate_onset_counts(onset_counts_vec=onset_counts_vec)
    if reproduction_number_vec.ndim != 1:
        raise ValueError("Provide reproduction_number_vec as a vector of daily values.")

    onset_to_transmission, incubation_period = _timing_delays(
        timing=timing,
        onset_to_transmission=onset_to_transmission,
        incubation_period=incubation_period,
        serial_interval=serial_interval,
    )
    n_days = onset_counts_vec.size
    infectiousness_vec = _apply_delay(
        values_vec=onset_counts_vec,
        delay=onset_to_transmission,
        n_input_days=n_days,
        n_output_days=n_days,
    )
    reproduction_number_vec = pt.specify_shape(reproduction_number_vec, (n_days,))
    expected_infections_vec = reproduction_number_vec * infectiousness_vec
    expected_onsets_vec = _apply_delay(
        values_vec=expected_infections_vec,
        delay=incubation_period,
        n_input_days=n_days,
        n_output_days=n_days,
    )[1:]
    onset_counts_vec = onset_counts_vec[1:]

    # Substitute one before taking the log on zero-count days. This also
    # keeps the derivative of the log term finite at structural zeros.
    log_mean_vec = pt.log(pt.where(onset_counts_vec > 0, expected_onsets_vec, 1.0))
    return pt.sum(
        onset_counts_vec * log_mean_vec
        - expected_onsets_vec
        - gammaln(onset_counts_vec + 1)
    )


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


def _timing_delays(
    *,
    timing: _Timing,
    onset_to_transmission: Delay | None,
    incubation_period: Delay | None,
    serial_interval: Delay | None,
) -> tuple[Delay, Delay]:
    if timing == "serial_interval":
        if (
            not isinstance(serial_interval, Delay)
            or serial_interval.first_lag < 1
            or onset_to_transmission is not None
            or incubation_period is not None
        ):
            raise ValueError(
                "For serial_interval timing supply only serial_interval starting at lag 1 or later."
            )
        return serial_interval, Delay(first_lag=0, pmf_vec=[1])

    if timing != "symptom_onset":
        raise ValueError("Use timing='symptom_onset' or timing='serial_interval'.")
    if (
        not isinstance(onset_to_transmission, Delay)
        or onset_to_transmission.first_lag < 0
        or not isinstance(incubation_period, Delay)
        or incubation_period.first_lag < 1
        or serial_interval is not None
    ):
        raise ValueError(
            "For symptom_onset timing supply onset_to_transmission starting at lag 0 "
            "or later and incubation_period starting at lag 1 or later."
        )
    return onset_to_transmission, incubation_period
