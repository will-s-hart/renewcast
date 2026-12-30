"""Conditional Poisson likelihood for a single series of observed onsets."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.special import gammaln, xlogy

from renewcast.delays import Delay, _apply_delay
from renewcast.model import Model, _resolve_timing_delays, _Timing

if TYPE_CHECKING:
    from pytensor.tensor import TensorVariable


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

    onset_to_transmission, incubation_period = _resolve_timing_delays(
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

    onset_to_transmission, incubation_period = _resolve_timing_delays(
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
    )
    return _build_onset_log_likelihood(
        onset_counts_vec=pt.as_tensor_variable(onset_counts_vec),
        expected_onsets_vec=expected_onsets_vec,
    )


def _build_onset_log_likelihood(
    *, onset_counts_vec: TensorVariable, expected_onsets_vec: TensorVariable
) -> TensorVariable:
    import pytensor.tensor as pt

    onset_counts_vec = onset_counts_vec[1:]
    expected_onsets_vec = expected_onsets_vec[1:]
    # Substitute one before taking the log on zero-count days. This also
    # keeps the derivative of the log term finite at structural zeros.
    log_mean_vec = pt.log(pt.where(onset_counts_vec > 0, expected_onsets_vec, 1.0))
    return pt.sum(
        onset_counts_vec * log_mean_vec
        - expected_onsets_vec
        - pt.gammaln(onset_counts_vec + 1)
    )


def _onset_weights(
    *, model: Model, onset_counts_vec: NDArray[np.float64], period_vec: NDArray[np.intp]
) -> NDArray[np.float64]:
    # Rows are onset days, columns are infection-day periods. Group the
    # terms in the Poisson mean by the R that multiplies them (specs/poisson.md).
    onset_to_transmission, incubation_period = model._timing_delays
    n_days = onset_counts_vec.size
    infectiousness_vec = _apply_delay(
        values_vec=onset_counts_vec,
        delay=onset_to_transmission,
        n_input_days=n_days,
        n_output_days=n_days,
    )
    weights_mat = np.empty((n_days, period_vec[-1] + 1))
    for period in range(weights_mat.shape[1]):
        weights_mat[:, period] = _apply_delay(
            values_vec=np.where(period_vec == period, infectiousness_vec, 0.0),
            delay=incubation_period,
            n_input_days=n_days,
            n_output_days=n_days,
        )
    return weights_mat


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


def _check_onset_support(
    *,
    model: Model,
    onset_counts_vec: NDArray[np.float64],
    possible_transmission_vec: NDArray[np.bool_],
) -> None:
    # Propagate possible sources through both delays using Boolean convolution.
    # Multiplying small positive probabilities could underflow to a false zero.
    onset_to_transmission, incubation_period = model._timing_delays
    possible_infections_vec = (
        _delay_support(possible_vec=onset_counts_vec > 0, delay=onset_to_transmission)
        & possible_transmission_vec
    )
    possible_onsets_vec = _delay_support(
        possible_vec=possible_infections_vec, delay=incubation_period
    )
    impossible_vec = np.flatnonzero(
        (onset_counts_vec[1:] > 0) & ~possible_onsets_vec[1:]
    )
    if impossible_vec.size:
        raise ValueError(
            f"No possible source for onsets on day {impossible_vec[0] + 1}. "
            "Check onset_counts_vec, the delays and the reproduction number model."
        )


def _delay_support(
    *, possible_vec: NDArray[np.bool_], delay: Delay
) -> NDArray[np.bool_]:
    shifted_vec = np.zeros_like(possible_vec)
    if delay.first_lag < possible_vec.size:
        target_vec = shifted_vec[delay.first_lag :]
        target_vec[:] = np.convolve(possible_vec, delay.pmf_vec > 0)[: target_vec.size]
    return shifted_vec
