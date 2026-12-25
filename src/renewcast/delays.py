"""Daily delay probabilities and their lag offsets."""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import TYPE_CHECKING, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray

if TYPE_CHECKING:
    from pytensor.tensor import TensorVariable


@dataclass(frozen=True, init=False, eq=False)
class Delay:
    """A distribution of daily delays with an explicit start.

    Parameters
    ----------
    first_lag : int
        Lag in days for the first probability. Models set their own minimum.
    pmf_vec : array-like
        Nonempty one-dimensional vector of finite, nonnegative daily
        probabilities. Entry i is the probability at lag first_lag + i.
        The total must be within 1e-12 of one for float64 summation, or
        within half the input dtype's epsilon if that is larger.
        The probabilities are normalized and stored as a read-only float64
        array. Lags outside the vector have zero probability.
    """

    first_lag: int
    _pmf_bytes: bytes = field(repr=False)

    def __init__(self, *, first_lag: int | np.integer, pmf_vec: ArrayLike) -> None:
        first_lag = _require_integer_lag(lag=first_lag, name="first_lag")
        try:
            input_vec = np.asarray(pmf_vec)
        except (TypeError, ValueError) as error:
            raise ValueError(
                "Provide pmf_vec as a vector of daily probabilities."
            ) from error
        if input_vec.ndim != 1 or input_vec.size == 0:
            raise ValueError("Provide pmf_vec as a nonempty one-dimensional vector.")
        if input_vec.dtype.kind not in "biuf":
            raise ValueError("Provide pmf_vec as real daily probabilities.")

        if not np.all(np.isfinite(input_vec) & (input_vec >= 0)):
            raise ValueError("Use only finite, nonnegative probabilities in pmf_vec.")

        # Oversized inputs can overflow during conversion or summation.
        with np.errstate(over="ignore"):
            probabilities_vec = input_vec.astype(np.float64, copy=False)
            total_mass = float(probabilities_vec.sum())

        # Allow float64 summation error and rounding in lower-precision inputs.
        tolerance = 1e-12
        if np.issubdtype(input_vec.dtype, np.floating):
            tolerance = max(tolerance, float(np.finfo(input_vec.dtype).eps) / 2)
        if abs(total_mass - 1.0) > tolerance:
            raise ValueError(
                "Provide daily probabilities in pmf_vec that sum to one "
                f"(got {total_mass}, absolute tolerance {tolerance}). "
                "For weights with a positive finite total, convert to float64 "
                "and divide by the sum before passing pmf_vec."
            )

        normalized_vec = probabilities_vec / total_mass
        object.__setattr__(self, "first_lag", first_lag)
        object.__setattr__(self, "_pmf_bytes", normalized_vec.tobytes())

    @property
    def pmf_vec(self) -> NDArray[np.float64]:
        """Read-only vector of daily probabilities starting at first_lag."""
        return np.frombuffer(self._pmf_bytes, dtype=np.float64)

    def compute_probability(self, *, lag: int | np.integer) -> float:
        """Return the probability of a delay of exactly the given number of days.

        Parameters
        ----------
        lag : int
            Delay in days. Lags outside the stored vector have zero probability.

        Returns
        -------
        float
            Probability mass at the requested lag.
        """
        lag = _require_integer_lag(lag=lag, name="lag")
        index = lag - self.first_lag
        pmf_vec = self.pmf_vec
        if 0 <= index < pmf_vec.size:
            return float(pmf_vec[index])
        return 0.0

    def truncate(self, *, last_lag: int | np.integer) -> tuple[Delay, float]:
        """Keep lags up to and including the given last lag.

        Parameters
        ----------
        last_lag : int
            Last lag to keep, in days. The retained lags must have positive
            total probability.

        Returns
        -------
        Delay
            Distribution conditional on the delay being at most last_lag,
            with the original first lag.
        float
            Probability mass at lags greater than last_lag in the original
            distribution.
        """
        last_lag = _require_integer_lag(lag=last_lag, name="last_lag")
        n_lags = max(0, last_lag - self.first_lag + 1)
        pmf_vec = self.pmf_vec
        if n_lags >= pmf_vec.size:
            return self, 0.0

        retained_pmf_vec = pmf_vec[:n_lags]
        retained_mass = float(retained_pmf_vec.sum())
        if retained_mass == 0.0:
            raise ValueError(
                "Choose a last_lag that retains some positive probability."
            )

        removed_mass = float(pmf_vec[n_lags:].sum())
        truncated = Delay(
            first_lag=self.first_lag, pmf_vec=retained_pmf_vec / retained_mass
        )
        return truncated, removed_mass


@overload
def _apply_delay(
    *,
    values_vec: NDArray[np.float64],
    delay: Delay,
    n_input_days: int,
    n_output_days: int,
) -> NDArray[np.float64]: ...


@overload
def _apply_delay(
    *, values_vec: TensorVariable, delay: Delay, n_input_days: int, n_output_days: int
) -> TensorVariable: ...


def _apply_delay(
    *,
    values_vec: NDArray[np.float64] | TensorVariable,
    delay: Delay,
    n_input_days: int,
    n_output_days: int,
) -> NDArray[np.float64] | TensorVariable:
    # Both series start at day 0. Restrict to lags connecting the input
    # and output windows. Keep their original weights.
    pmf_vec = delay.pmf_vec
    first_lag = min(n_output_days, max(delay.first_lag, 1 - n_input_days))
    last_lag = max(
        first_lag - 1, min(n_output_days - 1, delay.first_lag + pmf_vec.size - 1)
    )
    lag_vec = np.arange(first_lag, last_lag + 1)
    weights_vec = pmf_vec[first_lag - delay.first_lag : last_lag + 1 - delay.first_lag]

    # Rows are output days and columns are lags. Use an appended zero
    # for any source day outside the input window.
    source_days_mat = np.arange(n_output_days)[:, None] - lag_vec
    source_days_mat = np.where(
        (source_days_mat >= 0) & (source_days_mat < n_input_days),
        source_days_mat,
        n_input_days,
    )
    if isinstance(values_vec, np.ndarray):
        padded_vec = np.concatenate((values_vec, [0.0]))
        return padded_vec[source_days_mat] @ weights_vec

    import pytensor.tensor as pt

    padded_vec = pt.concatenate((values_vec, [0.0]))
    return padded_vec[source_days_mat] @ weights_vec


def _require_integer_lag(*, lag: int | np.integer, name: str) -> int:
    if isinstance(lag, bool) or not isinstance(lag, (int, np.integer)):
        raise TypeError(f"Provide {name} as an integer number of days.")
    return int(lag)
