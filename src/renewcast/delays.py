"""Daily delay probabilities and their lag offsets."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import partial
from numbers import Real
from typing import TYPE_CHECKING, overload

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import quad
from scipy.special import gammainc, gammaincc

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

    @classmethod
    def from_shifted_gamma(
        cls,
        *,
        first_lag: int | np.integer,
        mean: float,
        sd: float,
        last_lag: int | np.integer,
    ) -> tuple[Delay, float]:
        """Discretize a shifted gamma duration into calendar days.

        The first event occurs uniformly within its day, independently of
        the duration. The lag counts calendar days between the two events.

        Parameters
        ----------
        first_lag : int
            Nonnegative shift in days, also the first possible lag.
        mean : float
            Finite mean duration in days, including and exceeding the shift.
        sd : float
            Positive finite standard deviation of the duration in days.
        last_lag : int
            Last lag to keep, inclusive, at least first_lag.

        Returns
        -------
        Delay
            Distribution conditional on a lag of at most last_lag days,
            with one probability per day from first_lag through last_lag.
        float
            Unconditional probability that the lag exceeds last_lag.
        """
        # NumPy treats durations as integers, even for nanosecond units.
        if isinstance(first_lag, np.timedelta64) or isinstance(
            last_lag, np.timedelta64
        ):
            raise TypeError("Provide first_lag and last_lag as integer counts of days.")
        first_lag = _require_integer_lag(lag=first_lag, name="first_lag")
        last_lag = _require_integer_lag(lag=last_lag, name="last_lag")
        if first_lag < 0:
            raise ValueError("Use a nonnegative first_lag.")
        if last_lag < first_lag:
            raise ValueError("Choose last_lag at least as large as first_lag.")
        mean = _finite_duration(value=mean, name="mean")
        sd = _finite_duration(value=sd, name="sd")
        if mean <= first_lag:
            raise ValueError("Use a mean greater than first_lag.")
        if sd <= 0:
            raise ValueError("Use a positive sd.")

        unshifted_mean = mean - first_lag
        # Form ratios first so squaring a large or small sd cannot overflow
        # or underflow when the final parameters are representable.
        ratio = unshifted_mean / sd
        shape = ratio * ratio
        scale = sd / ratio if ratio else math.inf
        # The first moment also needs shape + 1, which must be distinct
        # from shape and exactly one step higher for large integers.
        if not (0 < shape < 2**53 and 0 < scale < math.inf):
            raise ValueError(
                "Choose mean and sd giving representable gamma parameters."
            )

        raw_vec, removed_mass = _gamma_masses(
            n_lags=last_lag - first_lag + 1,
            unshifted_mean=unshifted_mean,
            sd=sd,
            shape=shape,
            scale=scale,
        )
        retained_mass = float(raw_vec.sum())
        # Use the same total tolerance as the daily constructor. A subnormal
        # retained total can lose most of its precision before normalization.
        if (
            not np.all(np.isfinite(raw_vec) & (raw_vec >= 0))
            or retained_mass < np.finfo(float).tiny
            or not 0 <= removed_mass <= 1
            or abs(retained_mass + removed_mass - 1) > 1e-12
        ):
            raise ValueError(
                "Choose mean, sd and last_lag that retain a reliably "
                "representable positive probability."
            )
        return cls(first_lag=first_lag, pmf_vec=raw_vec / retained_mass), removed_mass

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
    if isinstance(lag, (bool, np.timedelta64)) or not isinstance(
        lag, (int, np.integer)
    ):
        raise TypeError(f"Provide {name} as an integer number of days.")
    return int(lag)


def _finite_duration(*, value: float, name: str) -> float:
    if isinstance(value, (bool, np.timedelta64)) or not isinstance(value, Real):
        raise TypeError(f"Provide {name} as a real number of days.")
    try:
        duration = float(value)
    except OverflowError as error:
        raise ValueError(f"Provide a finite {name} in days.") from error
    if not math.isfinite(duration):
        raise ValueError(f"Provide a finite {name} in days.")
    return duration


def _gamma_masses(
    *, n_lags: int, unshifted_mean: float, sd: float, shape: float, scale: float
) -> tuple[NDArray[np.float64], float]:
    # At large shapes even positive lower-tail CDFs can be inaccurate.
    # At 100 standard deviations from zero we can safely integrate over
    # a bounded range around the mean, far from the support boundary.
    if shape >= 10_000:
        return _narrow_gamma_masses(n_lags=n_lags, unshifted_mean=unshifted_mean, sd=sd)

    # Split each interval [j, j+1) between lags j and j+1 using the
    # triangular weights in docs/specs/continuous-delays.md. Multiplying
    # the density by x raises the shape by one and scales it by the mean.
    edge_vec = np.arange(n_lags + 1, dtype=np.float64)
    with np.errstate(over="ignore"):
        scaled_vec = edge_vec / scale
    interval_vec = _gamma_intervals(shape=shape, scaled_vec=scaled_vec)
    moment_vec = unshifted_mean * _gamma_intervals(
        shape=shape + 1, scaled_vec=scaled_vec
    )
    same_day_vec = edge_vec[1:] * interval_vec - moment_vec
    next_day_vec = moment_vec - edge_vec[:-1] * interval_vec

    # The two gamma functions can underflow at different points. Integrate
    # the nonnegative weights directly if subtraction loses the sign or
    # the interval probability has fallen below normal float64 precision.
    unreliable_vec = (
        (same_day_vec < 0)
        | (next_day_vec < 0)
        | ((interval_vec > 0) & (interval_vec < np.finfo(float).tiny))
    )
    survival = float(gammaincc(shape, scaled_vec[-1]))
    for index in np.flatnonzero(unreliable_vec):
        same_day_vec[index], next_day_vec[index] = _integrate_gamma_interval(
            start=int(index), shape=shape, scale=scale
        )
    if unreliable_vec[-1] and survival == 0:
        from scipy.stats import gamma

        # The survival function itself may have underflowed early. Allow
        # a few dozen units of rounding in the smallest float64 values.
        survival, _ = quad(
            lambda x: gamma.pdf(x, shape, scale=scale),
            n_lags,
            math.inf,
            epsabs=32 * math.ulp(0.0),
            epsrel=1e-10,
        )

    # The last interval can spill past the cutoff. Add the survival
    # probability directly, even when the retained total rounds to one.
    removed_mass = float(next_day_vec[-1] + survival)
    same_day_vec[1:] += next_day_vec[:-1]
    return same_day_vec, removed_mass


def _narrow_gamma_masses(
    *, n_lags: int, unshifted_mean: float, sd: float
) -> tuple[NDArray[np.float64], float]:
    # Integrate in standard deviations from the mean so even a peak much
    # narrower than one day is resolved. For shape >= 10,000 the density
    # at -40 and +50 is below float64 range and decreases beyond them.
    ratio = unshifted_mean / sd
    lower, upper = -40.0, 50.0

    def density(z: float) -> float:
        # Gamma density relative to its value at the mean. Here z is
        # the standardized duration and u its fractional deviation.
        # For small u expand log(1 + u) - u to avoid cancellation.
        # The omitted terms inside the parentheses are below 2e-16.
        u = z / ratio
        if abs(u) < 0.001:
            exponent = z * z * (-0.5 + u * (1 / 3 + u * (-0.25 + u * (1 / 5 - u / 6))))
        else:
            exponent = ratio * ratio * (math.log1p(u) - u)
        return math.exp(exponent) / (1 + u)

    # A fixed absolute tolerance could swamp a small retained probability.
    integrate = partial(quad, epsabs=32 * math.ulp(0.0), epsrel=1e-11)
    total, _ = integrate(density, lower, upper)
    edge_vec = np.arange(n_lags + 1, dtype=np.float64) - unshifted_mean
    with np.errstate(over="ignore"):
        bounds_vec = np.clip(edge_vec / sd, lower, upper)

    # Include an extra lag for the spill from the final interval.
    masses_vec = np.zeros(n_lags + 1)
    for index in np.flatnonzero(np.diff(bounds_vec) > 0):
        start, stop = edge_vec[index : index + 2]
        left, right = bounds_vec[index : index + 2]
        same_day, _ = integrate(
            lambda z, stop=stop: (stop - sd * z) * density(z), left, right
        )
        next_day, _ = integrate(
            lambda z, start=start: (sd * z - start) * density(z), left, right
        )
        masses_vec[index] += same_day
        masses_vec[index + 1] = next_day

    masses_vec /= total
    retained = float(masses_vec[:-1].sum())
    if retained < 0.5:
        return masses_vec[:-1], 1 - retained
    survival, _ = integrate(density, bounds_vec[-1], upper)
    return masses_vec[:-1], float(masses_vec[-1] + survival / total)


def _gamma_intervals(
    *, shape: float, scaled_vec: NDArray[np.float64]
) -> NDArray[np.float64]:
    # Difference survival probabilities once the CDF approaches one.
    cdf_vec = gammainc(shape, scaled_vec)
    survival_vec = gammaincc(shape, scaled_vec)
    return np.where(cdf_vec[:-1] < 0.5, np.diff(cdf_vec), -np.diff(survival_vec))


def _integrate_gamma_interval(
    *, start: int, shape: float, scale: float
) -> tuple[float, float]:
    from scipy.stats import gamma

    stop = start + 1
    same_day, _ = quad(
        lambda x: (stop - x) * gamma.pdf(x, shape, scale=scale), start, stop
    )
    next_day, _ = quad(
        lambda x: (x - start) * gamma.pdf(x, shape, scale=scale), start, stop
    )
    return same_day, next_day
