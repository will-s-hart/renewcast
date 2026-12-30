"""Fast windowed reproduction numbers for a fixed serial interval."""

from collections.abc import Iterable

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray
from scipy.special import gammaincinv

from renewcast.delays import Delay, _apply_delay, _require_integer_lag
from renewcast.model import GammaPrior, _validate_onset_counts


def fit_windowed_reproduction_number(
    *,
    onset_counts_vec: ArrayLike,
    serial_interval: Delay,
    windows: Iterable[tuple[int, int]],
    prior: GammaPrior,
) -> xr.Dataset:
    """Estimate a constant reproduction number separately in each window.

    Assume complete reporting, Poisson transmission and no imports within
    a window. Condition on all earlier onsets and the fixed serial interval.
    Overlapping windows reuse observations and give no joint posterior.

    Parameters
    ----------
    onset_counts_vec : array-like
        Nonnegative integer counts for one group on consecutive days
        from day 0. Supply an xarray DataArray with integer day coordinates
        or a one-dimensional vector interpreted by position.
    serial_interval : Delay
        Days from parent to child onset, starting at lag 1 or later.
    windows : iterable of pairs of int
        Inclusive (start_day, end_day) pairs from day 1 through the last
        observation. Day 0 supplies possible parents only.
    prior : GammaPrior
        Prior for R in secondary infections per primary case under constant
        conditions. Each window starts with this same prior.

    Returns
    -------
    xarray.Dataset
        Posterior mean, sd, percentile_2_5 and percentile_97_5 in the
        units of R, plus window_onset_count and window_infectiousness
        (expected onsets at R = 1). Dimensions are (group, window) with
        one group and start_day and end_day coordinates in input order.
    """
    if not isinstance(prior, GammaPrior):
        raise TypeError("Supply a GammaPrior for prior.")
    if not isinstance(serial_interval, Delay) or serial_interval.first_lag < 1:
        raise ValueError("Supply a serial_interval starting at lag 1 or later.")
    if isinstance(onset_counts_vec, xr.DataArray) and (
        onset_counts_vec.dims != ("day",)
        or "day" not in onset_counts_vec.indexes
        or onset_counts_vec.day.dtype.kind not in "iu"
        or not np.array_equal(onset_counts_vec.day, np.arange(onset_counts_vec.size))
    ):
        raise ValueError(
            "Use the day dimension with consecutive integer coordinates "
            "from 0 for onset_counts_vec."
        )
    counts_vec = _validate_onset_counts(onset_counts_vec=onset_counts_vec)
    n_days = counts_vec.size
    if n_days < 2:
        raise ValueError("Supply at least two days in onset_counts_vec.")
    start_day_vec, end_day_vec = _window_days(windows=windows, last_data_day=n_days - 1)

    infectiousness_vec = _apply_delay(
        values_vec=counts_vec,
        delay=serial_interval,
        n_input_days=n_days,
        n_output_days=n_days,
    )
    requested_vec = np.zeros(n_days, dtype=bool)
    slices = []
    for start_day, end_day in zip(start_day_vec, end_day_vec, strict=True):
        window = slice(start_day, end_day + 1)
        requested_vec[window] = True
        slices.append(window)
    impossible_vec = np.flatnonzero(
        requested_vec & (counts_vec > 0) & (infectiousness_vec == 0)
    )
    if impossible_vec.size:
        raise ValueError(
            f"Positive onset count with zero infectiousness on day {impossible_vec[0]}. "
            "Check onset_counts_vec, serial_interval and the requested windows."
        )

    # Subtracting cumulative sums can lose small positive window totals.
    window_onset_count_vec = np.array([counts_vec[window].sum() for window in slices])
    window_infectiousness_vec = np.array(
        [infectiousness_vec[window].sum() for window in slices]
    )
    return _window_estimates(
        start_day_vec=start_day_vec,
        end_day_vec=end_day_vec,
        prior=prior,
        window_onset_count_vec=window_onset_count_vec,
        window_infectiousness_vec=window_infectiousness_vec,
    )


def _window_days(
    *, windows: Iterable[tuple[int, int]], last_data_day: int
) -> tuple[NDArray[np.int64], NDArray[np.int64]]:
    message = (
        "Supply windows as one or more integer pairs with "
        f"1 <= start_day <= end_day <= {last_data_day}."
    )
    try:
        pairs = [
            (
                _require_integer_lag(lag=start_day, name="start_day"),
                _require_integer_lag(lag=end_day, name="end_day"),
            )
            for start_day, end_day in windows
        ]
    except (ValueError, TypeError) as error:
        raise ValueError(message) from error
    if not pairs or any(not 1 <= start <= end <= last_data_day for start, end in pairs):
        raise ValueError(message)
    start_day_vec, end_day_vec = np.array(pairs, dtype=np.int64).T
    return start_day_vec, end_day_vec


def _window_estimates(
    *,
    start_day_vec: NDArray[np.int64],
    end_day_vec: NDArray[np.int64],
    prior: GammaPrior,
    window_onset_count_vec: NDArray[np.float64],
    window_infectiousness_vec: NDArray[np.float64],
) -> xr.Dataset:
    # Gamma update in docs/specs/windowed-reproduction-number.md. Divide
    # first so we need not square a potentially large or small sd.
    ratio = float(prior.mean) / float(prior.sd)
    with np.errstate(over="ignore", divide="ignore", invalid="ignore"):
        shape_vec = ratio * ratio + window_onset_count_vec
        rate_vec = ratio / float(prior.sd) + window_infectiousness_vec
        mean_vec = shape_vec / rate_vec
        sd_vec = np.sqrt(shape_vec) / rate_vec
        percentile_2_5_vec = gammaincinv(shape_vec, 0.025) / rate_vec
        percentile_97_5_vec = gammaincinv(shape_vec, 0.975) / rate_vec
    if not np.all(
        np.isfinite(mean_vec)
        & (mean_vec > 0)
        & np.isfinite(sd_vec)
        & (sd_vec > 0)
        & np.isfinite(percentile_2_5_vec)
        & np.isfinite(percentile_97_5_vec)
        # A continuous gamma assigns zero probability to a single point.
        & (percentile_2_5_vec < percentile_97_5_vec)
    ):
        raise ValueError(
            "Choose prior mean and sd giving representable gamma summaries."
        )

    # Avoid rounding the original moments when the likelihood is one.
    unchanged_vec = window_infectiousness_vec == 0
    mean_vec[unchanged_vec] = prior.mean
    sd_vec[unchanged_vec] = prior.sd
    return xr.Dataset(
        coords={
            "start_day": ("window", start_day_vec),
            "end_day": ("window", end_day_vec),
        },
        data_vars={
            "window_onset_count": ("window", window_onset_count_vec),
            "window_infectiousness": ("window", window_infectiousness_vec),
            "mean": ("window", mean_vec),
            "sd": ("window", sd_vec),
            "percentile_2_5": ("window", percentile_2_5_vec),
            "percentile_97_5": ("window", percentile_97_5_vec),
        },
    ).expand_dims(group=[0])
