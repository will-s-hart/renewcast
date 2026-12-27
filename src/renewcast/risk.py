"""Poisson probabilities of further onsets and transmission."""

from typing import Literal, Protocol

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray

from renewcast.delays import Delay, _apply_delay
from renewcast.results import (
    _restore_result,
    _stack_future_reproduction_number,
    _stack_reproduction_number,
)
from renewcast.simulation import _timing_delays

type _Future = float | np.floating | np.integer | xr.DataArray


class _Model(Protocol):
    @property
    def timing(self) -> Literal["symptom_onset", "serial_interval"]: ...

    @property
    def onset_to_transmission(self) -> Delay | None: ...

    @property
    def incubation_period(self) -> Delay | None: ...

    @property
    def serial_interval(self) -> Delay | None: ...


class _Fit(Protocol):
    @property
    def model(self) -> _Model: ...

    @property
    def onset_counts_vec(self) -> ArrayLike: ...

    @property
    def posterior(self) -> xr.Dataset: ...


def compute_additional_case_risk(
    *, fit: _Fit, future_reproduction_number: _Future | None = None
) -> xr.DataArray:
    """Compute the probability of at least one onset strictly after day T.

    Condition on all observed onsets through T (including trailing zeros),
    the delays and each draw's past and future R. Count people infected by T
    who are still incubating, as well as new infections. Assume complete
    reporting, Poisson transmission and no further imports.

    Parameters
    ----------
    fit : fit result
        Model, daily onset_counts_vec from day 0 through T for one group
        and posterior reproduction_number with axes (chain, draw, group, day).
    future_reproduction_number : scalar or xarray.DataArray
        Required nonnegative, finite R on future infection days. Supply a
        scalar or a value per (chain, draw, group), optionally with a final
        day axis from T+1 through at least T plus the last transmission lag.

    Returns
    -------
    xarray.DataArray
        Probabilities by (chain, draw, group) with scalar last_data_day T.
        Average over chain and draw for posterior risk.
    """
    return _compute_risk(
        fit=fit, future_reproduction_number=future_reproduction_number, event="onset"
    )


def compute_additional_transmission_risk(
    *, fit: _Fit, future_reproduction_number: _Future | None = None
) -> xr.DataArray:
    """Compute the probability of at least one infection strictly after day T.

    Condition on all observed onsets through T (including trailing zeros),
    the delays and each draw's past and future R. Integrate over unobserved
    infections still incubating at T. Assume complete reporting, Poisson
    transmission and no further imports.

    Parameters
    ----------
    fit : fit result
        Model, daily onset_counts_vec from day 0 through T for one group
        and posterior reproduction_number with axes (chain, draw, group, day).
    future_reproduction_number : scalar or xarray.DataArray
        Required nonnegative, finite R on future infection days. Supply a
        scalar or a value per (chain, draw, group), optionally with a final
        day axis from T+1 through at least T plus the last incubation and
        transmission lags combined. Serial intervals use zero incubation.

    Returns
    -------
    xarray.DataArray
        Probabilities by (chain, draw, group) with scalar last_data_day T.
        Average over chain and draw for posterior risk.
    """
    return _compute_risk(
        fit=fit,
        future_reproduction_number=future_reproduction_number,
        event="infection",
    )


def _compute_risk(
    *,
    fit: _Fit,
    future_reproduction_number: _Future | None,
    event: Literal["onset", "infection"],
) -> xr.DataArray:
    if future_reproduction_number is None:
        raise ValueError(
            "Supply future_reproduction_number to continue the fitted model, "
            "hold the last R with fit.posterior['reproduction_number'].isel(day=-1, drop=True), "
            "or select an earlier day to return to that value."
        )
    onset_to_transmission, incubation_period = _timing_delays(
        timing=fit.model.timing,
        onset_to_transmission=fit.model.onset_to_transmission,
        incubation_period=fit.model.incubation_period,
        serial_interval=fit.model.serial_interval,
    )
    posterior_da = fit.posterior["reproduction_number"]
    if posterior_da.dtype.kind not in "iuf":
        raise ValueError("Provide real fitted reproduction_number values.")
    reproduction_number_by_group_samples = _stack_reproduction_number(
        posterior_da=posterior_da
    )
    n_draws, n_groups, n_days = reproduction_number_by_group_samples.shape
    onset_counts_vec = _validate_history(
        observations=fit.onset_counts_vec,
        reproduction_number_by_group_samples=reproduction_number_by_group_samples,
    )
    last_transmission_lag = (
        onset_to_transmission.first_lag + onset_to_transmission.pmf_vec.size - 1
    )
    last_incubation_lag = (
        incubation_period.first_lag + incubation_period.pmf_vec.size - 1
    )
    n_future_days = last_transmission_lag
    if event == "infection":
        n_future_days += last_incubation_lag
    future_by_group_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=future_reproduction_number,
        last_required_day=n_days - 1 + n_future_days,
    )
    if future_by_group_samples.ndim == 2:
        future_by_group_samples = np.broadcast_to(
            future_by_group_samples[..., None], (n_draws, n_groups, n_future_days)
        )

    # Only observed parents contribute to the direct infections after T.
    infectiousness_vec = _apply_delay(
        values_vec=onset_counts_vec,
        delay=onset_to_transmission,
        n_input_days=n_days,
        n_output_days=n_days + last_transmission_lag,
    )
    risk_by_group_samples = np.empty((n_draws, n_groups))
    for draw in range(n_draws):
        future_vec = future_by_group_samples[draw, 0, :n_future_days]
        expected_remaining_infections = (
            future_vec[:last_transmission_lag] @ infectiousness_vec[n_days:]
        )
        # Overflow can hide an impossible observed onset (infinity times
        # a zero weight) or give a misleading risk for a pending onset.
        with np.errstate(over="ignore", invalid="ignore"):
            expected_infections_vec = (
                reproduction_number_by_group_samples[draw, 0]
                * infectiousness_vec[:n_days]
            )
            expected_onsets_vec = _apply_delay(
                values_vec=expected_infections_vec,
                delay=incubation_period,
                n_input_days=n_days,
                n_output_days=n_days + last_incubation_lag,
            )
        if not np.isfinite(expected_onsets_vec).all():
            raise OverflowError(
                "Expected onsets overflowed. Check onset_counts_vec and fitted R."
            )
        impossible_vec = np.flatnonzero(
            (onset_counts_vec[1:] > 0) & (expected_onsets_vec[1:n_days] == 0)
        )
        if impossible_vec.size:
            raise ValueError(
                f"Check onset_counts_vec and fitted R. No possible source for onsets on day {impossible_vec[0] + 1}."
            )

        # The tail contains only people already infected by T. For
        # transmission, count each only if they cause at least one infection.
        expected_incubating_by_onset_vec = expected_onsets_vec[n_days:]
        if event == "infection" and last_incubation_lag:
            # A parent with onset on v uses R on v+lag. Reverse time to
            # apply the same delay weights looking forward from each v.
            expected_offspring_vec = _apply_delay(
                values_vec=future_vec[::-1],
                delay=onset_to_transmission,
                n_input_days=n_future_days,
                n_output_days=n_future_days,
            )[::-1][:last_incubation_lag]
            contribution_vec = expected_incubating_by_onset_vec * -np.expm1(
                -expected_offspring_vec
            )
        else:
            contribution_vec = expected_incubating_by_onset_vec
        risk_by_group_samples[draw, 0] = -np.expm1(
            -(expected_remaining_infections + contribution_vec.sum())
        )
    return _restore_result(
        posterior_da=posterior_da, result_by_group_samples=risk_by_group_samples
    )


def _validate_history(
    *,
    observations: ArrayLike,
    reproduction_number_by_group_samples: NDArray[np.float64],
) -> NDArray[np.float64]:
    _, n_groups, n_days = reproduction_number_by_group_samples.shape
    if n_groups != 1:
        raise ValueError("Supply a fit for one group.")
    if not np.all(
        np.isfinite(reproduction_number_by_group_samples)
        & (reproduction_number_by_group_samples >= 0)
    ):
        raise ValueError("Use finite, nonnegative fitted reproduction_number values.")
    onset_counts_vec = np.asarray(observations)
    if (
        np.ma.is_masked(observations)
        or onset_counts_vec.shape != (n_days,)
        or onset_counts_vec.dtype.kind not in "iuf"
        or not np.all(
            np.isfinite(onset_counts_vec)
            & (onset_counts_vec >= 0)
            & (onset_counts_vec == np.floor(onset_counts_vec))
        )
    ):
        raise ValueError(
            "Provide one nonnegative integer in onset_counts_vec for each fitted day."
        )
    return onset_counts_vec.astype(np.float64, copy=False)
