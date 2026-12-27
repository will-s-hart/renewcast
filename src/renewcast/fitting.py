"""Fit a Poisson model to one series of observed symptom onsets."""

from __future__ import annotations

import warnings
from statistics import NormalDist
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray

from renewcast.likelihood import (
    _check_onset_support,
    _validate_onset_counts,
    build_poisson_log_likelihood,
)
from renewcast.model import (
    ConstantReproductionNumber,
    Model,
    PiecewiseReproductionNumber,
)
from renewcast.results import Fit, _require_consecutive_days

if TYPE_CHECKING:
    import pymc as pm
    from pytensor.tensor import TensorVariable


def fit_model(
    *, model: Model, onset_counts_vec: ArrayLike, rng: np.random.Generator
) -> Fit:
    """Fit daily reproduction numbers to one complete series with PyMC and nutpie.

    Condition on the observed day-0 onsets with no earlier local infections
    or later imports. The likelihood includes all subsequent days.

    Parameters
    ----------
    model : Model
        Poisson model with complete reporting and fixed delays in days.
    onset_counts_vec : array-like
        One nonnegative integer count per day starting at day 0. Include
        trailing zeros. Missing days are invalid.
    rng : numpy.random.Generator
        Supplies a seed for four chains with 1,000 warmup iterations and
        1,000 retained draws each.

    Returns
    -------
    Fit
        Observations, model, diagnostics and ArviZ results. Posterior R has
        dimensions (chain, draw, group, day), including the single group.

    Warns
    -----
    RuntimeWarning
        If convergence checks fail or there are divergences after warmup.
    """
    if not isinstance(model, Model):
        raise TypeError("Supply a Model for model.")
    if not isinstance(rng, np.random.Generator):
        raise TypeError("Supply a numpy.random.Generator for rng.")
    if isinstance(onset_counts_vec, xr.DataArray) and "day" in onset_counts_vec.dims:
        _require_consecutive_days(
            array_da=onset_counts_vec, first_day=0, name="onset_counts_vec"
        )
    counts_vec = _validate_onset_counts(onset_counts_vec=onset_counts_vec)
    _check_onset_support(model=model, onset_counts_vec=counts_vec)

    import nutpie

    graph = _build_model(model=model, onset_counts_vec=counts_vec)
    compiled = nutpie.compile_pymc_model(graph)
    inference_data = nutpie.sample(
        compiled,
        seed=int(rng.integers(2**32)),
        chains=4,
        cores=4,
        tune=1000,
        draws=1000,
        progress_bar=False,
        save_warmup=False,
    )
    assert isinstance(inference_data, xr.DataTree)
    parameters = [variable.name for variable in graph.free_RVs]
    diagnostics_ds = _diagnose(
        posterior=inference_data.posterior.to_dataset()[parameters],
        n_divergences=int(inference_data.sample_stats["diverging"].sum()),
    )
    return Fit(
        model=model,
        onset_counts_vec=counts_vec,
        inference_data=inference_data,
        diagnostics_ds=diagnostics_ds,
    )


def _build_model(*, model: Model, onset_counts_vec: NDArray[np.float64]) -> pm.Model:
    import pymc as pm

    n_days = onset_counts_vec.size
    with pm.Model(coords={"group": [0], "day": np.arange(n_days)}) as graph:
        reproduction_number_by_group = pm.Deterministic(
            "reproduction_number",
            _build_reproduction_number(graph=graph, model=model, n_days=n_days),
            dims=("group", "day"),
        )
        pm.Potential(
            "onset_log_likelihood",
            build_poisson_log_likelihood(
                onset_counts_vec=onset_counts_vec,
                reproduction_number_vec=reproduction_number_by_group[0],
                timing=model.timing,
                onset_to_transmission=model.onset_to_transmission,
                incubation_period=model.incubation_period,
                serial_interval=model.serial_interval,
            ),
        )
    return graph


def _build_reproduction_number(
    *, graph: pm.Model, model: Model, n_days: int
) -> TensorVariable:
    import pymc as pm
    import pytensor.tensor as pt

    description = model.reproduction_number_model
    if isinstance(description, ConstantReproductionNumber):
        priors = (description.prior,)
        change_days_vec = ()
    elif isinstance(description, PiecewiseReproductionNumber):
        priors = description.priors
        change_days_vec = description.change_days_vec
        if change_days_vec[-1] >= n_days:
            raise ValueError("Set every change day within the observed days.")
    else:
        daily_by_group = description(n_groups=1, n_days=n_days)
        if (
            not isinstance(daily_by_group, pt.TensorVariable)
            or daily_by_group.ndim != 2
            or any(
                size is not None and size != expected
                for size, expected in zip(
                    daily_by_group.type.shape, (1, n_days), strict=True
                )
            )
        ):
            raise ValueError(
                f"Return a reproduction_number tensor with shape (1, {n_days})."
            )
        daily_by_group = pt.specify_shape(daily_by_group, (1, n_days))
        valid = pt.all((daily_by_group >= 0) & (daily_by_group < np.inf))
        pm.Potential("valid_reproduction_number", pt.where(valid, 0.0, -np.inf))
        return daily_by_group

    # The lower quantile is one normal quantile below the median on log R.
    log_median_vec = np.log([prior.median for prior in priors])
    log_lower_vec = np.log([prior.percentile_2_5 for prior in priors])
    log_sd_vec = (log_lower_vec - log_median_vec) / NormalDist().inv_cdf(0.025)
    graph.add_coord("period", np.arange(len(priors)))
    period_reproduction_number_vec = pm.LogNormal(
        "period_reproduction_number", mu=log_median_vec, sigma=log_sd_vec, dims="period"
    )
    period_vec = np.searchsorted(change_days_vec, np.arange(n_days), side="right")
    return period_reproduction_number_vec[period_vec][None, :]


def _diagnose(*, posterior: xr.Dataset, n_divergences: int) -> xr.Dataset:
    import arviz_stats as stats

    # Check sampled parameters. Derived daily R may repeat or be fixed by design.
    max_rhat = float(
        stats.rhat(posterior).max(skipna=False).to_dataarray().max(skipna=False)
    )
    min_bulk_ess = float(
        stats.ess(posterior, method="bulk")
        .min(skipna=False)
        .to_dataarray()
        .min(skipna=False)
    )
    min_tail_ess = float(
        stats.ess(posterior, method="tail")
        .min(skipna=False)
        .to_dataarray()
        .min(skipna=False)
    )
    if not (
        max_rhat <= 1.01
        and min_bulk_ess >= 400
        and min_tail_ess >= 400
        and n_divergences == 0
    ):
        warnings.warn(
            f"Sampling convergence checks failed (max R-hat {max_rhat:.4f}, "
            f"min bulk ESS {min_bulk_ess:.1f}, min tail ESS {min_tail_ess:.1f}, "
            f"{n_divergences} divergences). Inspect the chains before using this fit.",
            RuntimeWarning,
            stacklevel=3,
        )
    return xr.Dataset(
        {
            "max_rhat": max_rhat,
            "min_bulk_ess": min_bulk_ess,
            "min_tail_ess": min_tail_ess,
            "n_divergences": n_divergences,
        }
    )
