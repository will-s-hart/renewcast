"""Fit a Poisson model to one series of observed symptom onsets."""

from __future__ import annotations

import warnings
from collections.abc import Sequence
from functools import cache
from statistics import NormalDist
from typing import TYPE_CHECKING

import numpy as np
import xarray as xr
from numpy.typing import ArrayLike, NDArray

from renewcast.likelihood import (
    _build_onset_log_likelihood,
    _check_onset_support,
    _onset_weights,
    build_poisson_log_likelihood,
)
from renewcast.model import (
    ConstantReproductionNumber,
    LognormalPrior,
    Model,
    PiecewiseReproductionNumber,
    _validate_onset_counts,
)
from renewcast.results import Fit, _require_consecutive_days

if TYPE_CHECKING:
    import pymc as pm
    from nutpie.compile_pymc import CompiledPyMCModel
    from nutpie.sample import CompiledModel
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
        trailing zeros. For an xarray DataArray, use a single ``day``
        dimension with consecutive integer coordinates starting at 0.
        Other array-like inputs are read by position, starting at day 0.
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
    counts_vec = _fit_counts(onset_counts_vec=onset_counts_vec, rng=rng)

    import nutpie

    graph = _build_model(model=model, onset_counts_vec=counts_vec)
    compiled = nutpie.compile_pymc_model(graph)
    return _fit_result(
        model=model,
        counts_vec=counts_vec,
        inference_data=_sample(compiled=compiled, rng=rng),
        parameters=[variable.name for variable in graph.free_RVs],
    )


class ModelFitter:
    """Reuse a compiled Poisson model across complete series of daily onsets.

    Parameters
    ----------
    model : Model
        Fixed delays and constant or piecewise R. All change days must
        fall within every series. Use fit_model for custom R functions.
    """

    def __init__(self, *, model: Model) -> None:
        """Keep the model fixed and defer compilation until the first fit."""
        if not isinstance(model, Model):
            raise TypeError("Supply a Model for model.")
        if callable(model.reproduction_number_model):
            raise TypeError("Use fit_model for a custom reproduction number model.")
        self._change_days_vec, self._priors = _periods(
            description=model.reproduction_number_model
        )
        self._model = model
        self._compiled: CompiledPyMCModel | None = None

    def fit(self, *, onset_counts_vec: ArrayLike, rng: np.random.Generator) -> Fit:
        """Fit the full history, conditioning on the given day-0 onsets.

        Parameters
        ----------
        onset_counts_vec : array-like
            Nonnegative integer counts for consecutive days starting at
            day 0, including all observed zeros. For an xarray DataArray,
            use a single ``day`` dimension with consecutive integer
            coordinates starting at 0. Other array-like inputs are read by
            position, starting at day 0.
        rng : numpy.random.Generator
            Supplies a seed for four new chains with 1,000 warmup iterations
            and 1,000 retained draws each.

        Returns
        -------
        Fit
            New observations, diagnostics and draws with daily R indexed by
            (chain, draw, group, day). Earlier results are unchanged.

        Warns
        -----
        RuntimeWarning
            If convergence checks fail or there are divergences after warmup.
        """
        counts_vec = _fit_counts(onset_counts_vec=onset_counts_vec, rng=rng)
        n_days = counts_vec.size
        period_vec = _period_indices(
            change_days_vec=self._change_days_vec, n_days=n_days
        )
        _check_onset_support(
            model=self._model,
            onset_counts_vec=counts_vec,
            possible_transmission_vec=np.ones(n_days, dtype=bool),
        )
        weights_mat = _onset_weights(
            model=self._model, onset_counts_vec=counts_vec, period_vec=period_vec
        )
        if self._compiled is None:
            compiled = _compile_fitter(
                priors=self._priors,
                onset_counts_vec=counts_vec,
                weights_mat=weights_mat,
            )
            self._compiled = compiled
        else:
            compiled = self._compiled.with_data(
                onset_counts_vec=counts_vec, weights_mat=weights_mat
            )

        inference_data = _sample(compiled=compiled, rng=rng)
        # nutpie fixes the expansion output shape at compilation. Expand the
        # sampled periods to this fit's days only after sampling.
        periods_da = inference_data.posterior["period_reproduction_number"]
        inference_data.posterior["reproduction_number"] = xr.DataArray(
            periods_da.values[:, :, None, period_vec],
            dims=("chain", "draw", "group", "day"),
            coords={"group": [0], "day": np.arange(n_days)},
        )
        return _fit_result(
            model=self._model,
            counts_vec=counts_vec,
            inference_data=inference_data,
            parameters=["period_reproduction_number"],
        )


def _fit_counts(
    *, onset_counts_vec: ArrayLike, rng: np.random.Generator
) -> NDArray[np.float64]:
    if not isinstance(rng, np.random.Generator):
        raise TypeError("Supply a numpy.random.Generator for rng.")
    if isinstance(onset_counts_vec, xr.DataArray):
        if onset_counts_vec.dims != ("day",):
            raise ValueError(
                "Use a single 'day' dimension with consecutive integer coordinates "
                "starting at 0 for onset_counts_vec."
            )
        _require_consecutive_days(
            array_da=onset_counts_vec, first_day=0, name="onset_counts_vec"
        )
    return _validate_onset_counts(onset_counts_vec=onset_counts_vec)


def _sample(*, compiled: CompiledModel, rng: np.random.Generator) -> xr.DataTree:
    import nutpie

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
    return inference_data


def _fit_result(
    *,
    model: Model,
    counts_vec: NDArray[np.float64],
    inference_data: xr.DataTree,
    parameters: list[str],
) -> Fit:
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
        possible_transmission_vec = np.ones(n_days, dtype=bool)
        if callable(model.reproduction_number_model):
            possible_transmission_vec = _custom_transmission_support(
                reproduction_number_by_group=reproduction_number_by_group, n_days=n_days
            )
        _check_onset_support(
            model=model,
            onset_counts_vec=onset_counts_vec,
            possible_transmission_vec=possible_transmission_vec,
        )
        if not graph.free_RVs:
            raise ValueError("Supply a prior on at least one parameter to fit.")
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
    if callable(description):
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

    change_days_vec, priors = _periods(description=description)
    period_vec = _period_indices(change_days_vec=change_days_vec, n_days=n_days)
    return _build_periods(graph=graph, priors=priors)[period_vec][None, :]


def _periods(
    *, description: ConstantReproductionNumber | PiecewiseReproductionNumber
) -> tuple[Sequence[int], Sequence[LognormalPrior]]:
    if isinstance(description, ConstantReproductionNumber):
        return (), (description.prior,)
    return description.change_days_vec, description.priors


def _period_indices(*, change_days_vec: Sequence[int], n_days: int) -> NDArray[np.intp]:
    if change_days_vec and change_days_vec[-1] >= n_days:
        raise ValueError("Set every change day within the observed days.")
    return np.searchsorted(change_days_vec, np.arange(n_days), side="right")


def _build_periods(
    *, graph: pm.Model, priors: Sequence[LognormalPrior]
) -> TensorVariable:
    import pymc as pm

    # On the log scale the median is the normal mean. The distance to
    # the lower quantile fixes the standard deviation.
    log_median_vec = np.log([prior.median for prior in priors])
    log_lower_vec = np.log([prior.percentile_2_5 for prior in priors])
    log_sd_vec = (log_lower_vec - log_median_vec) / NormalDist().inv_cdf(0.025)
    graph.add_coord("period", np.arange(len(priors)))
    return pm.LogNormal(
        "period_reproduction_number", mu=log_median_vec, sigma=log_sd_vec, dims="period"
    )


def _compile_fitter(
    *,
    priors: Sequence[LognormalPrior],
    onset_counts_vec: NDArray[np.float64],
    weights_mat: NDArray[np.float64],
) -> CompiledPyMCModel:
    import nutpie
    import pymc as pm
    import pytensor.tensor as pt
    from nutpie.compile_pymc import CompiledPyMCModel

    with pm.Model() as graph:
        period_reproduction_number_vec = _build_periods(graph=graph, priors=priors)
        observations_vec = pt.as_tensor_variable(
            pm.Data("onset_counts_vec", onset_counts_vec)
        )
        # Keep the sum over periods independent of BLAS as the series grows.
        expected_onsets_vec = pt.sum(
            pm.Data("weights_mat", weights_mat) * period_reproduction_number_vec,
            axis=1,
        )
        pm.Potential(
            "onset_log_likelihood",
            _build_onset_log_likelihood(
                onset_counts_vec=observations_vec,
                expected_onsets_vec=expected_onsets_vec,
            ),
        )
    compiled = nutpie.compile_pymc_model(graph, backend="numba", freeze_model=False)
    assert isinstance(compiled, CompiledPyMCModel)
    return compiled


def _custom_transmission_support(
    *, reproduction_number_by_group: TensorVariable, n_days: int
) -> NDArray[np.bool_]:
    # Only exclude days that are provably fixed at zero. One draw
    # (including the initial point) cannot establish this.
    import pymc as pm
    import pytensor.tensor as pt

    days = [reproduction_number_by_group[0, day] for day in range(n_days)]
    folded, *fixed_days = pm.pytensorf.constant_fold(
        [reproduction_number_by_group, *days],
        raise_not_constant=False,
    )
    possible_transmission_vec = np.ones(n_days, dtype=bool)
    # Indexing a symbolic tensor can hide a fixed assignment or mask.
    # Check the full tensor as well as the individually folded days.
    if isinstance(folded, pt.TensorVariable):
        (support_by_group,) = pm.pytensorf.constant_fold(
            [_possible_nonzero(value=folded)], raise_not_constant=False
        )
        if isinstance(support_by_group, np.ndarray):
            possible_transmission_vec &= support_by_group[0]
    for day, value in enumerate(fixed_days):
        if isinstance(value, np.ndarray):
            if not np.isfinite(value) or value < 0:
                raise ValueError("Return finite, nonnegative reproduction numbers.")
            possible_transmission_vec[day] = value > 0
    return possible_transmission_vec


def _possible_nonzero(*, value: TensorVariable) -> TensorVariable:
    # Propagate Boolean support through masks, assignments and concatenation.
    # Leave unknown expressions eligible, regardless of their initial value.
    import pytensor.tensor as pt
    from pytensor.tensor.basic import Join
    from pytensor.tensor.elemwise import DimShuffle
    from pytensor.tensor.shape import SpecifyShape
    from pytensor.tensor.subtensor import AdvancedIncSubtensor, IncSubtensor

    # Reuse support for shared inputs within this graph traversal.
    @cache
    def support_for(*, value: TensorVariable) -> TensorVariable:
        if isinstance(value, pt.TensorConstant):
            return pt.neq(value, 0)
        if (node := value.owner) is not None:
            operation = node.op
            inputs = node.inputs
            if isinstance(operation, Join):
                # PyTensor 3.0 passes the axis as a scalar input.
                return operation(
                    *(support_for(value=part) if part.ndim else part for part in inputs)
                )
            if operation == pt.second:
                # An all-zero multiplier can become a fill with the input shape.
                return pt.broadcast_to(support_for(value=inputs[1]), value.shape)
            if operation == pt.mul:
                possible = support_for(value=inputs[0])
                for factor in inputs[1:]:
                    possible = possible & support_for(value=factor)
                return possible
            if operation == pt.switch:
                condition, left, right = inputs
                left_support = support_for(value=left)
                right_support = support_for(value=right)
                if isinstance(condition, pt.TensorConstant):
                    return pt.where(condition, left_support, right_support)
                # Either branch may be selected by a different draw.
                return pt.broadcast_to(left_support | right_support, value.shape)
            if (
                isinstance(operation, (IncSubtensor, AdvancedIncSubtensor))
                and operation.set_instead_of_inc
            ):
                base, update, *indices = inputs
                return operation(
                    support_for(value=base), support_for(value=update), *indices
                )
            if operation == pt.alloc or isinstance(
                operation, (DimShuffle, SpecifyShape)
            ):
                return operation(support_for(value=inputs[0]), *inputs[1:])
        return pt.ones(value.shape, dtype="bool")

    return support_for(value=value)


def _diagnose(*, posterior: xr.Dataset, n_divergences: int) -> xr.Dataset:
    import arviz_stats as stats

    # Reduce each parameter before combining them to avoid broadcasting
    # unrelated dimensions. Keep undefined diagnostics so they trigger a warning.
    max_r_hat = float(
        stats.rhat(posterior).max(skipna=False).to_dataarray().max(skipna=False)
    )
    min_bulk_effective_sample_size = float(
        stats.ess(posterior, method="bulk")
        .min(skipna=False)
        .to_dataarray()
        .min(skipna=False)
    )
    min_tail_effective_sample_size = float(
        stats.ess(posterior, method="tail")
        .min(skipna=False)
        .to_dataarray()
        .min(skipna=False)
    )
    if not (
        max_r_hat <= 1.01
        and min_bulk_effective_sample_size >= 400
        and min_tail_effective_sample_size >= 400
        and n_divergences == 0
    ):
        warnings.warn(
            f"Sampling convergence checks failed (max R-hat {max_r_hat:.4f}, "
            f"min bulk ESS {min_bulk_effective_sample_size:.1f}, "
            f"min tail ESS {min_tail_effective_sample_size:.1f}, "
            f"{n_divergences} divergences). Inspect the chains before using this fit.",
            RuntimeWarning,
            stacklevel=4,
        )
    return xr.Dataset(
        {
            "max_r_hat": max_r_hat,
            "min_bulk_effective_sample_size": min_bulk_effective_sample_size,
            "min_tail_effective_sample_size": min_tail_effective_sample_size,
            "n_divergences": n_divergences,
        }
    )
