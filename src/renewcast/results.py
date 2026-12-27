"""Fit results and conversions between labeled draws and numeric arrays."""

from dataclasses import dataclass

import numpy as np
import xarray as xr
from numpy.typing import NDArray

from renewcast.model import Model

_DRAW_DIMS = ("chain", "draw", "group")
_HISTORY_DIMS = (*_DRAW_DIMS, "day")


@dataclass(frozen=True, kw_only=True, eq=False)
class Fit:
    """A model fitted to one complete series of daily symptom onsets.

    Attributes
    ----------
    model : Model
        Description used to fit the data.
    onset_counts_vec : ndarray
        Observed counts by day including day 0 and trailing zeros.
    inference_data : xarray.DataTree
        ArviZ posterior and sampling statistics conditional on the observations.
    diagnostics_ds : xarray.Dataset
        Maximum R-hat, minimum bulk and tail effective sample sizes across
        sampled parameters, and total divergences after warmup.
    """

    model: Model
    onset_counts_vec: NDArray[np.float64]
    inference_data: xr.DataTree
    diagnostics_ds: xr.Dataset

    @property
    def posterior(self) -> xr.Dataset:
        """Posterior draws with daily R indexed by chain, draw, group and day."""
        return self.inference_data.posterior.to_dataset()


def _stack_reproduction_number(*, posterior_da: xr.DataArray) -> NDArray[np.float64]:
    """Convert fitted R from (chain, draw, group, day) to (draw, group, day).

    Days are consecutive integers starting at zero. Draws vary fastest
    within each chain. A single group still has its own axis.
    The result may share memory with posterior_da. Do not modify it in place.
    """
    n_samples, n_groups, _ = _posterior_layout(posterior_da=posterior_da)
    return np.asarray(posterior_da.values, dtype=np.float64).reshape(
        n_samples, n_groups, posterior_da.sizes["day"]
    )


def _stack_future_reproduction_number(
    *,
    posterior_da: xr.DataArray,
    future_reproduction_number: float | np.floating | np.integer | xr.DataArray,
    last_required_day: int,
) -> NDArray[np.float64]:
    """Convert future R to (draw, group) or (draw, group, day) for a path.

    Accept a scalar, a shared (day,) path, or a DataArray with axes
    (chain, draw, group) and an optional trailing day axis. Match draw
    and group coordinates to the fitted R in posterior_da before stacking.
    A path starts the day after the data and includes last_required_day
    if that day is in the future. All supplied days are retained. Shared
    inputs may return read-only broadcast views. Other results may share
    memory with future_reproduction_number. Do not modify them in place.
    """
    n_samples, n_groups, last_data_day = _posterior_layout(posterior_da=posterior_da)
    output_shape = (n_samples, n_groups)
    if isinstance(future_reproduction_number, xr.DataArray):
        dims = future_reproduction_number.dims
        if dims not in ((), ("day",), _DRAW_DIMS, _HISTORY_DIMS):
            raise ValueError(
                "Provide future_reproduction_number as a scalar or a DataArray with "
                "dimensions (day,), (chain, draw, group), or (chain, draw, group, day)."
            )
        if "draw" in dims:
            for dim in _DRAW_DIMS:
                if (
                    dim not in future_reproduction_number.indexes
                    or not future_reproduction_number.get_index(dim).equals(
                        posterior_da.get_index(dim)
                    )
                ):
                    raise ValueError(
                        f"The {dim} coordinates of future_reproduction_number must "
                        "match the fitted coordinates in their original order."
                    )
        if "day" in dims:
            last_path_day = _require_consecutive_days(
                array_da=future_reproduction_number,
                first_day=last_data_day + 1,
                name="future_reproduction_number",
            )
            if last_path_day < last_required_day:
                raise ValueError(
                    f"Extend future_reproduction_number through day {last_required_day}."
                )
            output_shape = (*output_shape, future_reproduction_number.sizes["day"])
        values = future_reproduction_number.to_numpy()
    else:
        if not np.isscalar(future_reproduction_number):
            raise ValueError(
                "Provide future_reproduction_number as a scalar or a DataArray."
            )
        dims = ()
        values = np.asarray(future_reproduction_number)

    if values.dtype.kind not in "iuf":
        raise ValueError(
            "Use finite, nonnegative real values in future_reproduction_number."
        )
    with np.errstate(over="ignore", under="ignore"):
        future_values = values.astype(np.float64, copy=False)
    if np.any(values < 0) or not np.all(np.isfinite(future_values)):
        raise ValueError(
            "Use finite, nonnegative real values in future_reproduction_number."
        )
    if "draw" in dims:
        return future_values.reshape(output_shape)
    return np.broadcast_to(future_values, output_shape)


def _restore_result(
    *,
    posterior_da: xr.DataArray,
    result_by_group_samples: NDArray[np.float64],
) -> xr.DataArray:
    """Restore a (draw, group) result to labeled (chain, draw, group) axes.

    The result uses the fitted R coordinates and the last fitted day as
    scalar last_data_day, including any final days with zero onsets.
    """
    n_samples, n_groups, last_data_day = _posterior_layout(posterior_da=posterior_da)
    if result_by_group_samples.shape != (n_samples, n_groups):
        raise ValueError(
            f"Provide result_by_group_samples with shape {(n_samples, n_groups)}."
        )
    coords = {dim: posterior_da.coords[dim].variable for dim in _DRAW_DIMS}
    return xr.DataArray(
        result_by_group_samples.reshape(
            posterior_da.sizes["chain"], posterior_da.sizes["draw"], n_groups
        ),
        dims=_DRAW_DIMS,
        coords={**coords, "last_data_day": last_data_day},
    )


def _posterior_layout(*, posterior_da: xr.DataArray) -> tuple[int, int, int]:
    if posterior_da.dims != _HISTORY_DIMS:
        raise ValueError(
            "Provide posterior_da with dimensions (chain, draw, group, day)."
        )
    for dim in _DRAW_DIMS:
        if (
            dim not in posterior_da.indexes
            or not posterior_da.sizes[dim]
            or not posterior_da.get_index(dim).is_unique
        ):
            raise ValueError(
                f"Provide nonempty, unique {dim} coordinates in posterior_da."
            )
    last_data_day = _require_consecutive_days(
        array_da=posterior_da, first_day=0, name="posterior_da"
    )
    n_samples = posterior_da.sizes["chain"] * posterior_da.sizes["draw"]
    return n_samples, posterior_da.sizes["group"], last_data_day


def _require_consecutive_days(
    *, array_da: xr.DataArray, first_day: int, name: str
) -> int:
    if not array_da.sizes["day"]:
        raise ValueError(f"Provide a nonempty day axis in {name}.")
    if "day" not in array_da.indexes or array_da.coords["day"].dtype.kind not in "iu":
        raise ValueError(f"Provide integer day coordinates in {name}.")
    day_vec = array_da.coords["day"].to_numpy()
    stop_day = first_day + day_vec.size
    if not np.array_equal(day_vec, np.arange(first_day, stop_day)):
        raise ValueError(
            f"Provide consecutive day coordinates starting at {first_day} in {name}."
        )
    return stop_day - 1
