import subprocess
import sys

import numpy as np
import pytest
import xarray as xr

from renewcast.results import (
    _restore_result,
    _stack_future_reproduction_number,
    _stack_reproduction_number,
)


@pytest.fixture
def posterior_ds():
    return xr.Dataset(
        {
            "reproduction_number": (
                ("chain", "draw", "group", "day"),
                [
                    [
                        [[1, 2, 3], [4, 5, 6]],
                        [[7, 8, 9], [10, 11, 12]],
                        [[13, 14, 15], [16, 17, 18]],
                    ],
                    [
                        [[19, 20, 21], [22, 23, 24]],
                        [[25, 26, 27], [28, 29, 30]],
                        [[31, 32, 33], [34, 35, 36]],
                    ],
                ],
            ),
            "onset_counts": (("group", "day"), [[2, 3, 0], [4, 2, 0]]),
        },
        coords={
            "chain": [4, 1],
            "draw": [20, 10, 30],
            "group": ["West", "East"],
            "day": [0, 1, 2],
        },
    )


@pytest.fixture
def posterior_da(posterior_ds):
    return posterior_ds["reproduction_number"]


@pytest.mark.parametrize("n_groups", [1, 2])
def test_stack_history_in_chain_order(posterior_da, n_groups):
    posterior_da = posterior_da.isel(group=slice(n_groups))
    expected_samples = np.array(
        [
            [[1, 2, 3], [4, 5, 6]],
            [[7, 8, 9], [10, 11, 12]],
            [[13, 14, 15], [16, 17, 18]],
            [[19, 20, 21], [22, 23, 24]],
            [[25, 26, 27], [28, 29, 30]],
            [[31, 32, 33], [34, 35, 36]],
        ]
    )
    np.testing.assert_array_equal(
        _stack_reproduction_number(posterior_da=posterior_da),
        expected_samples[:, :n_groups, :],
    )


@pytest.mark.parametrize("future_reproduction_number", [0.5, xr.DataArray(0.5)])
def test_stack_shared_value(posterior_da, future_reproduction_number):
    future_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=future_reproduction_number,
        last_required_day=5,
    )
    np.testing.assert_array_equal(future_samples, np.full((6, 2), 0.5))


def test_stack_shared_path(posterior_da):
    future_da = xr.DataArray([0.5, 0, 1], dims="day", coords={"day": [3, 4, 5]})
    future_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=future_da,
        last_required_day=4,
    )
    np.testing.assert_array_equal(future_samples, np.tile([0.5, 0, 1], (6, 2, 1)))


def test_stack_last_fitted_day_and_per_draw_paths(posterior_da):
    last_fitted_da = posterior_da.isel(day=-1, drop=True)
    value_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=last_fitted_da,
        last_required_day=4,
    )
    history_samples = _stack_reproduction_number(posterior_da=posterior_da)
    expected_samples = np.array(
        [[3, 6], [9, 12], [15, 18], [21, 24], [27, 30], [33, 36]]
    )
    np.testing.assert_array_equal(value_samples, expected_samples)
    np.testing.assert_array_equal(value_samples, history_samples[:, :, -1])

    repeated_da = last_fitted_da.expand_dims(day=[3, 4], axis=-1)
    repeated_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=repeated_da,
        last_required_day=4,
    )
    np.testing.assert_array_equal(
        repeated_samples, np.repeat(expected_samples[:, :, None], 2, axis=2)
    )
    path_da = repeated_da + xr.DataArray([0, 1], dims="day", coords={"day": [3, 4]})
    path_samples = _stack_future_reproduction_number(
        posterior_da=posterior_da,
        future_reproduction_number=path_da,
        last_required_day=4,
    )
    np.testing.assert_array_equal(
        path_samples, np.stack([expected_samples, expected_samples + 1], axis=-1)
    )


@pytest.mark.parametrize("dimension", ["chain", "draw", "group"])
@pytest.mark.parametrize("change", ["reorder", "replace", "drop"])
def test_reject_unmatched_future_coordinates(posterior_da, dimension, change):
    future_da = posterior_da.isel(day=-1, drop=True)
    if change == "reorder":
        future_da = future_da.isel({dimension: slice(None, None, -1)})
    elif change == "replace":
        future_da = future_da.assign_coords(
            {dimension: [str(label) + "a" for label in future_da[dimension].values]}
        )
    else:
        future_da = future_da.drop_vars(dimension)

    with pytest.raises(ValueError, match=rf"{dimension} coordinates.*match"):
        _stack_future_reproduction_number(
            posterior_da=posterior_da,
            future_reproduction_number=future_da,
            last_required_day=3,
        )


@pytest.mark.parametrize(
    ("days", "message"),
    [
        ([2, 3, 4], "consecutive.*starting at 3"),
        ([4, 5, 6], "consecutive.*starting at 3"),
        ([3, 5, 6], "consecutive.*starting at 3"),
        ([3, 3, 4], "consecutive.*starting at 3"),
        ([3.0, 4.0], "integer"),
        (None, "integer"),
        ([], "nonempty"),
        ([3], "through day 4"),
    ],
)
def test_reject_invalid_future_days(posterior_da, days, message):
    future_da = xr.DataArray(
        np.ones(2 if days is None else len(days)),
        dims="day",
        coords={"day": days} if days is not None else None,
    )
    with pytest.raises(ValueError, match=message):
        _stack_future_reproduction_number(
            posterior_da=posterior_da,
            future_reproduction_number=future_da,
            last_required_day=4,
        )


@pytest.mark.parametrize("invalid_value", [-1, np.nan, np.inf, -np.inf, 2j, "1"])
def test_reject_invalid_future_values(posterior_da, invalid_value):
    for future_reproduction_number in (
        invalid_value,
        xr.DataArray([invalid_value], dims="day", coords={"day": [3]}),
    ):
        with pytest.raises(ValueError, match="finite, nonnegative real"):
            _stack_future_reproduction_number(
                posterior_da=posterior_da,
                future_reproduction_number=future_reproduction_number,
                last_required_day=3,
            )


def test_reject_unsupported_future_dimensions(posterior_da):
    for invalid_future in (
        np.ones(3),
        posterior_da.isel(day=-1, drop=True).transpose("draw", "chain", "group"),
        posterior_da.isel(chain=0, drop=True),
    ):
        with pytest.raises(ValueError, match="scalar or a DataArray"):
            _stack_future_reproduction_number(
                posterior_da=posterior_da,
                future_reproduction_number=invalid_future,  # ty: ignore[invalid-argument-type]
                last_required_day=3,
            )


@pytest.mark.parametrize(
    ("transform", "message"),
    [
        (lambda da: da.transpose("draw", "chain", "group", "day"), "dimensions"),
        (lambda da: da.drop_vars("group"), "group coordinates"),
        (lambda da: da.assign_coords(chain=[4, 4]), "chain coordinates"),
        (lambda da: da.isel(draw=slice(0, 0)), "draw coordinates"),
        (lambda da: da.isel(day=slice(1, None)), "starting at 0"),
    ],
)
def test_reject_invalid_posterior_axes(posterior_da, transform, message):
    with pytest.raises(ValueError, match=message):
        _stack_reproduction_number(posterior_da=transform(posterior_da))


@pytest.mark.parametrize("n_groups", [1, 2])
def test_restore_result_keeps_labels_and_zero_count_last_day(posterior_ds, n_groups):
    posterior_ds = posterior_ds.isel(group=slice(n_groups))
    assert (posterior_ds["onset_counts"].isel(day=-1) == 0).all()
    posterior_da = posterior_ds["reproduction_number"]
    result_samples = (
        _stack_reproduction_number(posterior_da=posterior_da)[:, :, -1] / 36
    )
    expected_da = xr.DataArray(
        np.array([[[3, 6], [9, 12], [15, 18]], [[21, 24], [27, 30], [33, 36]]]) / 36,
        dims=("chain", "draw", "group"),
        coords={
            "chain": [4, 1],
            "draw": [20, 10, 30],
            "group": ["West", "East"],
            "last_data_day": 2,
        },
    ).isel(group=slice(n_groups))
    xr.testing.assert_identical(
        _restore_result(
            posterior_da=posterior_da, result_by_group_samples=result_samples
        ),
        expected_da,
    )


def test_reject_result_with_wrong_shape(posterior_da):
    with pytest.raises(ValueError, match="shape"):
        _restore_result(
            posterior_da=posterior_da,
            result_by_group_samples=np.zeros((2, 6)),
        )


def test_round_trip_without_importing_pymc():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys

from xarray import DataArray
from renewcast.results import _restore_result, _stack_reproduction_number

posterior_da = DataArray(
    [[[[1.0, 0.5]]]],
    dims=("chain", "draw", "group", "day"),
    coords={"chain": [8], "draw": [4], "group": ["A"], "day": [0, 1]},
)
history_samples = _stack_reproduction_number(posterior_da=posterior_da)
result_da = _restore_result(
    posterior_da=posterior_da, result_by_group_samples=history_samples[:, :, -1]
)
assert result_da.item() == 0.5
assert result_da.last_data_day.item() == 1
assert "pymc" not in sys.modules
""",
        ],
        check=True,
    )
