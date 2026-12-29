from math import fsum

import numpy as np
import pytest

from renewcast import Delay


@pytest.mark.parametrize(
    ("first_lag", "pmf_vec", "expected_by_lag"),
    [
        (1, [0.25, 0.75], {0: 0.0, 1: 0.25, 2: 0.75, 3: 0.0}),
        (0, [0.5, 0.5], {-1: 0.0, 0: 0.5, 1: 0.5, 2: 0.0}),
        (2, [0.4, 0.6], {1: 0.0, 2: 0.4, 3: 0.6, 4: 0.0}),
        (0, [1.0], {-1: 0.0, 0: 1.0, 1: 0.0}),
        (-2, [0.25, 0.0, 0.75], {-3: 0.0, -2: 0.25, -1: 0.0, 0: 0.75, 1: 0.0}),
    ],
)
def test_delay_maps_daily_probabilities_to_lags(first_lag, pmf_vec, expected_by_lag):
    delay = Delay(first_lag=first_lag, pmf_vec=pmf_vec)

    assert delay.first_lag == first_lag
    np.testing.assert_array_equal(delay.pmf_vec, pmf_vec)
    for lag, expected_probability in expected_by_lag.items():
        assert delay.compute_probability(lag=lag) == expected_probability


def test_first_lag_is_required():
    with pytest.raises(TypeError, match="first_lag"):
        Delay(pmf_vec=[1.0])  # ty: ignore[missing-argument]


@pytest.mark.parametrize("first_lag", [1.5, 1.0, True, np.bool_(False)])
def test_first_lag_must_be_an_integer(first_lag):
    with pytest.raises(TypeError, match="first_lag.*integer"):
        Delay(first_lag=first_lag, pmf_vec=[1.0])


@pytest.mark.parametrize(
    ("pmf_vec", "message"),
    [
        ([], "nonempty"),
        (1.0, "one-dimensional"),
        ([[1.0]], "one-dimensional"),
        ([[0.5, 0.5], [1.0]], "daily probabilities"),
        ([1.1, -0.1], "nonnegative"),
        ([np.nan], "finite"),
        ([np.inf], "finite"),
        ([1 + 1j], "real"),
        ([0.0, 0.0], "sum to one"),
        ([0.5, 0.4], "sum to one"),
        ([0.5, 0.6], "sum to one"),
        ([1e308, 1e308], "sum to one"),
    ],
)
def test_rejects_invalid_probabilities(pmf_vec, message):
    with pytest.raises(ValueError, match=message):
        Delay(first_lag=0, pmf_vec=pmf_vec)


def test_delay_keeps_its_own_read_only_probabilities():
    pmf_vec = np.array([0.25, 0.75])
    delay = Delay(first_lag=np.int64(2), pmf_vec=pmf_vec)

    pmf_vec[0] = 0.0
    assert delay.compute_probability(lag=np.int64(2)) == 0.25
    with pytest.raises(ValueError, match="read-only"):
        delay.pmf_vec[0] = 0.0
    with pytest.raises(ValueError, match="WRITEABLE"):
        delay.pmf_vec.setflags(write=True)


@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize(
    ("dtype", "tolerance", "deviation"),
    [
        (np.float64, 1e-12, 0.9e-12),
        (np.float32, 2.0**-24, 2.0**-25),
        (np.float32, 2.0**-24, 2.0**-24),
    ],
)
def test_normalizes_totals_within_tolerance(dtype, tolerance, deviation, sign):
    # Half the float32 epsilon is 2**-24. Adjust 0.25 so that the
    # float32 test inputs can land on either side of one at that distance.
    pmf_vec = np.array([0.25 + sign * deviation, 0.75], dtype=dtype)
    input_total = fsum(pmf_vec)
    assert 0.0 < sign * (input_total - 1.0) <= tolerance
    if dtype is np.float32:
        assert sign * (input_total - 1.0) == deviation

    delay = Delay(first_lag=0, pmf_vec=pmf_vec)

    # Allow one float64 epsilon for rounding during normalization.
    assert fsum(delay.pmf_vec) == pytest.approx(
        1.0, rel=0.0, abs=np.finfo(np.float64).eps
    )


@pytest.mark.parametrize("sign", [-1, 1])
@pytest.mark.parametrize(
    ("dtype", "tolerance", "deviation"),
    [(np.float64, 1e-12, 1.1e-12), (np.float32, 2.0**-24, 3 * 2.0**-25)],
)
def test_rejects_totals_outside_tolerance(dtype, tolerance, deviation, sign):
    pmf_vec = np.array([0.25 + sign * deviation, 0.75], dtype=dtype)
    assert sign * (fsum(pmf_vec) - 1.0) > tolerance

    with pytest.raises(ValueError, match="sum to one"):
        Delay(first_lag=0, pmf_vec=pmf_vec)


def test_float32_sum_error_gives_total_tolerance_and_normalization_advice():
    pmf_vec = np.array([0.25, 0.75 + 2.0**-23], dtype=np.float32)
    input_total = fsum(pmf_vec)
    assert input_total == 1.0 + 2.0**-23

    with pytest.raises(ValueError, match="sum to one") as error:
        Delay(first_lag=0, pmf_vec=pmf_vec)

    message = str(error.value)
    assert f"got {input_total}," in message
    assert f"absolute tolerance {2.0**-24}" in message
    assert "convert to float64 and divide by the sum" in message

    weights_vec = pmf_vec.astype(np.float64)
    delay = Delay(first_lag=0, pmf_vec=weights_vec / weights_vec.sum())
    assert fsum(delay.pmf_vec) == pytest.approx(
        1.0, rel=0.0, abs=np.finfo(np.float64).eps
    )


def test_truncate_keeps_inclusive_lag_and_reports_removed_mass():
    delay = Delay(first_lag=2, pmf_vec=[0.30, 0.45, 0.25])

    truncated, removed_mass = delay.truncate(last_lag=np.int64(3))

    assert removed_mass == 0.25
    assert truncated.first_lag == 2
    # Allow for float64 rounding when dividing the retained masses by 0.75.
    np.testing.assert_allclose(truncated.pmf_vec, [0.4, 0.6], rtol=0.0, atol=1e-15)
    assert truncated.pmf_vec.sum() == pytest.approx(1.0, rel=0.0, abs=1e-15)
    assert truncated.compute_probability(lag=4) == 0.0
    assert delay.compute_probability(lag=4) == 0.25


@pytest.mark.parametrize("last_lag", [3, 10])
def test_truncate_at_or_after_last_lag_removes_nothing(last_lag):
    delay = Delay(first_lag=2, pmf_vec=[0.4, 0.6])

    truncated, removed_mass = delay.truncate(last_lag=last_lag)

    assert removed_mass == 0.0
    assert truncated.first_lag == 2
    np.testing.assert_array_equal(truncated.pmf_vec, delay.pmf_vec)


def test_truncate_can_remove_only_zeros():
    delay = Delay(first_lag=2, pmf_vec=[1.0, 0.0])

    truncated, removed_mass = delay.truncate(last_lag=2)

    assert removed_mass == 0.0
    np.testing.assert_array_equal(truncated.pmf_vec, [1.0])


@pytest.mark.parametrize("last_lag", [0, 1, 2])
def test_truncate_rejects_removal_of_all_positive_mass(last_lag):
    delay = Delay(first_lag=2, pmf_vec=[0.0, 0.25, 0.75])

    with pytest.raises(ValueError, match="last_lag.*positive"):
        delay.truncate(last_lag=last_lag)


def test_methods_require_integer_lags():
    delay = Delay(first_lag=0, pmf_vec=[1.0])

    with pytest.raises(TypeError, match="lag.*integer"):
        delay.compute_probability(lag=0.5)  # ty: ignore[invalid-argument-type]
    with pytest.raises(TypeError, match="last_lag.*integer"):
        delay.truncate(last_lag=0.5)  # ty: ignore[invalid-argument-type]


@pytest.mark.parametrize("duration", [np.timedelta64(3, "ns"), np.timedelta64(3, "D")])
def test_duration_is_not_an_integer_lag(duration):
    delay = Delay(first_lag=2, pmf_vec=[0.30, 0.45, 0.25])

    with pytest.raises(TypeError, match="first_lag.*integer number of days"):
        Delay(first_lag=duration, pmf_vec=[1.0])
    with pytest.raises(TypeError, match="^Provide lag as an integer number of days"):
        delay.compute_probability(lag=duration)
    with pytest.raises(TypeError, match="last_lag.*integer number of days"):
        delay.truncate(last_lag=duration)


@pytest.mark.parametrize("integer", [int, np.int64])
def test_integer_days_preserve_probabilities(integer):
    delay = Delay(first_lag=integer(2), pmf_vec=[0.30, 0.45, 0.25])

    assert delay.compute_probability(lag=integer(3)) == pytest.approx(0.45)
    shortened, removed = delay.truncate(last_lag=integer(3))
    assert removed == pytest.approx(0.25)
    assert shortened.first_lag == 2
    np.testing.assert_allclose(shortened.pmf_vec, [0.4, 0.6])
    assert Delay(first_lag=integer(3), pmf_vec=[1.0]).compute_probability(lag=3) == 1.0
