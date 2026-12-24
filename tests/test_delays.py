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


def test_accepts_rounding_at_input_precision():
    delay = Delay(first_lag=0, pmf_vec=np.array([0.4, 0.6], dtype=np.float32))

    assert delay.pmf_vec.sum() == pytest.approx(1.0, rel=0.0, abs=1e-12)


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


@pytest.mark.parametrize("last_lag", [1, 2])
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
