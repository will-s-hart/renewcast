from functools import partial
from math import exp, fsum
from pathlib import Path

import numpy as np
import pytest
from numpy.typing import NDArray
from scipy.integrate import quad
from scipy.stats import gamma

from renewcast import Delay

# docs/specs/continuous-delays.md gives 12 decimals. Allow half a unit
# in the final place plus 1e-13 for platform differences in gamma functions.
_TABLE_TOLERANCE = 6e-13
_SERIAL_INTERVAL_VEC = [
    0.239659308187,
    0.368555593254,
    0.203622555781,
    0.106217796243,
    0.054377073063,
    0.027567673472,
]
_EXAMPLES = [
    (0, 1, 1, 2, 0.085548214869, [0.402295065911, 0.436957319556, 0.160747614534]),
    (
        1,
        1.5,
        1,
        4,
        0.024396050504,
        [0.722210511984, 0.196667172353, 0.056542061490, 0.024580254173],
    ),
    (1, 2.6, 1.5, 6, 0.027068353109, _SERIAL_INTERVAL_VEC),
    (3, 4.6, 1.5, 8, 0.027068353109, _SERIAL_INTERVAL_VEC),
]


@pytest.mark.parametrize(
    ("first_lag", "mean", "sd", "last_lag", "expected_tail", "expected_vec"), _EXAMPLES
)
def test_shifted_gamma_calendar_days(
    first_lag, mean, sd, last_lag, expected_tail, expected_vec
):
    delay, removed_mass = Delay.from_shifted_gamma(
        first_lag=first_lag, mean=mean, sd=sd, last_lag=last_lag
    )

    assert delay.first_lag == first_lag
    assert delay.pmf_vec.shape == (last_lag - first_lag + 1,)
    assert delay.compute_probability(lag=first_lag - 1) == 0.0
    assert delay.compute_probability(lag=last_lag + 1) == 0.0
    for lag, expected in enumerate(expected_vec, start=first_lag):
        assert delay.compute_probability(lag=lag) == pytest.approx(
            expected, abs=_TABLE_TOLERANCE
        )
    assert removed_mass == pytest.approx(expected_tail, abs=_TABLE_TOLERANCE)
    # Allow one float64 epsilon for the final division.
    assert fsum(delay.pmf_vec) == pytest.approx(1.0, abs=np.finfo(float).eps)

    single, single_tail = Delay.from_shifted_gamma(
        first_lag=first_lag, mean=mean, sd=sd, last_lag=first_lag
    )
    assert single.first_lag == first_lag
    np.testing.assert_array_equal(single.pmf_vec, [1.0])
    first_mass = delay.pmf_vec[0] * (1 - removed_mass)
    assert single_tail == pytest.approx(1 - first_mass, abs=1e-13)

    with pytest.raises(ValueError, match="last_lag"):
        Delay.from_shifted_gamma(
            first_lag=first_lag, mean=mean, sd=sd, last_lag=first_lag - 1
        )


@pytest.mark.parametrize(
    ("first_lag", "mean", "sd", "last_lag"),
    [(0, 1, 1, 2), (1, 1.5, 1, 4), (1, 2.6, 1.5, 6), (3, 4.6, 1.5, 8)],
)
def test_shifted_gamma_against_r_references(
    *, first_lag: int, mean: float, sd: float, last_lag: int
) -> None:
    reference_path = Path(__file__).with_name("reference") / "shifted_gamma.csv"
    reference = np.genfromtxt(reference_path, delimiter=",", names=True)
    rows = reference[
        (reference["first_lag"] == first_lag)
        & (reference["mean"] == mean)
        & (reference["sd"] == sd)
        & (reference["last_lag"] == last_lag)
    ]

    delay, removed_mass = Delay.from_shifted_gamma(
        first_lag=first_lag, mean=mean, sd=sd, last_lag=last_lag
    )

    assert delay.first_lag == first_lag
    assert delay.pmf_vec.shape == (last_lag - first_lag + 1,)
    lag_vec = np.arange(first_lag, last_lag + 1)
    np.testing.assert_array_equal(rows["lag"], lag_vec)
    np.testing.assert_array_equal(rows["epiestim_lag"], lag_vec - first_lag + 1)
    np.testing.assert_array_equal(rows["primarycensored_index"], lag_vec - first_lag)

    raw_vec = delay.pmf_vec * (1 - removed_mass)
    epiestim_raw_vec = rows["epiestim_raw"]
    epiestim_retained_mass = fsum(epiestim_raw_vec)
    # The specification allows 1e-13 for roundoff against independent integration.
    for package, reference_raw_vec, reference_kept_vec, reference_tail in (
        (
            "EpiEstim",
            epiestim_raw_vec,
            epiestim_raw_vec / epiestim_retained_mass,
            1 - epiestim_retained_mass,
        ),
        (
            "primarycensored",
            rows["primarycensored_raw"],
            rows["primarycensored_kept"],
            rows["primarycensored_tail"],
        ),
    ):
        np.testing.assert_allclose(
            raw_vec, reference_raw_vec, atol=1e-13, rtol=0, err_msg=f"{package} raw"
        )
        np.testing.assert_allclose(
            delay.pmf_vec,
            reference_kept_vec,
            atol=1e-13,
            rtol=0,
            err_msg=f"{package} conditioned",
        )
        np.testing.assert_allclose(
            removed_mass,
            reference_tail,
            atol=1e-13,
            rtol=0,
            err_msg=f"{package} tail",
        )


@pytest.mark.parametrize(
    ("first_lag", "mean", "sd", "last_lag"), [example[:4] for example in _EXAMPLES]
)
def test_shifted_gamma_against_quadrature(
    *, first_lag: int, mean: float, sd: float, last_lag: int
) -> None:
    delay, removed_mass = Delay.from_shifted_gamma(
        first_lag=first_lag, mean=mean, sd=sd, last_lag=last_lag
    )
    n_lags = last_lag - first_lag + 1
    assert delay.first_lag == first_lag
    assert delay.pmf_vec.shape == (n_lags,)

    raw_vec, tail = _integrate_gamma_masses(
        unshifted_mean=mean - first_lag, sd=sd, n_lags=n_lags
    )
    # The specification allows 1e-13 for platform differences and roundoff.
    np.testing.assert_allclose(
        delay.pmf_vec * (1 - removed_mass), raw_vec, atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(
        delay.pmf_vec, raw_vec / fsum(raw_vec), atol=1e-13, rtol=0
    )
    np.testing.assert_allclose(removed_mass, tail, atol=1e-13, rtol=0)


def _integrate_gamma_masses(
    *, unshifted_mean: float, sd: float, n_lags: int
) -> tuple[NDArray[np.float64], float]:
    # Integrate each side of the triangular weight in continuous-delays.md
    # separately, targeting a tenth of the comparison tolerance.
    shape = (unshifted_mean / sd) ** 2
    density = gamma(shape, scale=sd**2 / unshifted_mean).pdf
    integrate = partial(quad, epsabs=1e-14, epsrel=0)

    def integrate_side(*, start: int, peak: int) -> float:
        def weighted_density(x: float) -> float:
            return (1 - abs(x - peak)) * density(x)

        if start == 0 and shape < 1:
            # For incubation, x = z^4 cancels the x^(-3/4) singularity.
            return integrate(lambda z: 4 * z**3 * weighted_density(z**4), 0, 1)[0]
        return integrate(weighted_density, start, start + 1)[0]

    raw_vec = np.empty(n_lags)
    for lag in range(n_lags):
        raw_vec[lag] = integrate_side(start=lag, peak=lag)
        if lag > 0:
            raw_vec[lag] += integrate_side(start=lag - 1, peak=lag)

    # The first excluded lag has a rising weight on the final interval.
    # Beyond that interval every duration falls past the cutoff.
    tail = integrate_side(start=n_lags - 1, peak=n_lags)
    tail += integrate(density, n_lags, np.inf)[0]
    return raw_vec, tail


@pytest.mark.parametrize("last_lag", [2, 40])
def test_exponential_probabilities_including_small_tail(last_lag):
    delay, removed_mass = Delay.from_shifted_gamma(
        first_lag=0, mean=1, sd=1, last_lag=last_lag
    )
    raw_vec = np.array(
        [exp(-1)]
        + [exp(-(lag - 1)) * (1 - exp(-1)) ** 2 for lag in range(1, last_lag + 1)]
    )
    # The specification allows for cancellation in the gamma survival terms
    # at day 40. An absolute tolerance would hide a missing tail.
    np.testing.assert_allclose(
        delay.pmf_vec * (1 - removed_mass), raw_vec, rtol=1e-10, atol=0
    )
    assert removed_mass == pytest.approx(
        exp(-last_lag) * (1 - exp(-1)), rel=1e-10, abs=0
    )


@pytest.mark.parametrize("name", ["first_lag", "last_lag"])
@pytest.mark.parametrize(
    "value", [True, np.bool_(False), 1.0, 1.5, np.timedelta64(1, "ns")]
)
def test_shifted_gamma_requires_integer_lags(name, value):
    arguments = {"first_lag": 0, "mean": 2, "sd": 1, "last_lag": 3}
    arguments[name] = value
    with pytest.raises(TypeError, match=name):
        Delay.from_shifted_gamma(**arguments)


@pytest.mark.parametrize("name", ["mean", "sd"])
@pytest.mark.parametrize(
    "value", [True, np.bool_(True), "2", 2j, [2], np.timedelta64(1, "ns")]
)
def test_shifted_gamma_requires_real_moments(name, value):
    arguments = {"first_lag": 0, "mean": 2, "sd": 1, "last_lag": 3}
    arguments[name] = value
    with pytest.raises(TypeError, match=name):
        Delay.from_shifted_gamma(**arguments)


@pytest.mark.parametrize(
    ("name", "value"),
    [
        ("first_lag", -1),
        ("mean", 1),
        ("mean", 0.9),
        ("mean", np.inf),
        ("mean", np.nan),
        ("mean", 10**400),
        ("sd", 0),
        ("sd", -1),
        ("sd", np.inf),
        ("sd", np.nan),
    ],
)
def test_shifted_gamma_rejects_invalid_parameters(name, value):
    arguments = {"first_lag": 1, "mean": 2, "sd": 1, "last_lag": 3}
    arguments[name] = value
    with pytest.raises(ValueError, match=name):
        Delay.from_shifted_gamma(**arguments)


@pytest.mark.parametrize("sd", [1e-200, 1e200])
def test_unrepresentable_gamma_parameters(sd):
    with pytest.raises(ValueError, match="mean.*sd"):
        Delay.from_shifted_gamma(first_lag=0, mean=1, sd=sd, last_lag=3)


def test_shifted_gamma_rejects_underflow_of_retained_probability():
    with pytest.raises(ValueError, match="last_lag"):
        Delay.from_shifted_gamma(first_lag=0, mean=100, sd=1, last_lag=2)


def test_shifted_gamma_rejects_subnormal_retained_mass():
    # The retained totals straddle the smallest normal float64. Integrating
    # (2 - x) * dgamma(x, mean^2, scale=1/mean) on [1, 2] in R gives
    # about 1.1e-306 and 2.5e-310 respectively. Lag zero underflows.
    delay, _ = Delay.from_shifted_gamma(first_lag=0, mean=21.7, sd=1, last_lag=1)
    assert delay.compute_probability(lag=1) == 1.0
    with pytest.raises(ValueError, match="last_lag"):
        Delay.from_shifted_gamma(first_lag=0, mean=21.8, sd=1, last_lag=1)


# Both references use base R 4.5.2 integrate (abs.tol=1e-24, rel.tol=1e-12)
# with shape=mean^2 and scale=1/mean. Allow 1e-9 relative error for
# integration and rounding at day boundaries.
def test_narrow_gamma_upper_tail_at_shape_10000() -> None:
    # Integrate (x - 108) * dgamma(x, ...) over [108, 109], then add
    # pgamma(109, ..., lower.tail=FALSE). An absolute tolerance could hide zero.
    _, removed_mass = Delay.from_shifted_gamma(
        first_lag=0, mean=100, sd=1, last_lag=108
    )
    assert removed_mass == pytest.approx(4.070577584013e-16, rel=1e-9, abs=0)


def test_narrow_gamma_lower_tail_through_day_2999() -> None:
    # Average pgamma(3000 - u, ...) over u in [0, 1] for the retained mass.
    # Integrate (1 - abs(x - 2998)) * dgamma(x, ...) over [2997, 2999],
    # splitting at 2998, then divide by that mass to condition on the cutoff.
    delay, removed_mass = Delay.from_shifted_gamma(
        first_lag=0, mean=3004.6, sd=1, last_lag=2999
    )
    # Only the subtraction near one needs a float64 rounding allowance.
    assert 1 - removed_mass == pytest.approx(
        4.166414267672e-7, rel=1e-9, abs=np.finfo(float).eps
    )
    assert delay.compute_probability(lag=2998) == pytest.approx(
        0.004233550631654, rel=1e-9, abs=0
    )


def test_narrow_gamma_mass_at_and_before_cutoff():
    # Base R integrate with abs.tol=1e-22 on each side of lag 9, using
    # (1 - abs(x - 9)) * dgamma(x, (mean/sd)^2, scale=sd^2/mean).
    # Allow for rounding the day boundary in units of 0.001 days and
    # for one unit of roundoff when recovering mass from the tail.
    arguments = {"first_lag": 0, "mean": 10.0046, "sd": 0.001}
    expected = 4.22008549585e-10
    delay, _ = Delay.from_shifted_gamma(**arguments, last_lag=11)
    assert delay.compute_probability(lag=9) == pytest.approx(expected, rel=1e-9, abs=0)
    _, tail = Delay.from_shifted_gamma(**arguments, last_lag=9)
    assert 1 - tail == pytest.approx(expected, abs=np.finfo(float).eps)


def test_narrow_gamma_conditioned_on_lower_tail():
    # Same R integration as above at lags 9994 through 9999. Earlier
    # lags together contribute less than 1e-26. Allow 1e-9 relative for
    # quadrature and rounding near day 10000, plus roundoff at one.
    delay, tail = Delay.from_shifted_gamma(
        first_lag=0, mean=10004.6, sd=1, last_lag=9999
    )
    assert 1 - tail == pytest.approx(
        4.20212353582e-7, rel=1e-9, abs=np.finfo(float).eps
    )
    assert delay.compute_probability(lag=9998) == pytest.approx(
        0.00426043329358, rel=1e-9, abs=0
    )


def test_narrow_gamma_keeps_small_tail_including_last_interval():
    # Base R integrate of (x - 10014) * dgamma(x, mean^2, scale=1/mean)
    # over [10014, 10015], plus pgamma at 10015 with lower.tail=FALSE.
    # Allow the same relative rounding error as in the lower tail.
    _, tail = Delay.from_shifted_gamma(first_lag=0, mean=10004.6, sd=1, last_lag=10014)
    assert tail == pytest.approx(2.92223233597e-22, rel=1e-9, abs=0)


def test_exponential_masses_near_underflow_stay_nonnegative():
    # The survival functions for shape 1 and shape 2 can underflow on
    # different days. Lag 717 still has about 12 significant digits.
    delay, tail = Delay.from_shifted_gamma(first_lag=0, mean=1, sd=1, last_lag=717)
    expected = exp(-716) * (1 - exp(-1)) ** 2
    assert delay.compute_probability(lag=717) == pytest.approx(
        expected, rel=1e-10, abs=0
    )
    assert tail == pytest.approx(exp(-717) * (1 - exp(-1)), rel=1e-10, abs=0)


def test_small_retained_mass_is_computed_directly():
    # With a narrow duration, the tail can round to one while both
    # retained masses are representable. Truncating later must agree.
    arguments = {"first_lag": 0, "mean": 10, "sd": 1}
    short, tail = Delay.from_shifted_gamma(**arguments, last_lag=1)
    full, _ = Delay.from_shifted_gamma(**arguments, last_lag=20)
    truncated, _ = full.truncate(last_lag=1)
    assert tail == 1.0
    assert np.all(short.pmf_vec > 0)
    # Allow rounding in both normalizations.
    np.testing.assert_allclose(short.pmf_vec, truncated.pmf_vec, rtol=1e-15, atol=0)


@pytest.mark.slow
def test_shifted_gamma_against_simulated_calendar_days():
    rng = np.random.default_rng(42)
    n_draws = 2_000_000
    for first_lag, mean, sd, last_lag, _, _ in _EXAMPLES:
        delay, removed_mass = Delay.from_shifted_gamma(
            first_lag=first_lag, mean=mean, sd=sd, last_lag=last_lag
        )
        start_vec = rng.uniform(size=n_draws)
        duration_vec = rng.gamma(
            shape=((mean - first_lag) / sd) ** 2,
            scale=sd**2 / (mean - first_lag),
            size=n_draws,
        )
        lag_vec = np.floor(start_vec + first_lag + duration_vec).astype(int)
        counts_vec = np.bincount(lag_vec, minlength=last_lag + 1)[
            first_lag : last_lag + 1
        ]
        n_retained = counts_vec.sum()
        # Four binomial standard errors per comparison, allowing for the
        # 42 comparisons specified across the four examples.
        for observed_vec, expected_vec, total in [
            (counts_vec, delay.pmf_vec * (1 - removed_mass), n_draws),
            (counts_vec, delay.pmf_vec, n_retained),
            (np.array([n_draws - n_retained]), np.array([removed_mass]), n_draws),
        ]:
            error_vec = np.sqrt(expected_vec * (1 - expected_vec) / total)
            assert np.all(np.abs(observed_vec / total - expected_vec) <= 4 * error_vec)
