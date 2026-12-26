import subprocess
import sys
from dataclasses import FrozenInstanceError, replace

import numpy as np
import pytest

from renewcast import ConstantReproductionNumber, Delay, LognormalPrior, Model


@pytest.fixture
def reproduction_number_model():
    return ConstantReproductionNumber(
        prior=LognormalPrior(median=1.0, percentile_2_5=0.2)
    )


@pytest.fixture
def symptom_onset_model(reproduction_number_model):
    return Model(
        reproduction_number_model=reproduction_number_model,
        timing="symptom_onset",
        incubation_period=Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
        onset_to_transmission=Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
    )


def test_symptom_onset_model(symptom_onset_model, reproduction_number_model):
    assert symptom_onset_model.transmission_variation == "none"
    assert symptom_onset_model.reporting_probability == 1.0
    assert symptom_onset_model.reproduction_number_model is reproduction_number_model
    assert reproduction_number_model.prior.median == 1.0
    assert reproduction_number_model.prior.percentile_2_5 == 0.2
    assert symptom_onset_model.serial_interval is None

    onset_to_transmission, incubation_period = symptom_onset_model._timing_delays
    assert incubation_period is symptom_onset_model.incubation_period
    assert incubation_period.first_lag == 1
    np.testing.assert_array_equal(incubation_period.pmf_vec, [0.25, 0.75])
    assert onset_to_transmission is symptom_onset_model.onset_to_transmission
    assert onset_to_transmission.first_lag == 0
    np.testing.assert_array_equal(onset_to_transmission.pmf_vec, [0.5, 0.5])

    with pytest.raises(FrozenInstanceError):
        symptom_onset_model.reporting_probability = 0.5


@pytest.mark.parametrize(
    ("first_lag", "pmf_vec"),
    [(2, [0.4, 0.6]), (1, [0, 0.4, 0.6])],
)
def test_serial_interval_model(reproduction_number_model, first_lag, pmf_vec):
    serial_interval = Delay(first_lag=first_lag, pmf_vec=pmf_vec)
    model = Model(
        reproduction_number_model=reproduction_number_model,
        timing="serial_interval",
        serial_interval=serial_interval,
        transmission_variation="none",
        reporting_probability=1.0,
    )
    assert model.transmission_variation == "none"
    assert model.reporting_probability == 1.0
    assert model.reproduction_number_model is reproduction_number_model
    assert model.serial_interval is serial_interval
    assert model.incubation_period is None
    assert model.onset_to_transmission is None

    onset_to_transmission, incubation_period = model._timing_delays
    assert incubation_period.first_lag == 0
    np.testing.assert_array_equal(incubation_period.pmf_vec, [1])
    assert onset_to_transmission is serial_interval
    assert onset_to_transmission.first_lag == first_lag
    np.testing.assert_array_equal(onset_to_transmission.pmf_vec, pmf_vec)


def test_later_symptom_onset_delays(symptom_onset_model):
    model = replace(
        symptom_onset_model,
        incubation_period=Delay(first_lag=2, pmf_vec=[1]),
        onset_to_transmission=Delay(first_lag=1, pmf_vec=[1]),
    )
    onset_to_transmission, incubation_period = model._timing_delays
    assert incubation_period.first_lag == 2
    assert onset_to_transmission.first_lag == 1


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("incubation_period", Delay(first_lag=0, pmf_vec=[1])),
        ("onset_to_transmission", Delay(first_lag=-1, pmf_vec=[1])),
        ("incubation_period", None),
        ("onset_to_transmission", None),
        ("incubation_period", [1]),
        ("serial_interval", Delay(first_lag=1, pmf_vec=[1])),
        ("timing", "generation_time"),
        ("timing", np.array(["serial_interval"])),
        ("transmission_variation", "day"),
        ("transmission_variation", np.array(["none"])),
        ("reporting_probability", 0.8),
        ("reporting_probability", float("nan")),
        ("reporting_probability", "1.0"),
    ],
)
def test_invalid_symptom_onset_model(symptom_onset_model, field, value):
    with pytest.raises(ValueError, match=field):
        replace(symptom_onset_model, **{field: value})


@pytest.mark.parametrize(
    "delays",
    [
        {},
        {"serial_interval": Delay(first_lag=0, pmf_vec=[1])},
        {"serial_interval": [1]},
        {
            "serial_interval": Delay(first_lag=1, pmf_vec=[1]),
            "incubation_period": Delay(first_lag=1, pmf_vec=[1]),
        },
        {
            "serial_interval": Delay(first_lag=1, pmf_vec=[1]),
            "onset_to_transmission": Delay(first_lag=0, pmf_vec=[1]),
        },
    ],
)
def test_invalid_serial_interval_model(reproduction_number_model, delays):
    with pytest.raises(ValueError, match="serial_interval"):
        Model(
            reproduction_number_model=reproduction_number_model,
            timing="serial_interval",
            **delays,
        )


@pytest.mark.parametrize(
    ("median", "percentile_2_5"),
    [
        (float("inf"), 0.2),
        (float("nan"), 0.2),
        (1.0, float("-inf")),
        (1.0, float("nan")),
        (1.0, 0),
        (1.0, -0.2),
        (1.0, 1.0),
        (1.0, 2.0),
    ],
)
def test_invalid_lognormal_prior(median, percentile_2_5):
    with pytest.raises(ValueError, match="percentile_2_5.*median"):
        LognormalPrior(median=median, percentile_2_5=percentile_2_5)


def test_constant_reproduction_number_requires_lognormal_prior():
    with pytest.raises(TypeError, match="prior"):
        ConstantReproductionNumber(prior=None)  # ty: ignore[invalid-argument-type]


def test_reproduction_number_model_must_be_constant_or_callable(symptom_onset_model):
    with pytest.raises(TypeError, match="reproduction_number_model"):
        replace(symptom_onset_model, reproduction_number_model=None)


def test_construct_model_rejects_bare_constant_reproduction_number():
    with pytest.raises(
        TypeError,
        match=r"reproduction_number_model.*ConstantReproductionNumber\(prior=\.\.\.\)",
    ):
        Model(
            reproduction_number_model=ConstantReproductionNumber,  # ty: ignore[invalid-argument-type]
            timing="serial_interval",
            serial_interval=Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
        )


def test_replace_model_rejects_bare_constant_reproduction_number(symptom_onset_model):
    with pytest.raises(
        TypeError,
        match=r"reproduction_number_model.*ConstantReproductionNumber\(prior=\.\.\.\)",
    ):
        replace(
            symptom_onset_model, reproduction_number_model=ConstantReproductionNumber
        )


def test_replace_with_custom_reproduction_number_model(
    symptom_onset_model, reproduction_number_model
):
    def build_reproduction_number(*, n_groups, n_days):
        pytest.fail("Construction must not call the custom R model.")

    custom_model = replace(
        symptom_onset_model, reproduction_number_model=build_reproduction_number
    )

    assert custom_model.reproduction_number_model is build_reproduction_number
    assert symptom_onset_model.reproduction_number_model is reproduction_number_model
    assert custom_model.incubation_period is symptom_onset_model.incubation_period
    assert (
        custom_model.onset_to_transmission is symptom_onset_model.onset_to_transmission
    )


def test_construct_models_without_inference_imports():
    subprocess.run(
        [
            sys.executable,
            "-c",
            """
import sys

import renewcast

reproduction_number_model = renewcast.ConstantReproductionNumber(
    prior=renewcast.LognormalPrior(median=1.0, percentile_2_5=0.2)
)
renewcast.Model(
    reproduction_number_model=reproduction_number_model,
    timing="symptom_onset",
    incubation_period=renewcast.Delay(first_lag=1, pmf_vec=[0.25, 0.75]),
    onset_to_transmission=renewcast.Delay(first_lag=0, pmf_vec=[0.5, 0.5]),
)
renewcast.Model(
    reproduction_number_model=reproduction_number_model,
    timing="serial_interval",
    serial_interval=renewcast.Delay(first_lag=2, pmf_vec=[0.4, 0.6]),
)
assert not {"pymc", "pytensor", "nutpie"}.intersection(sys.modules)
""",
        ],
        check=True,
    )
