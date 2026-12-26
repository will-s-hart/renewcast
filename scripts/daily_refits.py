"""Reproduce the daily Poisson refit experiment in decision 4."""

from __future__ import annotations

import argparse
import ctypes
import json
import math
from importlib.metadata import version
from pathlib import Path
from platform import python_version
from statistics import NormalDist
from time import perf_counter
from typing import Literal

import arviz_stats as stats
import numpy as np
import nutpie
import pymc as pm
import pytensor.tensor as pt
from numba.core import event
from numpy.typing import NDArray
from nutpie.compile_pymc import CompiledPyMCModel

from renewcast import Delay, LognormalPrior
from renewcast.likelihood import build_poisson_log_likelihood

_Mode = Literal["fresh", "growing", "padded"]
_MODES = ("fresh", "growing", "padded")
_CHANGE_DAY = 7
_LAST_DAY = 70
_SERIAL_INTERVAL = Delay(first_lag=2, pmf_vec=[0.4, 0.6])
_PRIOR = LognormalPrior(median=1, percentile_2_5=0.2)
_LOG_MEAN = math.log(_PRIOR.median)
_LOG_SD = (math.log(_PRIOR.percentile_2_5) - _LOG_MEAN) / NormalDist().inv_cdf(0.025)
_SEED_OFFSET = {"fresh": 1000, "growing": 2000, "padded": 3000}


def _simulate_series() -> NDArray[np.float64]:
    # Keep the exact series and draw order from the first decision 4 experiment.
    rng = np.random.default_rng(42)
    onset_counts_vec = np.zeros(_LAST_DAY + 1)
    onset_counts_vec[0] = 20
    for day in range(2, len(onset_counts_vec)):
        infectiousness = 0.4 * onset_counts_vec[day - 2]
        if day >= 3:
            infectiousness += 0.6 * onset_counts_vec[day - 3]
        onset_counts_vec[day] = rng.poisson(infectiousness)
    return onset_counts_vec


def _data(
    *, prefix_vec: NDArray[np.float64], mode: _Mode
) -> dict[str, NDArray[np.float64] | NDArray[np.bool_]]:
    if mode == "padded":
        n_days = len(prefix_vec)
        return {
            "onset_counts_vec": np.pad(prefix_vec, (0, _LAST_DAY + 1 - n_days)),
            "observed_vec": np.arange(_LAST_DAY + 1) < n_days,
        }
    return {"onset_counts_vec": prefix_vec}


def _build_model(
    *, prefix_vec: NDArray[np.float64], mode: _Mode, n_periods: int
) -> pm.Model:
    data = _data(prefix_vec=prefix_vec, mode=mode)
    with pm.Model() as model:
        reproduction_number_vec = pm.LogNormal(
            "reproduction_number", mu=_LOG_MEAN, sigma=_LOG_SD, shape=n_periods
        )
        if mode == "fresh":
            n_days = len(prefix_vec)
        else:
            observations_vec = pt.as_tensor_variable(
                pm.Data("onset_counts_vec", data["onset_counts_vec"])
            )
            n_days = observations_vec.shape[0]

        if n_periods == 1:
            daily_reproduction_number_vec = pt.full(
                (n_days,), reproduction_number_vec[0]
            )
        else:
            daily_reproduction_number_vec = pt.where(
                pt.arange(n_days) < _CHANGE_DAY,
                reproduction_number_vec[0],
                reproduction_number_vec[1],
            )

        if mode == "fresh":
            log_likelihood = build_poisson_log_likelihood(
                onset_counts_vec=prefix_vec,
                reproduction_number_vec=daily_reproduction_number_vec,
                timing="serial_interval",
                serial_interval=_SERIAL_INTERVAL,
            )
        else:
            # Keep the lag calculation inside both experimental graphs.
            extended_counts_vec = pt.concatenate([pt.zeros(3), observations_vec])
            infectiousness_vec = (
                0.4 * extended_counts_vec[1:-2] + 0.6 * extended_counts_vec[:-3]
            )
            expected_onsets_vec = (daily_reproduction_number_vec * infectiousness_vec)[
                1:
            ]
            counts_vec = observations_vec[1:]
            # Avoid log(0) and an undefined derivative at structural zeros.
            log_mean_vec = pt.log(pt.where(counts_vec > 0, expected_onsets_vec, 1.0))
            log_probability_vec = (
                counts_vec * log_mean_vec
                - expected_onsets_vec
                - pt.gammaln(counts_vec + 1)
            )
            if mode == "padded":
                observed_vec = pt.as_tensor_variable(
                    pm.Data("observed_vec", data["observed_vec"])
                )
                log_probability_vec = pt.where(observed_vec[1:], log_probability_vec, 0)
            log_likelihood = log_probability_vec.sum()
        pm.Potential("onsets", log_likelihood)
    return model


def _compile(
    *, prefix_vec: NDArray[np.float64], mode: _Mode, n_periods: int
) -> CompiledPyMCModel:
    model = _build_model(prefix_vec=prefix_vec, mode=mode, n_periods=n_periods)
    compiled = nutpie.compile_pymc_model(model, backend="numba", freeze_model=False)
    assert isinstance(compiled, CompiledPyMCModel)
    return compiled


def _check_fixed_likelihood(
    *,
    compiled: CompiledPyMCModel,
    prefix_vec: NDArray[np.float64],
    reproduction_number_vec: NDArray[np.float64],
) -> float:
    # Call the same Numba log-density callback and data pointers used by nutpie.
    log_reproduction_number_vec = np.log(reproduction_number_vec)
    gradient_vec = np.empty_like(log_reproduction_number_vec)
    joint_log_density = ctypes.c_double()
    pointer_type = ctypes.POINTER(ctypes.c_double)
    status = compiled.compiled_logp_func.ctypes(
        len(reproduction_number_vec),
        log_reproduction_number_vec.ctypes.data_as(pointer_type),
        gradient_vec.ctypes.data_as(pointer_type),
        ctypes.byref(joint_log_density),
        compiled.user_data.ctypes.data,
    )
    assert status == 0, status

    # The lognormal prior with the transform Jacobian is normal on log R.
    log_prior = sum(
        -0.5 * ((log_reproduction_number - _LOG_MEAN) / _LOG_SD) ** 2
        - math.log(_LOG_SD * math.sqrt(2 * math.pi))
        for log_reproduction_number in log_reproduction_number_vec
    )
    log_likelihood = joint_log_density.value - log_prior

    # Independently sum scalar Poisson log probabilities over observed days.
    expected_log_likelihood = 0.0
    for day in range(2, len(prefix_vec)):
        infectiousness = 0.4 * prefix_vec[day - 2]
        if day >= 3:
            infectiousness += 0.6 * prefix_vec[day - 3]
        reproduction_number = reproduction_number_vec[0 if day < _CHANGE_DAY else -1]
        expected_onsets = reproduction_number * infectiousness
        count = prefix_vec[day]
        expected_log_likelihood -= expected_onsets + math.lgamma(count + 1)
        if count > 0:
            expected_log_likelihood += count * math.log(expected_onsets)
    # The compiler and scalar sum use different operation orders.
    np.testing.assert_allclose(
        log_likelihood, expected_log_likelihood, atol=1e-10, rtol=0
    )
    return abs(log_likelihood - expected_log_likelihood)


def _check_trailing_zero(*, mode: _Mode) -> list[float]:
    # The second prefix adds a real zero whose mean is 0.48.
    shorter_vec = np.array([1.0, 0.0, 0.0])
    longer_vec = np.append(shorter_vec, 0)
    compiled = _compile(prefix_vec=shorter_vec, mode=mode, n_periods=1)
    errors = []
    for prefix_vec in (shorter_vec, longer_vec):
        if prefix_vec is shorter_vec:
            current = compiled
        elif mode == "fresh":
            current = _compile(prefix_vec=prefix_vec, mode=mode, n_periods=1)
        else:
            current = compiled.with_data(**_data(prefix_vec=prefix_vec, mode=mode))
        errors.append(
            _check_fixed_likelihood(
                compiled=current,
                prefix_vec=prefix_vec,
                reproduction_number_vec=np.array([0.8]),
            )
        )
    return errors


def _run(*, mode: _Mode, n_periods: int, output: Path) -> None:
    versions = {
        package: version(package)
        for package in (
            "pymc",
            "nutpie",
            "pytensor",
            "numba",
            "numpy",
            "arviz-stats",
            "scipy",
        )
    }
    versions["python"] = python_version()
    onset_counts_vec = _simulate_series()
    fixed_reproduction_number_vec = np.array([0.8, 1.25][:n_periods])
    compiled = None
    n_compilations = 0
    n_reused = 0
    n_later_events = 0
    elapsed = 0.0
    first_fit_seconds = 0.0
    errors = []
    rows = []
    for last_data_day in range(11, _LAST_DAY + 1):
        start = perf_counter()
        prefix_vec = onset_counts_vec[: last_data_day + 1]
        needs_compile = compiled is None or mode == "fresh"
        if needs_compile:
            compiled = _compile(prefix_vec=prefix_vec, mode=mode, n_periods=n_periods)
            n_compilations += 1
        assert compiled is not None

        seed = _SEED_OFFSET[mode] + (n_periods - 1) * 10_000 + last_data_day
        with event.install_recorder("numba:compile") as recorder:
            current = compiled
            if not needs_compile:
                current = compiled.with_data(**_data(prefix_vec=prefix_vec, mode=mode))
                assert current.compiled_logp_func is compiled.compiled_logp_func
                assert current.compiled_expand_func is compiled.compiled_expand_func
                n_reused += 1
            fit = nutpie.sample(
                current,
                chains=4,
                cores=4,
                tune=1000,
                draws=4000,
                seed=seed,
                progress_bar=False,
                save_warmup=False,
            )
        elapsed += perf_counter() - start
        if last_data_day == 11:
            first_fit_seconds = elapsed
        else:
            n_later_events += sum(record.is_start for _, record in recorder.buffer)
        errors.append(
            _check_fixed_likelihood(
                compiled=current,
                prefix_vec=prefix_vec,
                reproduction_number_vec=fixed_reproduction_number_vec,
            )
        )

        assert fit.posterior["reproduction_number"].shape == (4, 4000, n_periods)
        divergences = int(fit.sample_stats["diverging"].sum())
        for period in range(n_periods):
            draws_mat = fit.posterior["reproduction_number"].values[:, :, period]
            rows.append(
                {
                    "last_data_day": last_data_day,
                    "period": period + 1,
                    "seed": seed,
                    "mean": float(draws_mat.mean()),
                    "sd": float(draws_mat.std(ddof=1)),
                    "mean_mcse": float(stats.mcse(draws_mat, method="mean")),
                    "sd_mcse": float(stats.mcse(draws_mat, method="sd")),
                    "rhat": float(stats.rhat(draws_mat)),
                    "bulk_ess": float(stats.ess(draws_mat, method="bulk")),
                    "divergences": divergences,
                }
            )
        if last_data_day % 10 == 0:
            print(
                f"{n_periods} periods, {mode}, day {last_data_day}: {elapsed:.1f} s",
                flush=True,
            )

    errors.extend(_check_trailing_zero(mode=mode))
    result = {
        "versions": versions,
        "mode": mode,
        "n_periods": n_periods,
        "n_compilations": n_compilations,
        "n_reused": n_reused,
        "n_later_events": n_later_events,
        "first_fit_seconds": first_fit_seconds,
        "all_fits_seconds": elapsed,
        "max_likelihood_error": max(errors),
        "rows": rows,
    }
    output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


def _compare(*, directory: Path) -> None:
    for n_periods in (1, 2):
        fresh = json.loads((directory / f"{n_periods}-fresh.json").read_text())
        for mode in _MODES:
            result = json.loads((directory / f"{n_periods}-{mode}.json").read_text())
            rows = result.pop("rows")
            assert len(rows) == 60 * n_periods
            print(json.dumps(result))
            print(
                "max R-hat, min bulk ESS, divergences",
                max(row["rhat"] for row in rows),
                min(row["bulk_ess"] for row in rows),
                sum(row["divergences"] for row in rows if row["period"] == 1),
            )
            if mode == "fresh":
                continue
            for period in range(1, n_periods + 1):
                for summary in ("mean", "sd"):
                    comparisons = []
                    for baseline, row in zip(fresh["rows"], rows, strict=True):
                        assert baseline["last_data_day"] == row["last_data_day"]
                        assert baseline["period"] == row["period"]
                        if row["period"] != period:
                            continue
                        difference = abs(row[summary] - baseline[summary])
                        mcse = math.hypot(
                            row[f"{summary}_mcse"], baseline[f"{summary}_mcse"]
                        )
                        comparisons.append(
                            (difference / mcse, row["last_data_day"], difference)
                        )
                    print(
                        f"period {period} {summary}: worst (gap, day, difference)",
                        max(comparisons),
                        "flags",
                        [comparison for comparison in comparisons if comparison[0] > 4],
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_subparsers(dest="action", required=True)
    run_parser = actions.add_parser("run")
    run_parser.add_argument("mode", choices=_MODES)
    run_parser.add_argument("n_periods", type=int, choices=(1, 2))
    run_parser.add_argument("output", type=Path)
    compare_parser = actions.add_parser("compare")
    compare_parser.add_argument("directory", type=Path)
    arguments = parser.parse_args()
    if arguments.action == "run":
        _run(
            mode=arguments.mode, n_periods=arguments.n_periods, output=arguments.output
        )
    else:
        _compare(directory=arguments.directory)
