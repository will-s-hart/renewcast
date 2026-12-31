"""Check the windowed estimates against the saved EpiEstim 2.2-5 summaries."""

import argparse
import csv
from pathlib import Path
from statistics import median
from timeit import repeat

import numpy as np
import xarray as xr

from renewcast import Delay, GammaPrior, fit_windowed_reproduction_number


def main() -> None:
    """Read the two input series exported as described in docs/estimation.md."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    inputs = parser.parse_args().inputs
    _compare(
        inputs=inputs,
        dataset="Flu1918",
        first_lag=1,
        last_lag=11,
        starts=range(1, 86),
        first_count=42,
        first_infectiousness=30.199,
    )
    _compare(
        inputs=inputs,
        dataset="Measles1861",
        first_lag=4,
        last_lag=37,
        starts=range(16, 42),
        first_count=23,
        first_infectiousness=2.58639,
    )


def _compare(
    *,
    inputs: Path,
    dataset: str,
    first_lag: int,
    last_lag: int,
    starts: range,
    first_count: int,
    first_infectiousness: float,
) -> None:
    onset_counts_vec = np.loadtxt(inputs / f"{dataset}-counts.txt")
    weights_vec = np.loadtxt(inputs / f"{dataset}-weights.txt")
    windows = [(day, day + 6) for day in starts]
    # The final window ends on the final day of the full onset series.
    np.testing.assert_equal(
        onset_counts_vec.shape, (windows[-1][1] + 1,), err_msg=f"{dataset} counts"
    )
    np.testing.assert_equal(
        weights_vec.shape, (last_lag + 1,), err_msg=f"{dataset} weights"
    )
    np.testing.assert_array_equal(weights_vec[:first_lag], 0)
    serial_interval = Delay(first_lag=first_lag, pmf_vec=weights_vec[first_lag:])
    prior = GammaPrior(mean=5, sd=5)

    def estimate() -> xr.Dataset:
        return fit_windowed_reproduction_number(
            onset_counts_vec=onset_counts_vec,
            serial_interval=serial_interval,
            windows=windows,
            prior=prior,
        )

    estimates_ds = estimate().isel(group=0)
    reference = Path(__file__).resolve().parents[1] / "tests" / "reference"
    with (reference / f"{dataset}.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    for endpoint in ("start_day", "end_day"):
        np.testing.assert_array_equal(
            estimates_ds[endpoint],
            [int(row[endpoint]) - 1 for row in rows],
            err_msg=f"{dataset} {endpoint}",
        )
    np.testing.assert_equal(estimates_ds.window_onset_count[0].item(), first_count)
    # Allow rounding in the first seven daily lag sums.
    np.testing.assert_allclose(
        estimates_ds.window_infectiousness[0], first_infectiousness, rtol=1e-15
    )
    max_error = 0.0
    for name in ("mean", "sd", "percentile_2_5", "percentile_97_5"):
        expected_vec = np.array(
            [float(row[f"reproduction_number_{name}"]) for row in rows]
        )
        actual_vec = estimates_ds[name].values
        # Eight-place CSV rounding plus 1e-11 for sums and gamma quantiles.
        np.testing.assert_allclose(
            actual_vec, expected_vec, rtol=0, atol=5.01e-9, err_msg=f"{dataset} {name}"
        )
        max_error = max(max_error, float(np.max(np.abs(actual_vec - expected_vec))))
    seconds = median(repeat(estimate, number=1, repeat=101))
    print(
        f"{dataset}  {len(rows)} windows  max absolute error {max_error:.8g}  "
        f"median {seconds * 1000:.3f} ms"
    )


if __name__ == "__main__":
    main()
