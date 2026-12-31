import os
import subprocess
import sys
from pathlib import Path

import pytest


def test_epiestim_reference():
    inputs = os.environ.get("RENEWCAST_EPIESTIM_INPUTS")
    if inputs is None:
        pytest.skip("Set RENEWCAST_EPIESTIM_INPUTS as described in docs/estimation.md")

    inputs_dir = Path(inputs)
    missing = [
        name
        for dataset in ("Flu1918", "Measles1861")
        for name in (f"{dataset}-counts.txt", f"{dataset}-weights.txt")
        if not (inputs_dir / name).is_file()
    ]
    if missing:
        missing_files = ", ".join(missing)
        pytest.fail(
            f"RENEWCAST_EPIESTIM_INPUTS directory {inputs_dir} is missing {missing_files}"
        )

    # Exercise the same offline comparison used by the manual command.
    script = Path(__file__).resolve().parents[1] / "scripts" / "compare_epiestim.py"
    subprocess.run([sys.executable, str(script), str(inputs_dir)], check=True)
