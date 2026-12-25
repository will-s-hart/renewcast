"""Require full line coverage for the likelihood and risk modules."""

import subprocess
import sys
from pathlib import Path


def main() -> int:
    """Report line coverage for each required module that exists."""
    failed = False
    for module in ("likelihood", "risk"):
        path = Path("src/renewcast") / f"{module}.py"
        if path.is_file():
            result = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "coverage",
                    "report",
                    "--fail-under=100",
                    path.as_posix(),
                ],
                check=False,
            )
            failed |= result.returncode != 0
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
