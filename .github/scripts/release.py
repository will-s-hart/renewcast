"""Decide whether a push to main is a release, and extract its notes.

release.py version BEFORE  print the version to release, or nothing if it isn't a release
release.py notes           print the changelog section for the current version
release.py check           fail if the current version can't be released as it stands
"""

import re
import subprocess
import sys
import tomllib
from pathlib import Path

VERSION = re.compile(r"(\d+)\.(\d+)\.(\d+)(?:(a|b|rc)(\d+))?")
UNRELEASED = "0.0.0"


def sort_key(version: str) -> tuple[int, int, int, str, int]:
    """Order versions, with a final release after its pre-releases."""
    match = VERSION.fullmatch(version)
    if not match:
        raise ValueError(f"version {version!r} is not like 1.2.3 or 1.2.3a1")
    major, minor, patch, stage, number = match.groups()
    return int(major), int(minor), int(patch), stage or "z", int(number or 0)


def notes(changelog: str, version: str) -> str:
    """Return the text under the heading "## VERSION", which must not be empty."""
    sections = re.split(r"^## +(.+?) *$", changelog, flags=re.MULTILINE)
    text = (
        dict(zip(sections[1::2], sections[2::2], strict=True)).get(version, "").strip()
    )
    if not text:
        raise ValueError(f"CHANGELOG.md has no text under the heading '## {version}'")
    return text


def version_to_release(before: str, after: str, changelog: str) -> str | None:
    """Return the new version if it went up. Any other change is not a release."""
    if sort_key(after) <= sort_key(before):
        return None
    notes(changelog, after)
    return after


def read_version(pyproject: str) -> str:
    """Return the package version in the text of pyproject.toml."""
    return tomllib.loads(pyproject)["project"]["version"]


def main(arguments: list[str]) -> None:
    """Run one of the commands listed at the top of this file."""
    version = read_version(Path("pyproject.toml").read_text(encoding="utf-8"))
    changelog = Path("CHANGELOG.md").read_text(encoding="utf-8")
    match arguments:
        case ["version", commit]:
            old = subprocess.run(
                ["git", "show", f"{commit}:pyproject.toml"],
                check=True,
                capture_output=True,
                encoding="utf-8",
            ).stdout
            print(version_to_release(read_version(old), version, changelog) or "")
        case ["notes"]:
            print(notes(changelog, version))
        case ["check"]:
            sort_key(version)
            if version != UNRELEASED:
                notes(changelog, version)
        case _:
            sys.exit(__doc__)


if __name__ == "__main__":
    main(sys.argv[1:])
