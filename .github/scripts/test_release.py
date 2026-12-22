"""Tests for release.py. Run with: python3 .github/scripts/test_release.py."""

import unittest
from itertools import pairwise

from release import notes, sort_key, version_to_release

CHANGELOG = """# Changelog

## Unreleased

## 0.1.0

First release.

### Limitations

- One.

## 0.1.0a1

Alpha.

## 0.0.2
"""


class ReleaseTest(unittest.TestCase):
    """What counts as a release, and what its notes are."""

    def test_order(self) -> None:
        """Pre-releases come before the final version, and numbers aren't text."""
        ordered = [
            "0.0.0",
            "0.0.9",
            "0.0.10",
            "0.1.0a1",
            "0.1.0a2",
            "0.1.0b1",
            "0.1.0rc1",
            "0.1.0",
        ]
        for lower, higher in pairwise(ordered):
            self.assertLess(sort_key(lower), sort_key(higher))

    def test_only_a_higher_version_is_a_release(self) -> None:
        """An unchanged or lower version, such as after a revert, isn't released."""
        self.assertEqual(version_to_release("0.0.0", "0.1.0a1", CHANGELOG), "0.1.0a1")
        self.assertEqual(version_to_release("0.1.0a1", "0.1.0", CHANGELOG), "0.1.0")
        self.assertIsNone(version_to_release("0.1.0", "0.1.0", CHANGELOG))
        self.assertIsNone(version_to_release("0.1.0", "0.0.0", CHANGELOG))

    def test_notes_are_the_whole_section(self) -> None:
        """Notes keep their subheadings and stop at the next version."""
        self.assertEqual(
            notes(CHANGELOG, "0.1.0"), "First release.\n\n### Limitations\n\n- One."
        )

    def test_missing_or_empty_notes_stop_a_release(self) -> None:
        """A version needs text in the changelog."""
        for version in ["0.0.1", "0.0.2"]:
            with self.assertRaisesRegex(ValueError, "CHANGELOG"):
                version_to_release("0.0.0", version, CHANGELOG)

    def test_unusual_versions_are_refused(self) -> None:
        """Only plain versions and a, b or rc pre-releases are allowed."""
        for version in ["1.0", "v1.0.0", "1.0.0.dev1", "1.0.0; echo"]:
            with self.assertRaises(ValueError):
                sort_key(version)


if __name__ == "__main__":
    unittest.main()
