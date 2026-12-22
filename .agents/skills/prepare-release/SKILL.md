---
name: prepare-release
description: Prepare a renewcast release for the maintainer to approve, including validation, version, changelog and release notes. Use when a milestone is complete or a release is requested.
---

# Prepare a release

You prepare it. Only the maintainer publishes, by merging your pull request.

1. Confirm that every exit criterion for the release passes on the latest `main`. Run the `validate` skill in full.
2. Check that no open issue is labeled `bug` and `release-blocker`.
3. Install the built package in a clean environment using pip, not pixi. Run the README examples there.
4. Open a pull request with the label `hold` that:
   - raises the version in `pyproject.toml`, to a form such as `0.1.0` or `0.1.0a1`;
   - updates `CHANGELOG.md` for users under the heading `## <version>`: what is new, what changed, what they must do about it, and the known limitations. This text becomes the release notes;
   - updates `docs/validation.md`.
5. Start its description with what the maintainer needs to decide: the exit criteria and their results, anything that failed or was not checked, and the known limitations. Say that merging publishes to PyPI at once and that a version number can't be reused.
6. Label the release issue `needs-decision` and link the pull request. Never remove `hold`.

The maintainer's merge does the rest: it publishes to PyPI, then creates the tag and the GitHub release. Never raise the version in any other pull request.
