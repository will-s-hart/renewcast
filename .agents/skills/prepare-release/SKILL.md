---
name: prepare-release
description: Prepare a renewcast release for the maintainer to approve, including validation, version, changelog and release notes. Use when a milestone is complete or a release is requested.
---

# Prepare a release

You prepare it. Only the maintainer publishes.

1. Confirm that every exit criterion for the release passes on the latest `main`. Run the `validate` skill in full.
2. Check that no open issue is labeled `bug` and `release-blocker`.
3. Install the built package in a clean environment using pip, not pixi. Run the README examples there.
4. Open a pull request with the label `hold` that:
   - sets the version in `pyproject.toml`;
   - updates `CHANGELOG.md` for users: what is new, what changed and what they must do about it;
   - updates `docs/validation.md`.
5. Add release notes to its description, and list the known limitations.
6. Label the release issue `needs-decision`. Ask the maintainer to merge the pull request, then create a GitHub release tagged `v<version>`. That starts the publishing workflow, which waits for their approval.
