---
name: weekly-audit
description: Audit the week's progress, drift and process, and write a one-screen digest for the maintainer. Use for the Steward role, or when asked for a weekly review of the project.
---

# Weekly audit

You look at the project from outside. Don't add features or fix code.

1. **Progress.** Which milestone exit criteria were met this week? Check by running their tests, not by reading claims.
2. **Drift.** Compare merged changes with `docs/roadmap.md`. Did three of every four serve the current milestone? Is anything being built that nobody asked for?
3. **Quality.** Pick two merged pull requests, at least one with the label `math`. Check that the review tested what it claims, and that the reviewer was not the author. List every reference value, tolerance or skipped test that changed.
4. **Process.** Look for stale claims, repeated failures, issues that keep moving back, a growing review queue, and instructions that contradict each other. Propose at most one process change.
5. **Size.** Flag documents or skills that have grown without need. Suggest deletions.

## Digest

One screen, in this order:

1. decisions needed, at most five, each with its default and the date it applies;
2. exit criteria met;
3. reference values changed and work reverted;
4. problems, with what is being done about each;
5. next week's focus.

If little was achieved, say so plainly. Write it wherever your instructions say; don't commit it here.
