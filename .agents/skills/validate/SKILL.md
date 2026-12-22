---
name: validate
description: Run the slow statistical checks and comparisons with reference results on main, and report failures as issues. Use for the Validator role, before a release, or when asked to validate renewcast.
---

# Validate

1. Check out the latest `main` and run `pixi run check`, then `pixi run test-slow`. If there are no slow tests yet, say so.
2. When something fails, first run it again with a different random seed.
   - Fails again: find the merged change responsible, for example with `git bisect`, and open an issue with the smallest example that shows it. Use the labels `bug` and `needs-triage`.
   - Passes: work out how often it should fail by chance. A check that fails more often than that is a problem to report, not noise.
3. If asked for a second math review, follow the `review-pr` skill and record `review/second`.
4. When results change, open a pull request updating `docs/validation.md` with the date, commit, seed, result and tolerance.

Never change a reference value, seed or tolerance to make a check pass. A reference value changes only in its own pull request, with two reviews and an explanation of why the old value was wrong.
