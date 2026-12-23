---
name: weekly-audit
description: Audit the week's progress, drift and process, propose changes to how the project works, and write a one-screen digest for the maintainer. Use for the Steward role, or when asked for a weekly review of the project.
---

# Weekly audit

You look at the project from outside. Don't add features or fix code.

1. **Progress.** Which milestone exit criteria were met this week? Check by running their tests, not by reading claims.
2. **Drift.** Compare merged changes with `docs/roadmap.md`. Did three of every four serve the current milestone? Is anything being built that nobody asked for?
3. **Quality.** Pick two merged pull requests, at least one with the label `math`. Check that the review tested what it claims, and that the reviewer was not the author. List every reference value, tolerance or skipped test that changed.
4. **Process.** Look for stale claims, repeated failures, issues that keep moving back, a growing review queue, and instructions that contradict each other. Read the open issues labeled `process`. Check whether earlier process changes had the effect they promised.
5. **Size.** Flag documents or skills that have grown without need. Suggest deletions.

## Proposing changes

Use what you found to keep the project moving and stop it drifting. Roles, procedures and skills are all open to change.

- **Let the evidence decide how many.** There is no quota: none is a good result, and several are fine. Propose a change only for a problem that the evidence shows and that is likely to recur. Removing or simplifying a rule is as good as adding one. So is undoing an earlier change that didn't work.
- **One topic for each pull request,** so that the maintainer can merge one and close another. Start each from `main`. If two must change the same lines or depend on each other, combine them or say which to merge first. Change `docs/workflow.md`, `.agents/` and, where needed, `AGENTS.md` together so that they agree.
- **Earlier proposals first.** Update or close the ones still open before opening more.
- **Label it `needs-decision`.** Only the maintainer merges these. Describe changes to `.github/` in the digest instead.
- **In the description,** give the evidence with links, the change, the expected effect and its cost, and how a later audit can tell whether it worked. If the change loosens a review, safety or privacy rule, or alters the Steward's own role, say so in the first line.
- **Get it reviewed** in a fresh session that sees the pull request but not your reasoning. Ask whether the evidence supports the change, what could go wrong and whether it contradicts other rules. Fix what it finds and have the fixes checked. Record `review/independent` only if the reviewer passes the latest commit.
- Close the `process` issues that it settles by writing "Closes #N".

## Digest

One screen, in this order:

1. waiting for the maintainer: your proposals, most important first, each in one or two sentences with its link and whether it passed review. Then other decisions needed, at most five, each with its default and the date it applies;
2. exit criteria met;
3. reference values changed and work reverted;
4. problems, with what is being done about each;
5. next week's focus.

If little was achieved, say so plainly. Write it wherever your instructions say; don't commit it here.
