---
name: write-spec
description: Write or independently check a model specification or derivation in docs/specs. Use for the Scientist role, for issues labeled needs-spec, or before implementing any new likelihood, risk formula or model.
---

# Write or check a specification

## Writing

1. First finish or fix any open specification pull request from the GitHub account you are using that is an unfinished draft, has requested changes, fails its checks or conflicts with `main`. Leave those from other accounts to their owners. Otherwise take one `needs-spec` issue. If three agent pull requests are already open, not counting those labeled `needs-decision`, you may still start one, but only if no other specification pull request is open. For that last condition, one labeled `needs-decision` does count.
2. Read `docs/names.md`, `docs/roadmap.md` and related specifications.
3. Write `docs/specs/<topic>.md` with these parts:
   - assumptions, including what the model leaves out;
   - symbols, each matched to its name in `docs/names.md`;
   - the model, with the range of every sum and the first lag of every delay;
   - the likelihood, and what happens with zero counts or zero infectiousness;
   - the risks, stating what each conditions on;
   - special cases with known answers;
   - independent checks to run, with tolerances and where they come from.
4. Test each result numerically with a short throwaway simulation. Describe the simulation and its result in the pull request.
5. Give sources for results taken from the literature. Mark anything you could not verify.
6. Open a pull request with the label `math`.

## Checking someone else's

You must not have written it.

1. Read only the assumptions and the model. Derive the likelihood and risks yourself before reading the author's versions.
2. Compare. Work any difference through on a small example, such as a four-day delay and six days of data.
3. Simulate the model directly from its assumptions, and compare the risks.
4. Report as the `review-pr` skill describes. State which results you derived yourself and which you only read.
