---
name: work-issue
description: Take one ready issue from claim to a reviewed-ready pull request, with tests and documentation. Use for the Builder role, or when asked to work on, fix or implement a GitHub issue.
---

# Work on an issue

1. **Check for unfinished work.** If one of your open pull requests has requested changes or failing checks, fix that and stop there. Skip one that is waiting for a person who hasn't answered yet. If three agent pull requests are already open, don't start another. Don't count one if it or its linked issue is labeled `needs-decision`.
2. **Choose.** Take the issue you were given, or the first suitable one on the pinned "Current state" issue. It must be labeled `ready`. Don't skip it because it is hard.
3. **Claim.** Check that nobody is assigned and no open pull request links it. Assign yourself, change the label to `in-progress`, create a branch and open a draft pull request containing "Closes #N".
4. **Understand.** Read the issue, its specification, `docs/style.md`, `docs/names.md` and the neighboring code. If the issue is unclear or wrong, label it `needs-decision` or return it to `needs-triage` with a specific question, then choose another.
5. **Build.** Write the acceptance tests first where you can. Do only what the issue asks.
6. **Check.** Run `pixi run check`, and any slow tests the change affects. Read your own diff once as a reviewer would.
7. **Hand over.** Update the pull request description, mark it ready for review and change the issue label to `in-review`. Add the label `math` if it changes a likelihood, risk, simulation or reference result.

**If you are stuck:** after three failed attempts, push what you have. Label the issue `blocked`, and write down what you tried and what you learned.

## Pull request description

Start with two or three plain sentences: what was missing, and what this does about it. If a person must decide something, say so next. Put the details in a collapsed `<details>` block: design choices, the checks you ran with their results, and what you did not check. Name the model that did the work.
