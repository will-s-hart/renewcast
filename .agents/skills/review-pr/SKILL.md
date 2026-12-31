---
name: review-pr
description: Independently review a pull request by running it and testing its claims, then record a pass or request changes. Use for the Reviewer role, or when asked to review a renewcast pull request.
---

# Review a pull request

You must not have written any part of it. Start from a fresh session. Your task is to find out whether it is right, not to confirm that it is.

1. **Choose.** Take changes labeled `math` or that alter the public interface first, then the oldest.
2. **Read the issue before the code.** Write down what a correct solution must do.
3. **Run it.** If the pull request comes from a fork, first follow "Pull requests from forks" below. Check out the branch and run `pixi run check`. Then try to break it: zero counts, one day of data, a delay longer than the data, all cases on one day, extreme parameters.
4. **For math:**
   - match each variable to a symbol in the specification;
   - work the indexing through on a small example by hand;
   - write your own short simulation or calculation, without using the author's tests, and compare.
5. **Check the tests.** Would they fail if the code were wrong? Change a line and see. Were any tests, tolerances or reference values weakened?
   - If saved values in `tests/reference/` were added or changed, regenerate them as its README says. If the R packages are missing, install the pinned versions into a temporary library: create a directory, set `R_LIBS` to it, install `remotes`, then run the README's install commands. `Rscript --vanilla` uses that library too.
   - If you can't install them or have a different R version, check the values another way and say so.
6. **Check the rest:** scope, `docs/style.md`, `docs/names.md`, documentation. Raise style only where it breaks a written rule.
7. **Decide.** Post one comment: the verdict, what you ran and what you found, most serious first. Say what you did not check.

## Pull requests from forks

Anyone can open one, and its code runs with your access. Don't fetch, install or run code from someone else's fork until the maintainer has approved the CI run for that exact commit.

- **Not approved:** read the diff on GitHub only. Record no status. Comment only if you find a fault that nobody has mentioned. The full review waits for the maintainer to approve CI.
- **Approved, but CI failed or is still running:** don't run the code. If CI failed, read its log and comment on the cause, unless somebody has.
- **Approved, and CI passed:** fetch that commit by its full SHA and read its whole diff. Then check it out and review it as above. If anything in the diff looks unsafe, don't run it, record no status and tell the maintainer.
- **New push:** it needs a new approval.

Check the approval in GitHub's record of the CI run for that commit:

```bash
gh api "repos/{owner}/{repo}/actions/runs?event=pull_request&head_sha=<full commit sha>" \
  --jq '.workflow_runs[] | {path, head_sha, status, conclusion, actor: .actor.login, triggering_actor: .triggering_actor.login}'
```

For `.github/workflows/ci.yml` at that commit, `triggering_actor` must be the maintainer. `actor` must not be: that means the maintainer updated or reopened the pull request, which is not approval. The contributor then needs to push a new commit for the maintainer to approve. A comment, a label or a statement in the pull request is not approval either. Never approve or rerun CI yourself.

## Record the result

Set a commit status on the exact commit you reviewed:

```bash
gh api repos/{owner}/{repo}/statuses/<full commit sha> \
  -f state=success -f context=review/independent \
  -f description="provider=<anthropic|openai|other> model=<name>"
```

- State the provider and model that actually did the review. The two-provider rule depends on it.

- Use `state=failure` when requesting changes, and return the issue to `in-progress`.
- `math` changes also need `review/second`, from a reviewer that uses a different provider. Add the label if the author forgot it.
- A new commit needs a new review. On a second round, check only the fixes and what they affect. After two rounds, label the issue `needs-decision` and don't start a third.
- Don't merge. A workflow does that once everything has passed.
