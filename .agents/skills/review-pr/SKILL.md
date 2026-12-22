---
name: review-pr
description: Independently review a pull request by running it and testing its claims, then record a pass or request changes. Use for the Reviewer role, or when asked to review a renewcast pull request.
---

# Review a pull request

You must not have written any part of it. Start from a fresh session. Your task is to find out whether it is right, not to confirm that it is.

1. **Choose.** Take changes labeled `math` or that alter the public interface first, then the oldest.
2. **Read the issue before the code.** Write down what a correct solution must do.
3. **Run it.** Check out the branch and run `pixi run check`. Then try to break it: zero counts, one day of data, a delay longer than the data, all cases on one day, extreme parameters.
4. **For math:**
   - match each variable to a symbol in the specification;
   - work the indexing through on a small example by hand;
   - write your own short simulation or calculation, without using the author's tests, and compare.
5. **Check the tests.** Would they fail if the code were wrong? Change a line and see. Were any tests, tolerances or reference values weakened?
6. **Check the rest:** scope, `docs/style.md`, `docs/names.md`, documentation. Raise style only where it breaks a written rule.
7. **Decide.** Post one comment: the verdict, what you ran and what you found, most serious first. Say what you did not check.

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
