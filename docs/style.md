# Code style

Read this page when writing or reviewing code. It stays within one page. To add a rule, remove one, or show that reviewers have raised the same point three times. Once a finished module exists that shows this style well, it will be named here as the example to follow.

**Left to tools:** formatting and import order (ruff), NumPy-style docstrings (ruff), types (ty), and test coverage: 95% overall, and 100% for the risk and likelihood modules. Run `pixi run check` before every pull request.

**Structure**

- Public functions first in each module, then private helpers in the order they are first used.
- Imports between modules go one way, with no cycles.
- Match the names, structure and idioms of neighboring modules. If something needs a new pattern, say so in the pull request.
- Add a helper when it names a real step or is used in several places, not just to avoid repeating one line.
- Add an option or abstraction only when a current issue needs it.

**Functions**

- All parameters are keyword-only, `def f(*, a, b=1)`, except where another library fixes the signature.
- All functions have type hints. Public functions also have docstrings that give units, array dimensions and what a probability conditions on.
- Private functions open with a short `#` comment if their purpose is not obvious.
- Check inputs at the public boundary, with an error that says what to change. Do not check again inside.

**Names**

- American spelling in code and documentation: `discretize`, `center`, "modeling".
- Names are descriptive: a reader should know what a variable holds without finding where it was set. Prefer a longer clear name to a short unclear one.
- One concept has one name everywhere: code, documentation, saved results and specifications. The agreed names are in the [names list](names.md). Add a new concept there in the same pull request.
- Abbreviate only where the names list does. Single letters are for short mathematical expressions that match a specification.
- Arrays carry a suffix that shows their shape or kind, such as a vector, a matrix or posterior samples. The names list sets the exact suffixes.
- Every delay distribution carries its first lag. Never assume that index 0 means lag 0.

**Numerics**

- Pass random generators in explicitly. Never use global random state.
- Handle zero counts and zero infectiousness on purpose, with a test.
- Comments explain why, especially for numerical workarounds.

**Tests**

- Test behavior and math, not internal details. Change a test when the design improves, never just to make it pass.
- Any new formula is tested against simulation or an independent result.
- State where a tolerance comes from.
