# Contributing

## Ask for something or report a problem

[Open an issue](https://github.com/will-s-hart/renewcast/issues/new/choose). Say what you want to do and how you would know that it works. If the maintainer accepts it, it is turned into a task.

## Work on an issue

1. Choose an issue labeled `ready`. Comment to say that you are taking it, or assign yourself if you have write access.
2. Install [pixi](https://pixi.sh), then run `pixi install`.
3. Read the [code style](docs/style.md) and [names](docs/names.md) pages.
4. Open a draft pull request that links the issue.
5. Run `pixi run check`, then mark the pull request ready for review.

Pull requests from outside the project are welcome. They are merged by the maintainer, not automatically. For a pull request from a fork, automated tests and the full review start after the maintainer has read the changes and approved the test run. Each new push needs approval again.

## Use your own agent

Point it at an issue, for example: "Use the work-issue skill on issue 42." The instructions are in this repository. You are responsible for what your agent submits, so please read it first and say in the pull request which tool you used.

[How development works](docs/workflow.md) explains the labels, reviews and merging.
