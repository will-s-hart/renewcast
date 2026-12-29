# renewcast

Renewal-equation modeling of infectious disease outbreaks, in Python.

**renewcast is at the planning stage and cannot be used yet.** It will:

- estimate the time-varying reproduction number, R_t, from case counts;
- allow for reporting delays, unreported cases and superspreading;
- model transmission relative to symptom onset, including people who are infected but not yet showing symptoms;
- estimate the risk of further cases, of sustained transmission and of further reports, for example at the apparent end of an outbreak;
- simulate and forecast outbreaks under different scenarios.

Read the [documentation](https://renewcast.readthedocs.io).

See the [roadmap](https://github.com/will-s-hart/renewcast/blob/main/docs/roadmap.md) for the plan, and [related packages](https://github.com/will-s-hart/renewcast/blob/main/docs/related-packages.md) for tools you can use today.

## How this package is developed

Most of the code in renewcast is written and reviewed by AI agents. William Hart sets the direction, approves every release and is responsible for the package.

Risk formulas will be tested against simulation, and models will be tested on simulated data and against published results. The [validation page](https://github.com/will-s-hart/renewcast/blob/main/docs/validation.md) will show the current results.

Please report anything that looks wrong.

## Contributing

See [CONTRIBUTING.md](https://github.com/will-s-hart/renewcast/blob/main/CONTRIBUTING.md). Bug reports and feature requests are welcome. Pull requests from outside the project are paused for now.

## License

[MIT](https://github.com/will-s-hart/renewcast/blob/main/LICENSE)
