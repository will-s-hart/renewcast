# 3. How to put a model together

**Proposed in [issue 2](https://github.com/will-s-hart/renewcast/issues/2).**
This design needs the maintainer's approval. The examples describe a future interface.

## Choice

Give the fit a description of the model assembled from named parts. Keep the
observations and the choice of future R separate. A fitted outbreak can then
answer two questions about different future values of R without fitting twice.

| Design | Switching to a serial interval | Supplying a new R model |
|---|---|---|
| One fit function per combination | Pick a different function | Extend each function or reproduce its fitting code |
| One model with replaceable parts | Replace the timing part | Supply one part that produces daily R |

We recommend the second design. It keeps the meaning of a part the same
across fits, simulations and risks. It costs an extra construction step
for a simple fit. Named choices for the common parts keep that step short.
