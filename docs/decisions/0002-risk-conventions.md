# 2. Risk conventions

Decided 22 December 2026.

**Timing.** A risk is labeled with $T$, the last day of data, and covers events strictly after day $T$. Some published work labels the same quantity with the first day at risk, $T + 1$. Allow for this shift when comparing results.

**R after the data end.** The user must state it. Options include continuing the fitted R model, holding the last value, and returning to the value from an earlier period. There is no default, because the choice can change the risk a lot and is easy to overlook.

**Conditioning.** The documentation of every risk states what it conditions on. Packages differ on this: some condition on how many people each known case has infected, and others average over it. The results can differ even when the function names match.
