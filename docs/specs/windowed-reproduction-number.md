# Fast R estimates over windows of days

Estimate the instantaneous reproduction number over a window of days
using the method of [Cori et al. (2013)](https://doi.org/10.1093/aje/kwt133)
with a fixed serial interval. Two totals determine the update once the
observations are possible under the model.
Report the posterior mean with the window's endpoints, posterior standard
deviation and central 95% credible interval.

## What the window conditions on

Observe every symptom onset in one group on consecutive days $0,\ldots,T$.
Require nonnegative integer counts, including zeros, and integer endpoints
$1\le l\le h\le T$. Both ends count. Day 0 supplies given onsets, as
for imported cases. It can contribute parents but never a local count.
With only day 0 there is no valid window.

For each window, take **all** counts before $l$ as the starting history.
Assume no sources before day 0 and no imports in the window. Use the
same R on infection days $l$ through $h$, including infections caused by
people with onset before $l$. Ignore data after $h$. Start each window
with the same prior. Overlapping windows reuse observations and do not
give a joint posterior for a daily R path.

Follow the [Poisson model](poisson.md) with no extra variation in
transmission, depletion of susceptibles, missing onsets or reporting
delays. Treat the delay probabilities as known. Use the
[names](../names.md) below.

| Symbol | Name | Meaning |
|---|---|---|
| $t,T$ | `day`, `last_data_day` | Day and final day of data |
| $l,h$ | `start_day`, `end_day` | First and last days of the window |
| $C_t,C_0$ | `onset_counts`, `initial_onset_count` | Daily onsets and given day-0 count |
| $R_t,r$ | `reproduction_number` | Daily multiplier and its common value in the window |
| $w_s$ | `onset_to_transmission`, then `serial_interval` | Probability at lag $s$ days from parental onset |
| $p_d$ | `incubation_period` | Probability of onset $d$ days after infection |
| $a,A$ | `first_lag`, `last_lag` | Stored endpoints of $w$ |
| $\lambda_t,m_t$ | `infectiousness`, `expected_onsets` | Infectiousness and conditional mean onsets |
| $N,E$ | `window_onset_count`, `window_infectiousness` | Window totals of $C_t$ and $\lambda_t$ |
| $m,\sigma$ | `mean`, `sd` | Prior mean and standard deviation on the R scale |
| $\alpha,\beta$ | `shape`, `rate` | Gamma parameters, primed for the posterior |
| $Q_{0.025},Q_{0.975}$ | `percentile_2_5`, `percentile_97_5` | Posterior interval endpoints |

## From symptom onset to a fixed serial interval

Start with the [symptom-onset model](poisson.md#integrate-out-infection-counts)
from day 0, with only $C_0$ given and a fixed path of R.
On day $j\ge u$, each person with onset on day $u$ causes a Poisson
number of infections with mean $R_j w_{j-u}$. Use independent draws
for each person and day. Each infection
on $j$ independently leads to onset on $t$ with probability $p_{t-j}$.
Each delay sums to one on a finite range and vanishes elsewhere.
Here $w$ starts at $a\ge0$ and incubation at a lag of at least one day.
Split infections by onset day and add the independent Poisson contributions.
Given the earlier onsets $C_{0:t-1}$, the mean on day $t\ge1$ is

$$
m_t=\sum_{j=0}^{t} p_{t-j}R_j\sum_{u=0}^{j} C_u w_{j-u}.
$$

The term $j=t$ is zero because $p_0=0$. With positive incubation,
onsets in the window can depend on R before it starts. In general
the window's R cannot be factored out of this sum.

Now put all incubation mass at lag zero and use the `serial_interval`
for $w$, with $a\ge1$. Only $j=t$ survives and $w_0=0$ removes $u=t$.
A local infection is now counted as an onset that day. Put $s=t-u$.
On days $l\le t\le h$ we need only the earlier counts and $R_t=r$,

$$
m_t=r\lambda_t,\qquad
\lambda_t=\sum_{s=a}^{\min(A,t)} w_s C_{t-s},\qquad
C_t\mid C_{0:t-1},r\sim\operatorname{Poisson}(r\lambda_t).
$$

An empty sum is zero. Entry $i$ of `pmf_vec` has lag $a+i$ starting
at $i=0$. Keep the original weights even when some lags reach before
day 0. Dropping leading zeros must advance `first_lag` by the number
dropped.

## Likelihood and zero counts

Multiply the conditional probabilities in day order. Earlier counts in
the window can change later infectiousness. For $r>0$,

$$
\begin{aligned}
N&=\sum_{t=l}^h C_t,\qquad E=\sum_{t=l}^h\lambda_t,\\
L(r)&=\prod_{t=l}^{h}\frac{e^{-r\lambda_t}(r\lambda_t)^{C_t}}{C_t!}
=r^N e^{-rE}\prod_{t=l}^{h}\frac{\lambda_t^{C_t}}{C_t!}.
\end{aligned}
$$

Check **each day in the window** before using the totals.
Infectiousness is positive exactly when an earlier positive count
has positive weight at the required lag. Use no threshold for this test.

- A zero count contributes $e^{-r\lambda_t}$, equal to one for
  $\lambda_t=0$. Use $0^0=1$ here.
- A positive count with $\lambda_t=0$ gives zero likelihood at every R,
  even if $E>0$. Reject the estimate and identify the first such day
  in the requested windows.
- If $E=N=0$, the likelihood is one. Return the prior summaries unchanged.
  If $N=0$ but $E>0$, the observed zeros favor smaller R.

A [full fit](../model.md) checks every day after day 0. The window
model specifies no distribution for the starting history. Validate
its counts but do not require the model to generate them.

Compute the daily infectiousness once for all windows. For many windows,
the totals can be obtained by subtracting cumulative sums through day
$l-1$ from those through day $h$. If subtraction loses a small positive
total, sum that window directly.

## Gamma update

Supply `prior=renewcast.GammaPrior(mean=5.0, sd=5.0)` for the reference
comparison. In general require finite positive $m$ and $\sigma$, both
in secondary infections per primary case under constant conditions.
The gamma density is proportional to $r^{\alpha-1}e^{-\beta r}$ for
$r>0$. Its mean is $\alpha/\beta$ and variance $\alpha/\beta^2$.
Dividing the mean by the variance gives the rate, so

$$
\beta=m/\sigma^2,\qquad \alpha=m\beta=(m/\sigma)^2.
$$

The example has shape 1, rate 0.2 and scale 5. Multiplying the prior
density by $L(r)$ gives a kernel $r^{\alpha+N-1}e^{-(\beta+E)r}$.
Thus the posterior given the history, window counts and fixed delay
is gamma with shape $\alpha'=\alpha+N$ and rate $\beta'=\beta+E$.

Divide the mean, standard deviation and quantiles of the unit-rate
gamma with shape $\alpha'$ by $\beta'$. Writing $F^{-1}_{\alpha'}$
for its quantile function gives

$$
\text{mean}=\frac{\alpha'}{\beta'},\qquad
\text{sd}=\frac{\sqrt{\alpha'}}{\beta'},\qquad
Q_p=\frac{F^{-1}_{\alpha'}(p)}{\beta'},\quad p\in\{0.025,0.975\}.
$$

This calculation needs no sampling or future R. It gives no risk estimate.
For risks conditional on the full history and an explicit future R,
use the [Poisson fit and risk calculations](../risk.md).

## A six-day check

Take `onset_counts_vec=[2, 0, 1, 1, 0, 1]` and serial-interval
probabilities 0.4 and 0.6 at lags 2 and 3. Use the reference prior.
Repeat with `first_lag=1` and `pmf_vec=[0, 0.4, 0.6]`.

| Day | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| Onsets | 2 | 0 | 1 | 1 | 0 | 1 |
| Infectiousness | 0 | 0 | 0.8 | 1.2 | 0.4 | 1.0 |

For days 3–5, $N=2$ and $E=2.6$. Day 5 gets 0.6 from day 2 and
0.4 from day 3. The posterior has shape 3 and rate 2.8.

| Mean | Standard deviation | 2.5th percentile | 97.5th percentile |
|---:|---:|---:|---:|
| 1.071428571429 | 0.618589574132 | 0.220954329606 | 2.580245595616 |

### Independent calculation

Count possible parents directly. On day 3 either of the two day-0
parents can produce the one onset. The probability is
$2(0.6r)e^{-1.2r}$. On day 4 the day-2 parent produces none, with
probability $e^{-0.4r}$. On day 5 exactly one of two parents produces
one onset, with probability $(0.6r+0.4r)e^{-r}$. Multiplying these
and the exponential prior density gives $0.24r^2 e^{-2.8r}$.

Integrating from zero to infinity by parts gives total probability
$0.48/2.8^3$ for this sequence given days 0–2. Integrate again with
factors $r$ and $r^2$ and divide by that probability to get moments
$3/2.8$ and $12/2.8^2$. For a percentile $Q_p$, integrate the upper
tail and solve by bisection for $x=2.8Q_p$,

$$
e^{-x}(1+x+x^2/2)=1-p.
$$

Compare with the table to absolute tolerance $10^{-12}$, half for
rounding and half for floating-point calculations on these small numbers.
Also try `mean=1.5, sd=1` to check unequal inputs and a noninteger
shape. The posterior shape and rate should be 4.25 and 4.1.

### Simulation

Draw two million independent values of R from the exponential prior
with mean 5, using a fixed seed. For each,
start with days 0–2 given. On days 3–5 draw a separate Poisson count
for each eligible parent using its lag weight times R. Retain R only
if the three daily totals are exactly 1, 0, 1. These retained draws
sample the posterior directly. Check the fraction retained against the
integral above, the retained mean against $3/2.8$ and the fraction
below each calculated percentile against its probability.

Allow four Monte Carlo standard errors per comparison to accommodate
multiple checks. Use $\sqrt{p(1-p)/n}$ for a fraction of probability
$p$ and $\sqrt{3}/(2.8\sqrt n)$ for the mean. Use all draws for the
retention fraction and retained draws for the other checks.

### Boundary tests for the estimator

Use the same delay and reference prior. Check rejection and structural
zeros exactly.

- Fit days 1–3 of the example. Day 0 supplies all the infectiousness
  but contributes no local onsets. Require $N=2$, $E=2$, shape 3
  and rate 2.2. Reject a window starting on day 0.
- Fit day 1 alone. Both totals vanish, so return all four prior
  summaries. Repeat with all counts zero over a longer window.
- With counts `[2, 0, 0]`, days 1–2 have $N=0$ and $E=0.8$.
  The new rate is 1, so both mean and standard deviation are 1.
- With `[2, 1, 0]`, reject days 1–2 and name day 1 even though
  $E=0.8$. Day 2 alone is valid with $N=0$ and $E=0.8$.

## Check against EpiEstim

Use the bundled counts and probabilities from
[EpiEstim 2.2-5](https://cran.r-project.org/web/packages/EpiEstim/refman/EpiEstim.html#estimate_R)
and the [reference instructions](https://github.com/will-s-hart/renewcast/blob/01a1bfb5d8d04fa69bc7d246449016acb97d9d7c/tests/reference/README.md).
Run `estimate_R(method = "non_parametric_si")` with the full count
vector, `mean_prior=5` and `std_prior=5`. The first observation is
imported. Keep the lag-0 zero in `si_distr` for R. In renewcast,
start `pmf_vec` at the first positive lag in the table and set
`first_lag` accordingly.

Subtract one from **both** inclusive CSV endpoints. Each window covers
seven days and advances by one day.

| Dataset | Positive lags | EpiEstim windows | renewcast windows | Number | First $N,E$ |
|---|---|---|---|---:|---|
| Flu1918 | 1–11 | 2–8 through 86–92 | 1–7 through 85–91 | 85 | 42, 30.199 |
| Measles1861 | 4–37 | 17–23 through 42–48 | 16–22 through 41–47 | 26 | 23, 2.58639 |

Measles1861 has one onset on day 2, too early to come from day 0
with these weights. Day 2 is in the given history for every window.
Keep it as a potential parent. Requiring a possible transmission chain
from day 0 would incorrectly prevent all 26 estimates.

Check the endpoints exactly and compare all 444 summaries in
`tests/reference/` with zero relative tolerance and absolute tolerance
$5.01\times10^{-9}$. Eight decimal places allow rounding by
$5\times10^{-9}$. The extra $10^{-11}$ covers summation and gamma
quantile differences for these data. Direct lag sums with SciPy 1.18.1
quantiles differed from unrounded EpiEstim on R 4.5.2 by less than
$4\times10^{-15}$, and differencing cumulative sums gave errors
below $5\times10^{-14}$.

Every reference window has positive infectiousness. For sparse data
use the boundary tests above. With a fixed serial interval, EpiEstim
2.2-5 returns missing summaries when the one-based end day is at most
the mean lag. This includes day 1 alone in the six-day example, where
the likelihood leaves the prior unchanged. EpiEstim also uses window
totals without testing daily support. For `[2, 1, 0]` on days 1–2
it warns about precision and gives mean 2 despite the zero likelihood.
The daily check prevents this.

## Comparison with earlier projects

The earlier [symptom-onset](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/notes/notes.tex#L559-L572)
and [serial-interval](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/notes/notes.tex#L442-L449)
Poisson means agree after indexing by parent day and padding shorter
lags with zeros. Here we use only the conditional factors in each
window and give its common R a gamma prior.

The [Lazio comparison](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/scripts/lazio_epiestim.py#L37-L100)
calls EpiEstim with prior moments matched to a lognormal and recovers
the gamma scale from posterior variance divided by mean. This equals
$1/\beta'$. Here the user supplies the two prior moments directly.
Explicit endpoints replace padding before the first estimate.
The Lazio analysis also samples for risk, which is outside this estimator.
