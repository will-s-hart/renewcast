# Estimate R over a window of days

Estimate one instantaneous reproduction number over a specified window
using a fixed serial interval. The estimate is the posterior mean for
that window. Report it with the window's endpoints, posterior standard
deviation and central 95% credible interval. This is the fixed-delay
case of the method of [Cori et al. (2013)](https://doi.org/10.1093/aje/kwt133).

## What the window conditions on

Observe every symptom onset in one group on consecutive days $0,\ldots,T$.
Require nonnegative integer counts, including zeros, and integer endpoints
$1\le l\le h\le T$. Both ends count. Day 0 supplies given onsets, as
for imported cases. It can contribute parents but never a local count.
With only day 0 there is no valid window.

For each window, take **all** counts before $l$ as the starting history.
Assume no sources before day 0 and no imports in the window. Use the
same R on infection days $l$ through $h$, regardless of when the parent
had symptoms. Include parents who had symptoms before $l$. Ignore data
after $h$. Start each window with the same prior. Overlapping windows
reuse observations and do not give a joint posterior for a daily R path.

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
| $w_s,p_d$ | `onset_to_transmission`, `incubation_period` | Probabilities at lags $s,d$ in days |
| $a,A$ | `first_lag`, `last_lag` | Stored endpoints of $w$ |
| $\lambda_t,m_t$ | `infectiousness`, `expected_onsets` | Infectiousness and conditional mean onsets |
| $N,E$ | `window_onset_count`, `window_infectiousness` | Window totals of $C_t$ and $\lambda_t$ |
| $m,\sigma$ | `mean`, `sd` | Prior mean and standard deviation on the R scale |
| $\alpha,\beta$ | `shape`, `rate` | Gamma parameters, primed for the posterior |

## From symptom onset to a fixed serial interval

In the [symptom-onset model](poisson.md#integrate-out-infection-counts)
a person with onset on day $u$ independently causes Poisson infections
of mean $R_j w_{j-u}$ on day $j\ge u$. An infection on $j$ leads to
onset on $t$ with probability $p_{t-j}$. Each delay has a finite range,
sums to one and vanishes outside its range. Here $w$ starts at $a\ge0$
and incubation at a lag of at least one day. Splitting infections by
onset day and adding independent Poisson contributions gives, for $t\ge1$,

$$
m_t=\sum_{j=0}^{t} p_{t-j}R_j\sum_{u=0}^{j} C_u w_{j-u}.
$$

The term $j=t$ is zero because $p_0=0$. With positive incubation,
onsets in the window can depend on R before it starts.

Now put all incubation mass at lag zero and use the `serial_interval`
for $w$, with $a\ge1$. Only $j=t$ survives and $w_0=0$ removes $u=t$.
A local infection is now counted as an onset that day. In the window,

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

Check support **day by day** before using the totals.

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

Use `percentile_2_5` and `percentile_97_5` for these endpoints. This
calculation needs no sampling or future R. It gives no risk estimate.
For risks conditional on the full history and an explicit future R,
use the [Poisson fit and risk calculations](../risk.md).
