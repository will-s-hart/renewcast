# Poisson transmission from symptom onsets

An infection today can cause an onset after the data end. That onset
counts as an additional case even if nobody transmits again. Keep the two
days separate when fitting the model and when calculating risk.

## Assumptions and notation

Follow the [model design](../decisions/0003-model-design.md) for one group.
Observe every symptom onset on consecutive days $0,\ldots,T$, including
trailing zeros. Write $C_{0:t}$ for the counts from day 0 through day
$t$ inclusive. Condition on the given onsets on day 0. There are no
earlier local infections, other infections already incubating at the
start or later imports. Every local infection leads to one onset.
Transmission starts no earlier than symptom onset. There is no extra
variation in infectiousness, susceptible depletion or reporting delay.

Fix the delays and a finite, nonnegative path of R. The path can vary by
calendar day but does not respond to simulated events. All formulas below
are conditional on these inputs. See the [names list](../names.md).

| Symbol | Name | Meaning |
|---|---|---|
| $t,T$ | `day`, `last_data_day` | Day index and last observed day |
| $C_t,I_t$ | `onset_counts`, `infection_counts` | Onsets and local infections on day $t$ |
| $R_t$ | `reproduction_number`, `future_reproduction_number` after $T$ | Multiplier on the day of infection |
| $w_s$ | `onset_to_transmission` | Weight at lag $s$ from the parent's onset to infection of the child |
| $p_d$ | `incubation_period` | Probability of onset $d$ days after infection |
| $\lambda_t,\mu_t$ | `infectiousness`, `expected_infections` | Infectiousness and conditional mean local infections on day $t$ |
| $m_v$ | `expected_onsets` | Conditional mean onsets on day $v$ given earlier onsets |
| $\Lambda^{(\mathrm{rem})}$ | `remaining_infectiousness` | Future infectiousness of people with onset by $T$ |
| $M$ | `expected_remaining_infections` | Mean future infections directly from those people |
| $h_v,H=\bar N^{(\mathrm{inc})}$ | `expected_incubating_by_onset`, `expected_incubating` | Mean still incubating at the end of $T$, by onset day and in total |
| $q_v$ | `zero_offspring_probability` | Probability of no offspring for one person with onset on day $v$ |

Use finite probability vectors with integer lag ranges $a,\ldots,A$ for
$w$ and $b,\ldots,B$ for $p$. In the symptom-onset model $a\ge0$ and
$b\ge1$. Each vector sums to one and vanishes outside its range.
Entry $i$ of `pmf_vec` belongs to lag `first_lag` plus $i$, counting
from zero. Keep offsets even for vectors with leading zeros. Empty sums
are zero, empty products are one and $0^0=1$ in probability masses.

## Generate infections and onsets

On day $t\ge0$, count the onsets due from earlier infections (use the
given count on day 0). Each person with onset on day $u\le t$ independently
causes a Poisson number of infections with mean $R_t w_{t-u}$ that day,
using fresh draws each day. Adding the independent counts gives

$$
\lambda_t=\sum_{u=0}^t C_u w_{t-u},\qquad
\mu_t=R_t\lambda_t,\qquad
I_t\mid C_{0:t}\sim\operatorname{Poisson}(\mu_t).
$$

For each infection independently draw a lag $d$ with probabilities $p_d$
and schedule an onset on day $t+d$. Thus a person can transmit on their
onset day, and the child's onset always follows the parent's.
$R_t$ is the expected total offspring per person under constant conditions.
When R varies, each lag uses its own infection day's R.

## Integrate out infection counts

Group the $I_t$ infections by incubation lag. Given $I_t=n$, the counts
$n_b,\ldots,n_B$ are multinomial. For nonnegative counts summing to $n$,
multiply that mass by the Poisson mass of $n$ to get

$$
e^{-\mu_t}\frac{\mu_t^n}{n!}
\frac{n!}{\prod_{d=b}^B n_d!}\prod_{d=b}^B p_d^{n_d}
=\prod_{d=b}^B e^{-\mu_t p_d}\frac{(\mu_t p_d)^{n_d}}{n_d!}.
$$

So each lag gets an independent Poisson count given the onsets through
$t$. We could defer drawing each count until its onset day. It cannot
affect any earlier onset, and its mean is already determined on day $t$.
Consequently, given all onsets before day $v$, the contributions due on
$v$ are still independent. Adding them gives

$$
m_v=\sum_{t=0}^{v-1}\mu_t p_{v-t},\qquad
C_v\mid C_{0:v-1}\sim\operatorname{Poisson}(m_v),\quad v\ge1.
$$

Multiply these **conditional** probabilities in day order. The onsets
are generally dependent. For observed nonnegative integer counts the
log likelihood given $C_0$ is

$$
\log L=\sum_{v=1}^T
\left[C_v\log m_v-m_v-\log(C_v!)\right].
$$

A zero count contributes $-m_v$, including zero when $m_v=0$.
A positive count at zero mean has probability zero (log likelihood
$-\infty$). Avoid evaluating $\log 0$ in the zero-count branch. Use
$\log\Gamma(C_v+1)$ for the log factorial. A zero $\lambda_t$ rules out
infections that day but earlier infections can still produce onsets.

Reject missing days, invalid counts and structurally impossible histories
before fitting. Identify the first positive count with no possible source.
For an onset on day $v>0$, there must be days $0\le u<v$ and $u\le t\le v$
with $C_u w_{t-u} p_{v-t}>0$ and a possible positive $R_t$.
An individual parameter draw giving zero mean for a positive count gets
zero likelihood. Risks conditional on an impossible history are undefined.
With $C_0=0$ only an all-zero history is possible. For $T=0$ the likelihood
is one, although day-0 transmission can already matter for risk.

## Continue an observed history

Condition continuation and both risks on $C_{0:T}$ and the fixed inputs.
We have not observed infection dates, transmission links or how many
people are still incubating. By the deferred draws above, the counts of
people infected by $T$ with onset on each day $v>T$ are independent
Poisson variables with means

$$
h_v=\sum_{t=0}^T\mu_t p_{v-t},\quad T<v\le T+B,\qquad
H=\sum_{v=T+1}^{T+B} h_v.
$$

To continue a simulation, draw a fresh Poisson count of mean $\mu_t p_d$
for each $0\le t\le T$ and $b\le d\le B$ with $t+d>T$. Schedule those
onsets on $t+d$. Retain the observed onsets as potential parents. Resume
the day-by-day process at $T+1$, adding newly scheduled onsets to these
counts. Do not redraw the previous onsets or resample entire past
infection totals independently of the data.

## Risks strictly after day T

Use the [risk conventions](../decisions/0002-risk-conventions.md).
Require explicit future R even for a constant fit. For each posterior
draw use its own fitted history and paired future scenario, then average
the resulting probabilities. Averaging R before evaluating a risk can
change the answer.

### At least one more onset

Restrict the parents to those with known onsets. For $t>T$ their
infectiousness and the resulting totals are

$$
\lambda_t^{(T)}=\sum_{u=0}^T C_u w_{t-u},\qquad
\Lambda^{(\mathrm{rem})}=\sum_{t=T+1}^{T+A}\lambda_t^{(T)},\qquad
M=\sum_{t=T+1}^{T+A}R_t\lambda_t^{(T)}.
$$

Let $N_{\mathrm{rem}}$ (`remaining_infection_count`) count their direct
infections after $T$ and $N_{\mathrm{inc}}$ (`incubating_count`) count
people still incubating at the end of $T$. These Poisson counts with
means $M$ and $H$ are conditionally independent. The first uses new
transmission draws and the second uses unobserved parts of past
infection draws. Their probability generating functions,
obtained by summing the Poisson mass times $z^n$ over $n\ge0$, are

$$
G_{\mathrm{rem}}(z)=e^{M(z-1)},\qquad G_{\mathrm{inc}}(z)=e^{H(z-1)}.
$$

A positive count from either source guarantees another onset. If both
are zero, nobody can start a new chain. Thus `additional_case_risk` is

$$
P_{\mathrm{case}}
=1-G_{\mathrm{rem}}(0)G_{\mathrm{inc}}(0)=1-e^{-(M+H)}.
$$

### At least one more infection

To have no infection after $T$, neither people with observed onsets nor
those still incubating may transmit after $T$. These conditions suffice
because there would be no new infections to transmit onward.
A person incubating until day $v>T$ causes no infections with probability

$$
q_v=\prod_{s=a}^A e^{-R_{v+s}w_s}
=\exp\left(-\sum_{s=a}^A R_{v+s} w_s\right).
$$

For $n$ such people the probability is $q_v^n$. Average over their
Poisson count and multiply across onset days. Taking the complement
gives `additional_transmission_risk`,

$$
\begin{aligned}
P_{\mathrm{transmission}}
&=1-e^{-M}\prod_{v=T+1}^{T+B}e^{h_v(q_v-1)}\\
&=1-\exp\left[-M-\sum_{v=T+1}^{T+B}h_v(1-q_v)\right].
\end{aligned}
$$

For $H>0$ the product is $G_{\mathrm{inc}}$ evaluated at
$\sum_{v=T+1}^{T+B} h_v q_v/H$. For $H=0$ the product is one.
Compute the exponent directly to avoid division. Use `-expm1(-x)` to
evaluate $1-e^{-x}$, including $1-q_v$ for small means.

This is exact for changing future R. Only the **first** future infection
matters. A parent with onset by $T$ can transmit through $T+A$.
Someone still incubating can have onset as late as $T+B$ and transmit
through $T+B+A$. Thus a path through $T+A$ covers additional cases
and one through $T+B+A$ covers additional transmission. Start at $T+1$
and include every intervening day. Reject gaps and short paths.

### Constant R and bounds

For $R_t=r$ after $T$, $M=r\Lambda^{(\mathrm{rem})}$. Every $q_v=e^{-r}$
because the weights sum to one. Substitute to obtain

$$
\begin{aligned}
P_{\mathrm{case}}&=1-\exp[-r\Lambda^{(\mathrm{rem})}-H],\\
P_{\mathrm{transmission}}
&=1-G_{\mathrm{rem}}(0)G_{\mathrm{inc}}(e^{-r})\\
&=1-\exp[-r\Lambda^{(\mathrm{rem})}-H(1-e^{-r})].
\end{aligned}
$$

Historical R still enters $H$. These formulas include R constant
throughout by setting all historical values to $r$ too. Transmission
risk cannot exceed case risk since $0\le1-q_v\le1$. With zero future R
transmission risk is zero and case risk is $1-e^{-H}$.

## Serial interval as a special case

Set $b=B=0$, $p_0=1$ internally. Infection and onset now coincide, so
the lag from parental onset to infection is the `serial_interval`. Use
its weights for $w$ with $a\ge1$. This removes the same-day term from
$\lambda_t$. For $t\ge1$, draw $I_t$ conditional on $C_{0:t-1}$ and
then set $C_t=I_t$. Keep the given $C_0$ separate from $I_0=0$.

The only contributing infection day for onset day $v$ is now $v$
itself. Extend the onset sum through $v$ before substituting $p_0=1$
(the extra term was zero for positive incubation). Thus

$$
m_v=\mu_v=R_v\sum_{u=0}^{v-1} C_u w_{v-u},\qquad v\ge1.
$$

Use this mean in the same likelihood. No infection through $T$ can
produce an onset later, so the sum for $H$ is empty. Both risks reduce
to $1-e^{-M}$, or $1-\exp[-r\Lambda^{(\mathrm{rem})}]$ for constant
future R.

## Worked checks

### Two observed onsets

Take $C_0=C_1=1$, $T=1$, $w_0=w_1=0.5$, $p_1=0.25$, $p_2=0.75$,
$R_0=2$ and $R_1=0.8$. Then $\mu_0=1$, $\mu_1=0.8$ and $m_1=0.25$.
The likelihood is $0.25e^{-0.25}$. At the end of day 1,

$$
h_2=0.75(1)+0.25(0.8)=0.95,\qquad h_3=0.75(0.8)=0.60.
$$

Of the two observed onsets, only the day-1 onset can still transmit,
so $M=0.5R_2$. For
$(R_2,R_3,R_4)=(0.4,1.2,0)$, $q_2=e^{-0.8}$ and $q_3=e^{-0.6}$.
Changing just $R_4$ affects transmission risk but leaves case risk
unchanged.

| Future R on days 2, 3 and 4 | Additional case risk | Additional transmission risk |
|---|---:|---:|
| 0.4, 1.2, 0 | 0.826226057 | 0.629851315 |
| 0.4, 1.2, 2 | 0.826226057 | 0.699407446 |
| 0.8 every day | 0.857725928 | 0.714507667 |
| 0 every day | 0.787752026 | 0 |

**Independent enumeration.** Sum over day-0 and day-1 infection totals
$i,j$ from 0 through 20. Weight $i$ by its Poisson mass of mean 1 and
the binomial probability that exactly one of $i$ has lag 1. Weight $j$
by its Poisson mass of mean 0.8. For each $0\le k\le j$, use the binomial
probability that $k$ of $j$ have lag 1. Both binomials use probability
0.25. Sum these joint weights to approximate the likelihood. For terms
of positive weight, the pending onsets on days 2 and 3 are $i-1+k$ and
$j-k$.

For no further infection, multiply each weight by the three daily
probabilities of zero infections, using just the observed and pending
onsets. For no further onset, also require both pending counts to be
zero. Divide each sum by the likelihood and take complements. The two
omitted Poisson tails together are below $10^{-20}$ before conditioning
(bound each by its first omitted mass times $1/(1-1/22)$). Use absolute
tolerance $10^{-13}$ with accurate summation in double precision to allow
for roundoff, or $5.01\times10^{-10}$ against the nine-place table.

### Lag and boundary checks

- With the same delays, start from $C_0=1$ and simulate freely with
  $R_0=2$ and 0.8 thereafter. Check the [direct offspring means](../decisions/0003-model-design.md#checks-for-builders).
  Including descendants, the mean onsets on days 1–3 are 0.25, 0.875
  and 0.4875. By linearity of the conditional means, replace earlier
  counts by their expectations at each step. This gives mean infections
  of 1, 0.5 and 0.45 on days 0–2. Apply incubation to these means.
- Switch to serial-interval masses 0.4 and 0.6 at lags 2 and 3. Day 1
  must have zero onsets. The next two means are 0.32 and 0.48. With
  $T=1$ and $C_1=0$, both risks are $1-e^{-0.8}$. A positive $C_1$
  is impossible. Repeat with a leading zero at lag 1.
- Check all-zero counts, zero R, and trailing zeros through the last
  possible direct onset. Both risks then vanish if no pending onsets or
  future direct infections are possible. Check structural zeros exactly.

### Independent simulation

Use a fixed random seed and simulate from day 0 with separate Poisson
draws per parent and independent incubation draws per infection, without
using the likelihood or risk calculations. Estimate the likelihood by
the fraction matching **every** observed count through $T$. Among matches,
count runs with an onset after $T$ and runs with an infection after $T$.
Simulate through $T+A+B$, which covers both the latest first infection
and the latest first onset. Compare with simulations continued directly
from the observed history as well.

Use at least ten short examples including both timings, later first lags,
$T=0$, trailing zeros, R above and below one and a change on the last
required future day. Use enough runs to see both outcomes frequently for
nondegenerate probabilities. Allow four Monte Carlo standard errors per
comparison to accommodate multiple checks. For probability $x$ use
$\sqrt{x(1-x)/n}$ with $n$ all runs for likelihood and matching runs
for conditional risks (all continuations when starting at $T$).
For independent Poisson counts of mean $x$ use
$\sqrt{x/n}$. For full outbreak means use the sample standard deviation
across runs divided by $\sqrt n$ because descendants share ancestors.

## Comparison with earlier models

The earlier [symptom-onset](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/notes/notes.tex#L529-L589)
and [serial-interval](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/notes/notes.tex#L442-L461) Poisson models
give the same likelihood and risks for complete reporting and a return
to the pre-intervention R. Regrouping $H$ by infection day $t$ weights
$\mu_t$ by the probability of incubation longer than $T-t$. Regrouping
$\Lambda^{(\mathrm{rem})}$ by onset day $u$ weights $C_u$ by the probability
of transmission lag longer than $T-u$. These are the notes' survival
weights. Explicit first lags give the same sums as padding with zeros.

Here the user chooses future R. Keeping $h_v$ by onset day lets $q_v$
vary, which extends the constant-future calculation for the first
transmission. The [roadmap](../roadmap.md) restriction on constant R for
long-term lineage probabilities still applies.

The [VBD serial-interval calculation](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/endoutbreakvbd/additional_case_prob.py#L369-L435)
uses the same $M$ for a matched history and path. It counts events
starting **on** `t_calc`, so use `t_calc` $=T+1$ and align its first
serial-interval entry with lag 1. Compare conditional probabilities
before averaging over matched draws.
