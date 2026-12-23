# Poisson transmission from symptom onsets

An infection today can cause an onset after the data end. That onset
counts as an additional case even if nobody transmits again. Keep the two
days separate when fitting the model and when calculating risk.

## Assumptions

Follow the [model design](../decisions/0003-model-design.md) for one group.
Observe every symptom onset on consecutive days $0,\ldots,T$, including
trailing zeros. Condition on the given onsets on day 0. There are no
earlier local infections, other infections already incubating at the
start or later imports. Every local infection leads to one onset.

Take a finite, nonnegative reproduction number on each infection day
and fixed, independent incubation delays. Transmission starts no earlier
than symptom onset. There is no extra variation in infectiousness, limit
on susceptible numbers, missed onset or reporting delay.

## Day by day

Let $C_t$ count onsets and $I_t$ count local infections. Write $w_s$ for
the onset-to-transmission weights at lags $a,\ldots,A$ with $a\ge0$,
and $p_d$ for the incubation probabilities at lags $b,\ldots,B$ with
$b\ge1$. Each vector sums to one and vanishes outside its range. Count
days from the first lag of each vector, including any zero entries.

On day $t\ge0$, count the onsets due from earlier infections (use the
given count on day 0). Each person with onset on day $u\le t$ independently
causes a Poisson number of infections with mean $R_t w_{t-u}$ that day,
using fresh draws each day. Adding the independent counts gives

$$
\lambda_t=\sum_{u=0}^t C_u w_{t-u},\qquad
\mu_t=R_t\lambda_t,\qquad
I_t\mid C_{0:t},R_{0:t}\sim\operatorname{Poisson}(\mu_t).
$$

For each infection independently draw a lag $d$ with probabilities $p_d$
and schedule an onset on day $t+d$. Thus a person can transmit on their
onset day, and the child's onset always follows the parent's.
