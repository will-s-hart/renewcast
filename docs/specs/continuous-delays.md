# From continuous delays to daily probabilities

An infection at 18:00 and an onset 30 hours later fall two calendar
days apart. The same duration from 06:00 gives a lag of one day.
Average over the unknown time of the earlier event when constructing
each [daily delay](../delays.md).

## Assumptions and inputs

For the symptom-onset model, discretize `onset_to_transmission` and
`incubation_period` separately. For each, average over the time of the
earlier event within its day. Use independent draws from the resulting
daily distributions. This leaves out any dependence through the exact
time of infection. Take the continuous distributions as given.

Use a **shifted gamma** for M1. This covers both R packages with
one rule and enforces a minimum lag without combining early days.
Use the [names](../names.md) below.

| Symbol | Name | Meaning in days |
|---|---|---|
| $a$ | `first_lag` | Integer shift and earliest possible lag |
| $m$ | `mean` | Mean continuous duration including the shift |
| $s$ | `sd` | Standard deviation of that duration |
| $L$ | `last_lag` | Last daily lag to keep, inclusive |
| $K$ | `lag` | Day of the later event minus day of the earlier event |

Require nonnegative integer $a$, integer $L\ge a$, finite real $m>a$
and finite real $s>0$. Reject invalid inputs, including booleans.
The [model](../decisions/0003-model-design.md#days-and-lags)
allows $a\ge0$ for onset to transmission and requires $a\ge1$ for
incubation. A later start is allowed.

The duration is $a+X$. The gamma variable $X$ has mean $r=m-a$ and
variance $s^2$ **before** discretization or truncation. Dividing
the variance $\alpha\theta^2$ by the mean $\alpha\theta$ gives the
scale $\theta$ in days. The shape $\alpha$ follows from the mean.

$$
\theta=s^2/r,\qquad \alpha=r/\theta=(r/s)^2.
$$

## Which day contains the later event?

Day $t$ runs from $t$ inclusive to $t+1$ exclusive. Count from the
start of the earlier event's day. Its time $U$ is uniform on $[0,1)$
and independent of $X$. Thus $K=a+\lfloor U+X\rfloor$. Lags below
$a$ are impossible. Given $U=u$, lag $a+j$ requires
$j-u\le X<j+1-u$. For $F$ the cumulative distribution function of $X$,
zero at and below zero, define $A(x)=\int_0^{\max(x,0)} F(y)\,dy$.
Average the interval probability and substitute $y=j+1-u$ and
$y=j-u$ in the two terms. For integer $j\ge0$,

$$
\begin{aligned}
p_j=\Pr(K=a+j)&=\int_0^1 [F(j+1-u)-F(j-u)]\,du\\
&=A(j+1)-2A(j)+A(j-1).
\end{aligned}
$$

The uncut daily mean is still $m$. If $X=n+v$ with integer $n$ and
$0\le v<1$, then $K$ is $a+n+1$ with probability $v$ and $a+n$
otherwise. Thus its conditional mean is $a+X$. The daily standard
deviation can differ from $s$.

To evaluate $A(x)$ for $x>0$, integrate by parts. Write $f_\alpha,F_\alpha$ for the
gamma density and cumulative distribution at scale $\theta$. Since
$\Gamma(\alpha+1)=\alpha\Gamma(\alpha)$, multiplying the density by
its argument gives $y f_\alpha(y)=r f_{\alpha+1}(y)$. Thus

$$
A(x)=x F_\alpha(x)-\int_0^x y f_\alpha(y)\,dy
=x F_\alpha(x)-r F_{\alpha+1}(x).
$$

### Keep through a specified day

Set $J=L-a$. The second differences telescope to give

$$
P=\Pr(K\le L)=\sum_{j=0}^J p_j=A(J+1)-A(J).
$$

Return `removed_mass` $=1-P$ and a `Delay` with `first_lag` $=a$
and `pmf_vec[j]` $=p_j/P$ for $0\le j\le J$. This conditions on the
**daily lag** through $L$, so the continuous boundary for $U+X$ is
$J+1$. The stored probabilities sum to one and are zero outside
$[a,L]$. The cutoff can change both moments. For $L=a$ keep a single
unit mass, still reporting $1-p_0$. Reject a cutoff that keeps no mass.

In the upper tail, differencing nearly linear values of $A$ can lose
small probabilities. For $x\ge0$ evaluate

$$
B(x)=A(x)-x+r=r S_{\alpha+1}(x)-xS_\alpha(x),
$$

using gamma survival functions $S$ directly. Then $1-P=B(J)-B(J+1)$,
and for $j\ge1$ the linear terms cancel in the second difference of
$B$, giving the same $p_j$. For small $P$, use $A$ to compute it. If
cancellation remains, integrate the nonnegative weights below.
Fail clearly if parameters or a positive retained total cannot be
represented reliably. Never normalize negative or nonfinite masses.

## Use in the onset model

A parent with onset on day $t$ can cause an infection after lag $\ell$
and the child develops symptoms after a further lag $d$. The child's
onset day is $t+\ell+d$. Adding the minimum lags gives at least one day
between onsets, even with same-day transmission.

For `serial_interval` set incubation internally to unit mass at $d=0$.
Now $t+\ell+d=t+\ell$ and infection coincides with the child's onset.
Use the serial interval for $\ell$, requiring $a\ge1$ to keep the strict
ordering. Discretize that interval once. The internal point mass
requires no gamma conversion.

These fixed vectors enter the [Poisson likelihood and risks](poisson.md)
unchanged. Given earlier onsets, zero expected onsets permit only a
zero count. Zero infectiousness rules out new infections that day
but earlier infections can still produce onsets. Both risks condition
on a possible onset history, the chosen delays and the reproduction
numbers through the required future days.

## Checks for implementation

Compare every lag in each row. The table gives `pmf_vec` in order
after conditioning, rounded to 12 decimal places.

| Delay | $a,m,s,L$ | `removed_mass` | `pmf_vec` |
|---|---|---|---|
| Onset to transmission | 0, 1, 1, 2 | 0.085548214869 | 0.402295065911, 0.436957319556, 0.160747614534 |
| Incubation | 1, 1.5, 1, 4 | 0.024396050504 | 0.722210511984, 0.196667172353, 0.056542061490, 0.024580254173 |
| Serial interval | 1, 2.6, 1.5, 6 | 0.027068353109 | 0.239659308187, 0.368555593254, 0.203622555781, 0.106217796243, 0.054377073063, 0.027567673472 |
| Later serial interval | 3, 4.6, 1.5, 8 | 0.027068353109 | Same six probabilities on days 3–8 |

The last row adds two days to both the shift and the mean, leaving
$r$ unchanged. Check offsets, lengths and zeros outside the vector
exactly. In particular, lag 2 has mass zero and lag 3 has mass
0.239659308187 in the last row. Repeat with $L=a$ and reject $L=a-1$.

**Exponential check.** In the first row $F(x)=1-e^{-x}$ for $x\ge0$,
so $A(x)=x-1+e^{-x}$ there. Substitution gives $p_0=e^{-1}$,
$p_j=e^{-(j-1)}(1-e^{-1})^2$ for $j\ge1$ and removed mass
$e^{-J}(1-e^{-1})$. Repeat at $L=40$. The tail is about
$2.6854720659566\times10^{-18}$ even though $P$ rounds to one.
Check against the exponential expression with relative tolerance
$10^{-10}$ and zero absolute tolerance. This allows for cancellation
between terms about 40 times their difference in $B$ and for
roundoff in the survival functions, while detecting a lost tail.

### Compare with both R packages

Run in R 4.5.2 with [EpiEstim 2.2-5](https://cran.r-project.org/web/packages/EpiEstim/refman/EpiEstim.html#discr_si)
and [primarycensored 1.6.0](https://cran.r-project.org/web/packages/primarycensored/refman/primarycensored.html#dprimarycensored).

```r
stopifnot(packageVersion("EpiEstim") == "2.2-5",
          packageVersion("primarycensored") == "1.6.0")
options(digits = 17)
check_delay <- function(a, m, s, last) {
  j <- 0:(last - a)
  r <- m - a
  mass <- function(upper) primarycensored::dprimarycensored(
    x = j, pdist = pgamma, shape = (r/s)^2, scale = s^2/r,
    dprimary = dunif, pwindow = 1, swindow = 1, D = upper
  )
  epi <- EpiEstim::discr_si(k = 0:(max(j) + 1), mu = r + 1, sigma = s)
  uncut <- mass(Inf)
  kept <- mass(max(j) + 1)
  stopifnot(epi[1] == 0, max(abs(uncut - epi[-1])) <= 1e-13,
            max(abs(kept - epi[-1] / sum(epi))) <= 1e-13)
  data.frame(lag = a + j, raw = uncut, epi = epi[-1],
             kept = kept, tail = 1 - sum(uncut))
}
check_delay(0, 1, 1, 2)
check_delay(1, 1.5, 1, 4)
check_delay(1, 2.6, 1.5, 6)
check_delay(3, 4.6, 1.5, 8)
```

- `dprimarycensored` averages over a uniform first day and bins the
  second event in $[j,j+1)$. Restore the shift by labeling this lag
  $a+j$. Setting `D` to $J+1$ conditions on the same cutoff.
  Setting `pwindow = 0` would fix the first event at midnight and
  give $1-e^{-1}$ for the first row's uncut lag zero.
- `discr_si` fixes the shift at 1. For $a=1$ its lag and mean match
  directly. Otherwise compare its lag $j+1$ at mean $r+1$ with our
  lag $a+j$ at mean $r+a$. Both then use the same $X$. Asking for
  finitely many lags leaves those masses unnormalized.
- Use the installed function for the comparison. In the 2.2-5 help
  equation the second gamma has mean $r+\theta$ and standard deviation
  $s\sqrt{1+s^2/r}$. Increasing the shape by one at fixed scale gives variance
  $s^2+\theta^2$, hence standard deviation $s\sqrt{1+s^2/r^2}$.
  In row three the printed formula gives 0.160953454453 at lag 1.
  The function and both derivations here give 0.233172125408 before
  truncation.

For the four rows, recover $p_j$ by multiplying each stored probability by
`1 - removed_mass`. Check against both `raw` and `epi`. Check the
stored vector against `kept` and `epi / sum(epi)`, and `removed_mass`
against `tail` and `1 - sum(epi)`. Use absolute tolerance $10^{-13}$
for these four short examples. The largest difference from independent
integration was below $3\times10^{-15}$ for each calculation. This
allows over 30 times that error for platform differences in gamma
functions and subtraction. Allow $6\times10^{-13}$ against the table
to include half a unit in the last decimal.

### Independent integration and simulation

Given $X=x$, intersect $[j-x,j+1-x)$ with $[0,1)$ to get the allowed
values of $U$. The length is $\max(0,1-|x-j|)$. Integrate this weight
against the gamma density from $\max(0,j-1)$ to $j+1$, splitting
at $j$. For the tail use weight zero through $J$, then $x-J$ up to
$J+1$, then one.
This checks every mass without using gamma cumulative probabilities.
For the integrals starting at zero, substituting $x=z^4$ removes the
density singularity in the incubation example. Repeating quadrature
with mpmath 1.3.0 at 40 and 65 decimal digits changed the results by
less than $2\times10^{-41}$, an empirical precision check.

Independently draw $U$ and $X$ for two million pairs per row. Count
the days $\lfloor U+a+X\rfloor$ before and after discarding days past
$L$. For probability $p$, use standard error $\sqrt{p(1-p)/n}$ with
all draws for the raw masses and tail, and only retained draws for the
conditional masses. Allow four standard errors per comparison to
account for multiple checks. With NumPy 2.5.5 `default_rng(42)`,
drawing the uniforms then the gammas in each row in table order,
the largest discrepancy across 42 comparisons was 2.94 standard errors.

## Comparison with the earlier projects

The [symptom-onset project](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/src/endoutbreakhet/utils.py#L60-L114)
and [VBD](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/endoutbreakvbd/utils.py#L128-L182)
integrate the same triangular weights for a supplied density, starting
at $10^{-12}$ for lag zero. Their
[symptom-onset](https://github.com/will-s-hart/end-outbreak-het-symptoms/blob/65a846acb6ecddfeccd634d3373e9f248ed66c71/scripts/delay_distributions.py#L12-L25)
and [serial-interval](https://github.com/will-s-hart/end-of-outbreak-vbd/blob/f622ff53b30b326da9850bfe4665ba44c1cc35d0/scripts/inputs.py#L667-L675)
examples use unshifted gamma distributions.
When zero is forbidden they move its mass to lag 1.
Both add all residual mass to the last lag.

The first row isolates the tail choice. Adding the tail to lag 2
gives 0.232544 there. Conditioning gives 0.160748 and preserves
the relative weights of all retained days, as in
[`Delay.truncate`](../delays.md). The third row also changes the
lower boundary. Moving lag zero to lag 1 gives 0.253083 at lag 1.
Shifting the duration and using $r=m-a$ gives 0.233172 there before
truncation, matching EpiEstim. To reproduce an earlier analysis
exactly, supply its daily probabilities with their original offset.
