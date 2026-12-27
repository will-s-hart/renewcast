# From continuous delays to daily probabilities

An infection at 18:00 and an onset 30 hours later fall two calendar
days apart. The same duration from 06:00 gives a lag of one day.
Average over the unknown time of the earlier event when constructing
each [daily delay](../delays.md).

## Assumptions and inputs

In the symptom-onset model, apply the rule separately to the time from
onset to transmission and to the incubation period. Follow the
[model design](../decisions/0003-model-design.md#days-and-lags).
Give each delay an integer shift $a$ in days, at least zero for
onset to transmission and at least one for incubation. The shift sets
the earliest possible lag. A later start is allowed.

Use a continuous duration $a+X$ with mean $m$ and standard deviation
$s$, both in days before truncation. Require finite $m>a$ and finite
$s>0$. Take $X$ gamma distributed. Its mean is $r=m-a$ and its
variance is $s^2$. Since gamma shape $\alpha$ and scale $\theta$ give
mean $\alpha\theta$ and variance $\alpha\theta^2$, use

$$
\alpha=(r/s)^2,\qquad \theta=s^2/r.
$$

## Which day contains the later event?

Measure time from the start of the earlier event's day. Assume its
time $U$ is uniform on $[0,1)$ and independent of $X$. The later event
falls on day $a+j$ when $j\le U+X<j+1$. Write $F$ for the distribution
function of $X$, zero at and below zero. For integer $j\ge0$ the
unconditional probability of this lag is

$$
p_j=\int_0^1 [F(j+1-u)-F(j-u)]\,du
    = A(j+1)-2A(j)+A(j-1),
\qquad A(x)=\int_0^{\max(x,0)}F(y)\,dy.
$$

To evaluate $A(x)$ for $x>0$, integrate by parts. Multiplying the
gamma density by its argument gives $r$ times the density with shape
increased by one and the same scale. Writing the shape as a subscript,

$$
A(x)=xF_{\alpha}(x)-r F_{\alpha+1}(x).
$$

Keep through lag $L\ge a$ inclusive. Set $J=L-a$. The second
differences telescope to give

$$
P=\sum_{j=0}^J p_j=A(J+1)-A(J).
$$

Report the omitted probability $1-P$ and store $p_j/P$ at index $j$
with first lag $a$. Reject a cutoff leaving no probability.
