# A priced stability bound for arbitrary scalar profiles near equal masses

For \(3/4\le r\le947/1000\), let \(\beta\) be the centered
stationary prices of an actual balanced Gaussian three-cell
maximizer. Let \(B\) be any ordinary scalar measurable
partition with Gaussian masses \(p_i\ge c_0\) for each label.
Then
\[
           S_r(B)-2\beta\cdot p<S_r(T)-1/2500
\]
on the following ranges.

| Correlation range | \(c_0\) |
| --- | ---: |
| \([3/4,21/25]\) | \(31/100\) |
| \([21/25,9/10]\) | \(63/200\) |
| \([9/10,947/1000]\) | \(8/25\) |

At shared endpoints the lower quota requirement is the stronger
conclusion. The strict exterior floor then rules out a stationary
escaping scalar chart if any translated Gaussian window reaches
the indicated quota region. The comparison allows an arbitrary
number of walls and uses no winner equation for \(B\).
[Strict translated energy floor (TD8)](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

## Scalar conditional centroid polytope

Write \(I(p)=\phi(\Phi^{-1}(p))\). For a scalar partition with
masses \(p\) and centroids \(b\), the centroid vector lies in the convex hull of the six
ordered interval centroid vectors with those same masses. Indeed,
for each linear functional lambda.b, rearrange the function taking
the value lambda_i on label i to be nondecreasing. This preserves
its distribution and maximizes its pairing against the scalar normal
variable. Hence the support function is attained at one of the
six orderings. Separation gives the claim.

The conditional cost in (BR2) is
\[
  D(p,b)=\sum_i e^{c\,\Phi^{-1}(p_i)^2}\big(I(p_i)^2-b_i^2\big),
  \qquad c=\frac{r-t}{1+r-2t}.
\] At fixed p its minimum over the centroid
polytope is attained at an ordered interval vector, since the
negative weighted squares are concave. The endpoint cells in an
ordered interval partition are half-lines and have zero deficit.
With middle quota m and endpoint quotas a,1-m-a, the deficit is

\[
      e^{c\,\Phi^{-1}(m)^2}\big[I(m)^2-(I(a+m)-I(a))^2\big].
\]

One may take the smaller endpoint quota for a. On
0<a<=(1-m)/2 the difference I(a+m)-I(a) is nonnegative by
I(1-p)=I(p) and nonincreasing by concavity of I.

Suppose all three conditional quotas are in [ell,h]. The middle
quota lies in [max(ell,1-2h),min(h,1-2ell)]. On any subinterval
[m0,m1] of this range put a0=max(ell,1-m1-h). Since the other
endpoint quota is at most h, the smaller endpoint quota is at
least a0. The expression in square brackets is therefore at least
A(m)B(m), where

\[
    A(m)=I(m)+I(a_0)-I(m+a_0),\qquad
    B(m)=I(m)+I(m+a_0)-I(a_0).
\]

On the bracket, A is nondecreasing and B is concave. Both factors
are nonnegative on the admissible middle quotas. Thus the product
is bounded below by
A(m0) min(B(m0),B(m1)), or zero if the displayed lower bound is
negative. The weight is bounded below by the value at the middle
quota in [m0,m1] closest to 1/2. Taking the smallest such weighted
bound across a finite cover gives a rigorous lower bound for D.
If one only retains ell and no sharper upper quota, the unweighted
minimum is exactly I(2ell)[2I(ell)-I(2ell)]. To see this use a0=ell
over [ell,1-2ell]; the endpoint values of B are both I(2ell),
and the bound is attained at an ordered partition with quotas
(ell,ell,1-2ell).

## Conditional quota enclosures

In BR2 a conditional window has variance 1-t and center sqrt(t)z
where z is standard normal. For 0<t<1 define L_m(t,z) as the least
mass of such a window over sets having standard Gaussian mass m.
For t>0 and z>=0 set d=z/sqrt(t), and choose R by

\[
     \Phi(d-R)+\Phi(-d-R)=m .
\]

The density ratio of N(sqrt(t)z,1-t) to N(0,1) decreases
strictly with the distance to d. Therefore the minimum is
attained by the two tails outside [d-R,d+R] and is

\[
    L_m(t,z)=\Phi\!\left(\frac{d-R-\sqrt t z}{\sqrt{1-t}}\right)
             +\Phi\!\left(\frac{\sqrt t z-d-R}{\sqrt{1-t}}\right).
\]

A fractional assignment cannot improve this extremum, by the
same density-ratio comparison. The function L_m is nonincreasing
in t and |z|. For t_1<t_2 its likelihood ratio is T_{sqrt(t_1/t_2)}
applied to the t_2 likelihood ratio in the variable paired
against the set, by the Mehler semigroup. Moving this operator
onto the indicator gives a fractional assignment of the same
mass. Taking minima proves the t-monotonicity. For z>=0 and
fixed t, differentiate with respect to the conditional mean
mu=sqrt(t)z using the two minimizing tail endpoints a=d-R,
b=d+R. The boundary-motion terms cancel because these endpoints
have equal likelihood ratio and the total reference mass is
fixed. The remaining derivative is

\[
  \frac{\phi((b-\mu)/\sqrt{1-t})-\phi((a-\mu)/\sqrt{1-t})}
       {\sqrt{1-t}}\le0,
\]

since d=mu/t>=mu. The case z<0 follows by reflection.

If each original Gaussian quota is at least c0, the conditional
masses are all at least L_c0. The UNION of the other two labels
has original mass at least 2c0. Therefore each conditional mass is
also at most 1-L_(2c0). Using both restrictions matters for the
numerical margin.

## Bound the priced agreement

The conditional deficit identity BR2 holds at arbitrary quotas.
For completeness, write W_t for standard Brownian motion, let
p_i(t)=E[1_{B_i}(W_1)|W_t] and let b_i(t) be the conditional
standardized centroid. The conditional Gaussian formula gives
d p_i(t)=b_i(t) dW_t/sqrt(1-t). Apply Itô's formula to
J_{u(t)}(p_i(t),p_i(t)), where u(t)=(r-t)/(1-t). The diagonal
second derivative in its mass argument is
2(1-u) k_u(q,q)/I(p_i)^2, and the derivative in u is
k_u(q,q), with q=Phi^{-1}(p_i). Since u'=-(1-r)/(1-t)^2,
the resulting expected derivative is precisely the negative
BR2 integrand. The integrand is bounded on 0<=t<=r<1 because
|b_i|<=I(p_i) and k_u is uniformly bounded there. The endpoints
are J_r(p_i,p_i) at t=0 and E[p_i(r)^2] at t=r. Summing the latter
terms gives S_r(B), by taking two independent increments after
the common reveal W_r. Its integrated lower deficit is obtained
by multiplying the expected D above by

\[
        K(r,t)=\frac{\sqrt{1-r}}{(1-t)\sqrt{1+r-2t}}
\]

and integrating in t from 0 to r. This factor is decreasing in r
and increasing in t. The weight exponent c=(r-t)/(1+r-2t)
is increasing in r and decreasing in t.

On each quadrature rectangle in (t,|z|), use L_m at the upper
endpoints, the exact Gaussian probability of the |z| interval,
the lower endpoint of t in K, and the upper endpoint of t in c.
On a correlation slab [l,u], use u in K and l in c.
The two-tail formula is enclosed by directed bisection for R;
any strictly upper endpoint for R yields a safe lower L_m.
Integrate on the compact rectangle \(0\le t\le39/50\),
\(|z|\le5/2\), using \(t\le3/4\) on the first three
correlation slabs. The discarded terms are nonnegative. The replay uses 112 time bins, 64 absolute-observation
bins, 48 middle-quota bins, and rate slabs of width at most
\(1/100\). The weakest lower margin is greater than
\(0.00042517\) on \([83/100,21/25]\).

For c0>=.31 and r>=.75, the second derivative of x↦J_r(x,x)
on [c0,1-2c0] is below 1. In fact it is
2k exp((1-k^2)Phi^{-1}(x)^2/2), k=sqrt((1-r)/(1+r)),
and |Phi^{-1}(x)|<1/2 there. Since
sum_i(p_i-1/3)^2<=6(1/3-c0)^2, Taylor at 1/3 bounds the
mass-spread increase by 3(1/3-c0)^2. The centered price term
is at most 2(1-3c0) max(0,-min_i beta_i). Bound the latter
price using PE2 and S_r(A)>=S_r(T). Thus the amount which our
integrated lower deficit needs to exceed is

\[
  3J_r(1/3,1/3)-S_r(T)+3(1/3-c_0)^2
    +2(1-3c_0)\bigl(1-\arccos(r)/\pi-S_r(T)-(1-r)/6\bigr)_+.
\]

Take an upper enclosure on each small correlation subinterval.
The J term is upper bounded by a right-endpoint rule in
the Plackett angle variable, where its integrand is increasing.

The remaining exterior configurations have translated quota curves
that avoid the stated region.

[Joint reveal identity (BR2)](THREE_CELL_BORELL_REVEAL_INTERPOLATION.md)

[Inherited price bounds (PE2)](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md)

[Directed conditional deficit checker](check_three_cell_scalar_conditional_deficit.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_scalar_conditional_deficit.py
