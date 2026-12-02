# Terminal-fifteen Gaussian references at high and private curvature

Let \(C\) be a finite ordinary retained core of nonnegative exponent
rows for two monomials. Use Gaussian strength \(\tau\ge0\), and put
\[
 U=\tau+\sum_{\substack{(a,b)\in C\\a,b>0}}
             \frac{(b-a)^2}{\max(a,b)},\qquad S=U+p+q ,
\]
where \(p,q\) are the sums of increasing and decreasing private gaps,
respectively. Equal rows can be dropped. Write the two Gaussian
references at orders \(j=14,15\) as
\[
 F_j(z)=\sum_{k=0}^j\binom jk
          \prod_{(a,b)\in C}((j-k)a+kb)!\,
                 e^{-\tau k(j-k)/(2j)}z^k.
\]

**Theorem.** Assume \(S>0\). The two root argument sets are disjoint
when \(S\ge8\), when \(p+q\ge4\), or in any of the private
allocations with the indicated lower bound on \(U\).

| Increasing private gaps | Decreasing private gaps | Lower bound on \(U\) |
| --- | --- | ---: |
| \(1\) | none | \(11/2\) |
| \(1,1,1,1\) | none | \(0\) |
| \(1,1\) | \(1,1\) | \(0\) |
| \(1,1,1\) | \(1\) | \(0\) |
| \(3\) | none | \(5/8\) |
| \(1,1,1\) | none | \(9/8\) |
| \(1,2\) | none | \(7/8\) |
| \(1,1\) | none | \(13/4\) |
| \(2\) | none | \(23/8\) |
| \(1\) | \(1\) | \(23/8\) |
| \(1,1\) | \(1\) | \(3/8\) |
| \(2\) | \(1\) | \(0\) |

Column reversal preserves each case. Thus a physical
[compactified collision](MULTIVARIATE_DIFFUSE_PHYSICAL_EXCEPTION_POINTS.md#the-finite-set-of-physical-reference-contacts)
at terminal fifteen with one private side must have private degree
at most three. With no private side it must have \(U<8\). The table
also gives narrower strength ranges with fixed private allocations.
The exclusions hold for every positive relative argument scale, so
they require no assumption on the signed drift or bias.

## Exact coefficient bounds

Normalize each reference to have constant and leading coefficients
one by multiplying by a positive constant and scaling the argument.
For an increasing row with smaller exponent \(\ell\) and gap \(d>0\),
put \(f(k)=\log((j\ell+dk)!)\). For \(1\le k<j\),
\[
 f(k+1)+f(k-1)-2f(k)
 =\sum_{s=1}^d\log\left(1+\frac{d}{j\ell+d(k-1)+s}\right)
 \ \ge\ \frac{d^2}{j(\ell+d)}.
\]
Use \(\log(1+x)\ge x/(1+x)\) and \(dk+s\le dj\).
A decreasing row reflects the grid. Subtract the endpoint chord and
compare with the quadratic \(-d^2 k(j-k)/(2j(\ell+d))\), whose second
difference is the lower bound. This gives
\[
   [z^k] F_j^{\rm norm}
        \ \le\ \binom jk \exp[-S k(j-k)/(2j)]
\]
when using the curvature bound on all rows.

For the private cases instead use the exact normalized increasing
private cap \(f_{j,k}(d)=(dk)!/((dj)!)^{k/j}\), and its reflection
for the decreasing side. The same coefficient bound then has \(U\)
in place of \(S\), multiplied by the specified private factors.
Each private factor is at most one by convexity. Also
\(f_{j,k}(d)\le f_{j,k}(1)^d\), since the ratio at each step of the
sequence \((dk)!/(k!)^d\) is
\(\prod_{s=1}^d (d-(d-s)/(k+1))\), which is increasing in \(k\).
This gives convexity of the log of that sequence and hence the
endpoint chord comparison. Consequently any private allocation of
total degree at least four has coefficients bounded by one of the
three degree-four unit-gap cases, after a possible column reversal.

The [exact replay](verify_multivariate_terminal_fifteen_high_curvature.py)
uses the same outward rational rounding as the
[terminal-fourteen proof](MULTIVARIATE_TERMINAL_FOURTEEN_HIGH_CURVATURE.md#coefficient-boxes).
The resulting boxes fix both endpoints at one and bound the intermediate
coefficients below by zero. The first replay case uses \(S\ge8\) via the
bound on all rows.

## Angular sector counts

For each box, exact annulus bounds put all roots between \(1/8\) and
\(8\). The replay uses thirteen ordered rational ray cosines,
shared by both orders within the case. Its
[radial Bernstein checks](MULTIVARIATE_TERMINAL_SIX_JOINT_RAY_BANDS.md#moving-rays-and-exact-replay)
give a strict sign for a real projection along every point of each
ray in the annulus, uniformly over the enclosing box. In particular
one can interpolate in the box from \(1+z^j\) to the normalized
reference without any root crossing a ray or an annulus boundary.

The anchor signs place the fourteen upper nonreal binomial roots
in successive sectors, alternating orders \(15,14,\ldots,15,14\).
In odd order the anchor sign is taken after division by
\(\cos(\theta/2)\). The odd anchor has one further root on the negative
real axis. Join the first and last sectors to their reflections
across the real axis. The side sectors retain their individual
root counts, and the joined sectors retain the sums of the binomial
counts and the real root where applicable. In the last joined sector
the order-fifteen count is one, forcing a real negative root by
conjugation. There are no positive real roots, by positivity of the
coefficients. The order-fourteen polynomial has no real roots:
for \(\tau=0\) this is ordinary even-moment strict positivity,
and for \(\tau>0\) a positive lognormal scaling averages the
nonnegative even core moment and misses its finite zero set
almost surely. This includes the equal-column or empty retained
core at positive \(\tau\). Thus the root argument sets are disjoint.

The checker verifies thirteen boxes, 2,060 radial cells and 390 binomial anchor signs.
It runs with the Python standard library alone.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_terminal_fifteen_high_curvature.py
~~~

## The shared near-flat region

Suppose there are no unequal private rows. Let \(u\) be the lower
reflected outer mean, the geometric mean of the binomial-normalized
coefficients at indices \(1,13\) after endpoint normalization,
including the Gaussian. If \(999/1000\le u<1\), the two Gaussian
references have disjoint root arguments. In particular this holds
for every fully shared ordinary core plus Gaussian with
\(0<S\le1/500\).

For a shared row with smaller exponent \(\ell\) and absolute
gap \(d\), its Gauss factors have lower reciprocals
\(x=d/(14\ell+h)\), \(1\le h\le d\), and matched upper reciprocals
\(x'=14x/(15-(h/d)x)\). Write the outer losses as \(L=-\log u\)
and \(M=-\log w\) in the two orders. Each lower factor contributes
\(\log(1+13x)/2\) to \(L\), and the Gaussian contributes
\(13\tau/28\). The upper Gaussian contribution is \(R=196/195\)
times the lower one. Thus \(x\le c=(u^{-2}-1)/13\).
The [matched outer ratio lower bound](MULTIVARIATE_MATCHED_OUTER_RATIO_MONOTONICITY.md)
and \(1+14x'\le(1+13x)/(1-x/15)\) give
\[
 R\le M/L\le
 \rho_c=1-\frac{\log(1-c/15)}{\log(1+13c)} .
\]
For the upper bound, the ratio of the two logarithms with positive
signs is increasing by convexity of the numerator and concavity
of the denominator. The contribution at \(x=0\) is interpreted
by continuity. The same bounds hold for the total losses since the
Gaussian ratio is \(R\). With \(p=1-u\) and \(q=1-w\), the ratio
\(r=q/p\) therefore lies between
\((1-(999/1000)^R)/(1/1000)\) and the upper bound \(\rho_c\)
at \(u=999/1000\). The lower quotient follows by concavity of
\(1-(1-p)^R\) as a function of \(p\). These comparisons hold
also on the [factorial-to-Gaussian path](MULTIVARIATE_FACTORIAL_GAUSSIAN_ANNULUS_HOMOTOPY.md#a-path-with-fixed-lower-outer-loss),
with the starting Gaussian added at every stage.

To obtain the explicit curvature corollary, each shared gap
satisfies \(d/(\ell+d)\le S\). The sum of the lower reciprocals
is at most \(\sum d^2/(14\ell)\). Using \(\log(1+13x)\le13x\)
gives \(L\le(13/28)S/(1-S)\). At \(S\le1/500\), this is strictly
less than \(1/1000\), hence \(u>999/1000\).

The [near-flat checker](verify_multivariate_terminal_fifteen_near_flat.py)
uses the [weight-nine grouped Cayley model](MULTIVARIATE_TERMINAL_TWELVE_CAYLEY.md#weighted-cayley-model)
at both orders. That model bounds the normalized Gauss moment
of weight \(d\) using \(\sum_i T_i\le-\log(1-h)\)
for \(h=p\) or \(q\), where \(T_i\) is the corresponding
Gauss factor's hyperbolic tangent. Adding a Gaussian changes the
mean loss alone, so it leaves the correction directions unchanged
and preserves this bound with the total deficit \(h\).
The bound on \(h\) in the checker makes the log and exponential
tails convergent. Their uniform raw error is \(O(h^{10})\);
after Cayley normalization the powers left at coefficient
index \(m\) are \(20+m-j\) in \(\sqrt h\), positive for both
orders. The checker uses the exactly cancelled grouped coefficients
at the limiting scale zero.

The thirteen separating rays have angles
\(\pi-2\arctan(\sqrt p\,b)\), where the positive levels \(b\)
are affine in \(p\). For each order let \(\lambda=\sqrt h\).
In the Cayley coordinates \(z=(\lambda Z-1)/(1+\lambda Z)\),
write the ray height \(b_*=b\) at order fourteen and
\(b_*=b/\sqrt r\) at order fifteen. For modulus \(\varrho\le1\)
its inverse is \(Z=(a+i b_*)/(1+i h b_*a)\) with
\(a=(1-\varrho)/[\lambda(1+\varrho)]\).
On the factor-to-Gaussian path the
[annulus bound](MULTIVARIATE_FACTORIAL_GAUSSIAN_ANNULUS_HOMOTOPY.md#factor-bounds-and-endpoint-normalization)
gives \(\varrho\ge(1-h)^\alpha\ge1-\alpha h\), where
\(\alpha=1\) plus the larger of the two tanh caps. Thus
\(0\le a\le\alpha\lambda/(2-\alpha h)\). Column reversal and
conjugation cover the side with \(\varrho\ge1\). The checker
verifies the leading coefficient bound on the radius-three
Cayley disk and a strict projection in every clipped inverse
ray cell.

Follow the path at fixed \(p\) first to the pure Gaussian
clocks with ratio \(M/L=R\), then to the \(p=0\) scaled
Hermite anchors. The exact anchor signs place the positive
heights alternately between the two orders, beginning with
order fifteen at the largest height. The order-fifteen anchor
has an additional zero at the origin. The ray exclusions
preserve the counts. As in the preceding sector count, the
extra odd root remains real and the even polynomial has no
real roots. This proves separation for all the stated references.

The replay uses 3,595 exact projection cells and requires
only the Python standard library.

~~~sh
python3 research/factorial/image-rigidity/verify_multivariate_terminal_fifteen_near_flat.py
~~~
