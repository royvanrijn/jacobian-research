# Arbitrary integer twists at a private unit and a shared unit gap

Orient the unique private row as \((1,0)\). Take exactly one
unequal shared row, either \((a+1,a)\) or \((a,a+1)\), where
\(a\ge1\) is an integer. Let \(Q_m\) be the ordinary moment
polynomial in the coefficient of the second column, setting
the first coefficient to one. Equal rows can be discarded.

**Theorem.** For every \(n\ge1,\ N=n+1,\ t\in\mathbb Z\),
\[
                  Q_n(z),\qquad Q_N((N/n)^t z)
\]
are coprime over every characteristic-zero field. Consequently
there is a computable absolute \(\tau_*>0\) such that these
supports augmented by **any** finite set of positive shared
rows of combined curvature
\[
           \tau=\sum_{\rm added}\frac{(b_i-a_i)^2}{\max(a_i,b_i)}
                          <\tau_*
\]
satisfy SFC(2) at every order, with no restriction on the signed
degree difference of the added rows. The bound is unevaluated.

For example with \(a=1\) the decreasing row \((2,1)\) has
shared curvature \(1/2\) and directed endpoint sum
\(\sum (b_i-a_i)^2/b_i=1\). Every nontrivial augmentation
raises the latter above one. The argument here uses the
integrality of the twist in the physical moment problem.
It gives no general comparison under arbitrary positive
rescalings.

## Two monic polynomials

For \(a\ge2\) the
[mixed velocity theorem](MULTIVARIATE_PRIVATE_ONE_MIXED_VELOCITY.md)
applies because \(1/(a+1)\le1/3\).
For \(n<14\) use the
[short orders](MULTIVARIATE_ONE_PRIVATE_ENTROPY_THIRTEEN.md#matching-the-long-phase-hypotheses)
and [terminal fourteen](MULTIVARIATE_TERMINAL_FOURTEEN_ALL_PROFILES.md).
These arguments give separation under all positive rescalings.
For the remaining \(a=1,\ n\ge14\), the untwisted case follows
for \((2,1)\) by the
[shared unit-gap resolvent](MULTIVARIATE_ONE_PRIVATE_SHARED_UNIT_ALL_SHAPES.md)
after reversing the columns, and for \((1,2)\) by
[linked beta coprimality](LINKED_BETA_ONE_PRIVATE_BOUNDARY_ALL_ORDERS.md)
at shape one.

Suppose now \(a=1,\ n\ge14,\ t\ne0\).
For \((2,1)\) divide by a constant and for \((1,2)\) divide
by a constant and reverse the polynomial. The resulting monic
integer polynomials have coefficients \(d_{m,j}\) in ascending
order given respectively by
\[
           \frac{(2m-j)!}{j!},\qquad \binom{2m-j}{m}.
\]
Indeed the private unit cancels the factorial of \(m-k\)
in the binomial coefficient. The relevant variable is \(z\)
in the first case and \(1/z\) in the second.

If there were a common root, the two monic polynomials would
have algebraic integer roots \(\alpha_n,\alpha_N\) with
\(\alpha_N/\alpha_n=(N/n)^b\), where \(b=t\) or \(-t\).
Both are nonreal. The even moment is strictly positive on
real arguments by integration against independent exponential
densities, and both constant terms are nonzero.

We adapt the [prime-power argument for two private units](MULTIVARIATE_PRIVATE_UNIT_MATCHED_TANH_GEOMETRIC_AND_INTEGER_TWISTS.md#the-newton-polygon-for-the-single-shared-unit-gap-row).
Here the extra factorial and both signs of the twist require
a bound at **both** orders with the same prime. Write
\(q=p^s\) for an exact prime-power divisor of \(nN\) chosen
below. At every extension of the \(p\)-adic valuation,
normalized by \(v_p(p)=1\), one fixed member of the pair
has valuation at least \(s\). Indeed the valuation of the
ratio is either \(s|b|\) or \(-s|b|\), and both valuations
are nonnegative. This also applies to every conjugate of
that member.

## A valuation bound for either order

For both \(m=n,N\) we will have
\[
       v_p\left((2m)_{\underline j}\,j!\right)<s j,
                   \qquad 2\le j\le m,                         \tag{1}
\]
where the underline denotes a falling product.
For the first monic polynomial the expression inside
\(v_p\) is \(d_{m,0}/d_{m,j}\). For the second this ratio
is \((2m)_{\underline j}/(m)_{\underline j}\), so (1) is
also sufficient. After substituting \(p^s x\) for the variable,
every term of degree at least two has coefficient valuation
strictly larger than the constant coefficient valuation.
Dividing by the lowest coefficient power of \(p\) thus gives a
nonzero reduction of degree at most one. There is at most one
integral root in the algebraic closure of \(\mathbb Q_p\).
Indeed if there were two distinct such roots, their difference
quotient would have to vanish. When the linear coefficient is
a unit that quotient is a unit, and otherwise the constant
term is a unit and no integral root exists. But the nonreal
member above has at least two distinct conjugates, which after
division by \(p^s\) are integral. This is a contradiction.

## Choice of prime and proof of (1)

Take the largest prime power dividing \(nN\) if it is at least
11. Otherwise \(nN\) divides \(\operatorname{lcm}(1,\ldots,10)
=2520\), so \(14\le n\le49\). The divisors in this range whose
successor also divides 2520 are \(14,20,35\), by listing the
divisors of \(2^3\cdot3^2\cdot5\cdot7\). In each of these
three cases take \(q=p=7\).

First let \(2\le j\le q-2\). One order is divisible by \(q\)
exactly at exponent \(s\), and the other differs from it by
one. Put \(\delta=v_p(2)\). The valuation in (1) is at most
\[
                     s+\delta+(2j-2)/(p-1).
\]
In fact if \(q\mid m\), the first factor \(2m\) costs
\(s+\delta\), and the rest of the falling product costs
\(v_p((j-1)!)\). If \(m\) is one less than the divisible order,
the falling product costs \(v_p((j+1)!)\) since \(j+1<q\).
If \(m\) is one more, the first two factors cost \(\delta\),
the next when present costs \(s+\delta\), and any remainder
costs \(v_p((j-3)!)\). These estimates give the display by
\(v_p(k!)\le(k-1)/(p-1)\) for \(k\ge1\), from the base-\(p\)
digit sum formula, with \(0!=1\).
The bound is strictly below \(sj\) since
\(s>\delta+2/(p-1)\) for the chosen prime powers.

For \(j\ge q-1\), write the product as
\(\binom{2m}{j}(j!)^2\). Each level \(p^i\le 2m\) contributes
at most one to the binomial valuation by the factorial floor
formula. Thus it suffices to show
\[
         (q-1)(\log q-2\log p/(p-1))>\log(2m).
\]
At \(q=7\) this follows from \(2m\le72<7^4\).
Otherwise put \(L(q)=\operatorname{lcm}(1,\ldots,q)\).
Since \(nN\mid L(q)\), we have \(2m\le\sqrt{6L(q)}\).
Use the [elementary bound](MULTIVARIATE_PRIVATE_UNIT_MATCHED_TANH_GEOMETRIC_AND_INTEGER_TWISTS.md#the-elementary-bound-for-the-largest-prime-power)
\(L(q)\le q4^q\) and \(p\le 2^{p-1}\).
It remains to check
\[
             (q-1)\log(q/4)> q\log2+\tfrac12\log(6q).
\]
At 11 this is \(11^{20}>66\cdot2^{62}\), and the difference
is increasing for real \(q\ge11\) by differentiation.
This proves (1) and the coprimality assertion, which transfers
by rational Bézout identities.

## Adding arbitrary shared rows

Use the [ordinary core stability theorem](MULTIVARIATE_ARBITRARY_CORE_TWISTED_TAIL_STABILITY.md#the-finite-set-and-the-stability-constant)
for the two cores at \(a=1\). Both exceptional twist sets
in its formula (1) are empty by the proof above. Take the
minimum of the two computable tolerances in its formula (2)
and \(1/24\) for \(\tau_*\). For \(a\ge2\) the entire augmented
curvature is then below \(1/3+1/24=3/8\), as required by the
mixed velocity theorem. This use of stability depends on the
[absolute terminal cutoff](MULTIVARIATE_EFFECTIVE_ABSOLUTE_EVENTUAL_ANGLES.md),
whose numerical value is unknown here.
