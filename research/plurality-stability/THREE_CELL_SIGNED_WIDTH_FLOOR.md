# Signed midpoint and difference comparison with a width floor

Let \(p(t)\in\Delta_3\) be an arbitrary balanced width profile and let
\(b=(1/3,1/3,1/3)\), \(z=p-b\). Write \(U_r(p)\) for its independently
aligned arc objective and \(d\nu(t)=e^{-t}dt\). For the claim below use
\[
 l=7/25,\qquad M=1-3l=4/25,\qquad c_l=-9/50>\cos(2\pi l).
\]
The directed comparison on \([.892,.920]\) excludes all
nonconstant balanced laws with this width floor, for every physical
head and angular realization. It also excludes arbitrary width laws
when the relative charge below fits inside the margin.

For the conditional angular kernel with parameter \(a\), set
\[
 J_a(w)=e^{a\cos(\pi w)}/I_0(a),\qquad
 F_a(w)=\int_0^{|w|}(|w|-v)J_a(v)\,dv .
\]
Define
\[
 C(a)=F_a(M)/M^2,\qquad
 d_l(a)=\frac{(7/9)e^{-a/2}+(2/9)e^{a c_l}}{I_0(a)} .
\]
For \(s\in\Delta_3\) with all \(s_i\ge l\), the midpoint diagonal gain
satisfies
\[
 \sum_i F_a(2s_i)/2-\sum_i F_a(2b_i)/2
 \le d_l(a)|s-b|^2.
\]
To see this, the scalar second derivative of \(F_a(2w)/2\) is
\(2J_a(2w)\). Its first derivative term at \(1/3\) sums to zero.
For an increasing width, the interval from \(1/3\) to \(s_i\) is
contained in \([1/3,2/3]\), so the coefficient of \((s_i-1/3)^2\) in
the Taylor remainder is at most \(e^{-a/2}/I_0(a)\).
For a decreasing width, at segment parameter \(v\) the cosine of
twice the width angle is at most \(-\tfrac12(1-v)+v c_l\). This
follows since \(\cos\) is convex from \(2\pi l\) to \(2\pi/3\);
the angle of the actual width is at least the angle of \(b-v(b-l)\).
Convexity of the exponential and integration with \(2(1-v)\) bound
this coefficient by
\[
 [(2/3)e^{-a/2}+(1/3)e^{a c_l}]/I_0(a).
\]
In a centered three-vector its negative squared mass is at most
two thirds of its total squared mass. If there is a single negative
entry of magnitude \(d\), the two positive squared entries sum to
at least \(d^2/2\). If there are two negative entries, their squared
sum does not exceed the square of the remaining entry. Combining
the two bounds gives \(d_l(a)\).

At a pair of radii where both width triples lie in the floor triangle,
each \(|p_i(t)-p_i(s)|\) is at most \(M\), so
\(F_a(p_i(t)-p_i(s))\ge C(a)(p_i(t)-p_i(s))^2\).
Use the exact midpoint–difference formula (AP1) and expand
\(|(z(t)+z(s))/2|^2\). With
\(a=2r\sqrt{ts}/(1-r^2)\),
\(K_r=(1-r^2)^{-1}e^{-r^2(t+s)/(1-r^2)}I_0(a)\), put
\[
 A_r(t,s)=K_r(t,s)(C(a)+d_l(a)/2),\quad
 W_r(t)=\int K_r(t,s)(C(a)-d_l(a)/2)\,d\nu(s).
\]
The bound on the aligned-arc gain is
\[
 U_r(p)-S_r(T)
 \le \sum_i\langle z_i,A_r z_i\rangle-\int W_r|z|^2d\nu .
\]

## Directed comparison

As a function of \(x=r^2t/(1-r^2)\), \(W_r(t)\) increases.
The \(C\) contribution is the expected angular displacement
profile \((M-2v)_+/M^2\) in the shifted standard Gaussian angle law.
The profile is decreasing in absolute angle \(2\pi v\), so its
expectation increases with the size of the outward shift, by the
angular derivative argument in SD2. Each exponential contribution
to the \(d_l\) row uses a fixed cosine \(c\le0\), for which the row
\[
 J_c(x)=e^{-x}\int_0^\infty2u\exp(-u^2+2cu\sqrt x)\,du
\]
is decreasing. This proves monotonicity of the exact full row.

Its polar coefficient at degree \(n\ge1\) is
\[
 c_n=\int_0^M\frac{M-u}{M^2}\cos(\pi u)^n\,du
     -\tfrac12\left[\tfrac79(-1/2)^n+\tfrac29 c_l^n\right].
\]
The degree zero coefficient vanishes. All other coefficients are
positive. On the first integral's support \(\cos(\pi u)>1/2\);
thus the integral exceeds \(2^{-n-1}\), which is at least the
subtracted term. Integrating cosine multiples gives
\((1-\cos(m\pi M))/(m\pi M)^2\) for \(m\ge1\) and \(1/2\) for
\(m=0\). The directed finite sums bound the row from below at every
positive step endpoint. The degree-one term alone bounds the
\(\sqrt{x}\) initial panel. Monotonicity then supplies the same lower
row throughout the rate slab.

The operator \(A_r\) has Fourier coefficients of its radial-angular
kernel
\[
 A_r=K_r+\sum_{m\ge1} \left(
 \frac{2(1-\cos(m\pi M))}{(m\pi M)^2}
 +\frac79\cos(2m\pi/3)+\frac29\cos(m\arccos(c_l))
 \right)K_{r,m},
\]
where \(K_{r,m}\) is the same radial kernel with \(I_m\) replacing
\(I_0\). The \(m=0\) coefficient is exactly one. Use the signed
finite Gram comparison of AP7 with no positive probe penalty.
Positive weights take the upper rate and negative weights the lower
rate. The basis uses the upper rate and ordinary centering in the
reciprocal-row Gram, just as in AP7. The high-degree positive tail
in a fixed angular block uses the geometric trace bound of AP7.
For \(m\le2N\) those tails begin above \(2N\) and the sum of their
positive coefficients is bounded by \(2N+2/(3M^2)\). For \(m>2N\)
the coefficients are bounded by \(1+4/(\pi M(2N+1))^2\), with
their corresponding geometric \(r^m\) tails. The radial block
has its original separate \(r^{2N+2}\) tail. Add these three tails
before checking a coefficient strictly below one.

## Profiles with arbitrary floor violations

This argument also gives a relative comparison without a global
pointwise floor. Let \(B=\{t:\min_i p_i(t)<l\}\) and write
\(\mathscr E=B\times\mathbb R_+\cup\mathbb R_+\times B\). Charge
\[
 {\cal C}_r(p)=\iint_{\mathscr E} K_r(t,s)
 \left[
   (d_a-d_l(a))_+|(z(t)+z(s))/2|^2+
   \tfrac12(C(a)-F_a(1))|z(t)-z(s)|^2
 \right]d\nu(t)d\nu(s),
\]
where \(d_a=6(S_a(0,1/2,1/2)-S_a(b))\) is the AP sharp diagonal
coefficient. The charge is nonnegative, since \(F_a(v)/v^2\)
decreases with \(v\). On the bad pairs, use the unconditional
AP midpoint and difference bound; it exceeds the floor-based
formula by at most precisely the integrand in this charge.
Consequently, if the directed Gram and its tail sum give coefficient
\(c<1\) with lower row \(W_{\rm lo}\), every such profile satisfies
\[
 U_r(p)-S_r(T)
 \le -(1-c)\int W_{\rm lo}|z|^2d\nu+{\cal C}_r(p).
\]
This test retains the same balanced profile in both terms. It has no
additive error and permits arbitrary violations of the pointwise
floor wherever the explicitly weighted debit is absorbed.

The directed verifier covers \([.892,.920]\) with nine slabs of
length \(.003\) and a final slab of length \(.001\). On the
first nine slabs the finite cap is \(.996\) and the tail is
less than \(.001\) at \(N=78\). On the last slab the finite cap
is \(.99\) and the tail is less than \(.0013\) at \(N=76\).
All slabs use row refinement four. In particular,
\[
 U_r(p)-S_r(T)<0\quad\text{if}\quad 0<\int W_{\rm lo}|z|^2\,d\nu
 \quad\text{and}\quad
 {\cal C}_r(p)<.003\int W_{\rm lo}|z|^2\,d\nu .                 \tag{SF1}
\]
The last slab permits \(.0087\) in place of \(.003\).
There are no floor violations when \(p_i\ge.28\) almost everywhere.
The older \([.892,.920]\) signed Taylor box requires
\(|p_i-1/3|\le.08\). Here positive excursions up to \(8/75\)
are allowed and the debit can pay for arbitrary excursions on
exceptional radii. Equal widths are covered by strict angular
comparison.

For an attained example, cycle \((11/25,7/25,7/25)\) through
the three equal-survival radial panels. The ordinary masses are
exactly \(1/3\), and the ordered first pair lies in
\((.04918,.04919)\times(.03393,.03394)\), outside both
named first rectangles, the far corner and the old \(.0259\)
small-head region from the lower-rate comparison. The same profile
exceeds the signed Taylor box and fails the three TE1 gates and
TT1, with respective directed gate values above \(.2515\) and
\(.4772\). Inequality (SF1) excludes every angular realization.

The finer floating-point row at a floor of \(.25\) gave ratio
above one at \(.920\); the initial coarse ratio below one was
insufficient. This identifies a limitation of that tested quadratic
comparison.

[Directed floor comparison](check_three_cell_signed_width_floor.py)
· [Midpoint–difference identity and comparison method](THREE_CELL_SHARP_ALIGNED_PAIR.md)
· [Earlier signed width box](THREE_CELL_HIGH_ALIGNED_HERMITE.md).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_signed_width_floor.py
~~~

## The sharp floor-restricted midpoint

For \(1/4\le l<1/3\), write \(d=1/3-l\). The exact largest
coefficient of \(|s-b|^2\) in the midpoint diagonal on
\(\{s\in\Delta_3:\min_i s_i\ge l\}\) is
\[
 d^\sharp_l(a)=\frac{1}{I_0(a)}\int_0^1 2(1-v)
 \left[
   \frac23 e^{a\cos(2\pi(1/3-dv))}
       +\frac13 e^{a\cos(2\pi(1/3+dv/2))}
 \right]dv .                                                 \tag{SF2}
\]
It is attained at \(s=(l,(1-l)/2,(1-l)/2)\). It can replace
\(d_l(a)\) both in the signed operator and in the two-end debit,
with the debit recomputed using the same midpoint bound.

To prove this, use the scalar function \(f(x)=F_a(2x)/2\) and
subtract its tangent at \(b_i=1/3\). On the permitted width
interval \([l,1-2l]\subset[1/4,1/2]\), \(f''\) is nonincreasing
and convex, since \(f''(x)=2\exp(a\cos(2\pi x))/I_0(a)\).
Write \(A_\pm(x)\) for the corresponding scalar Taylor
remainder at \(b_i\pm x\), divided by \(x^2\).
Set \(A_0=f''(1/3)/2\) and \(R(x)=(2A_-(x)+A_+(x/2))/3\)
for \(0\le x\le d\), with continuous values at zero.
By convexity and monotonicity of \(f''\), the integrand of
\(R(x)\) is nondecreasing in \(x\), and \(R(x)\ge A_0\).

For a vector with one negative deviation of magnitude \(x\) and
two nonnegative deviations \(v,w\), the latter sum to \(x\).
On the positive side the remainder has second derivative
at most \(2A_0\). Thus the sum of the latter two remainders
is at most \(2(x/2)^2A_+(x/2)+A_0(v^2+w^2-x^2/2)\).
Use \(A_0\le R(x)\) to divide the total by \(x^2+v^2+w^2\)
and bound it by \(R(x)\le R(d)\). For two negative
deviations the negative squared fraction is at most \(1/2\),
and \(A_-(x)\le A_-(d)\). The ratio is at most
\((A_-(d)+A_0)/2\). Convexity of \(f''\) gives
\(A_-(d)-A_0\ge2(A_0-A_+(d/2))\), by comparing the
secants at distances \(dv\) and \(dv/2\) on opposite sides
of \(1/3\). Hence \((A_-(d)+A_0)/2\le R(d)=d^\sharp_l(a)\).

For directed computation, each cosine curve in (SF2) can be
bounded above by its maximum on a rational integration step,
with step mass given by integrating \(2(1-v)\) exactly.
All these cosine bounds are nonpositive. Their analogues of
the positive row coefficients remain nonnegative in every
degree because
\[
 \cos(\pi u)\ge\cos(\pi(1-3l))\ge \cos(\pi l)
       \ge |c|\qquad(0\le u\le1-3l)
\]
for each cosine atom \(c\) of the upper quadrature. The exact
full row is again increasing by the same two monotonicity
arguments as before. Thus the original reciprocal-row Gram
and signed tail method applies to (SF2).

## The continuous extension to .930

For \(l=.28\), use twelve steps for each of the two curves in
(SF2), rounding the maximal cosine on each step upward to a
multiple of \(10^{-6}\). The resulting sharper instance of
(SF1) covers \([.920,.930]\), using the lower row from that
quadrature and including all physical heads. The two-end
exception debit uses the same upper quadrature coefficient
\(d_l(a)\) in place of its original two-atom estimate.

The directed slabs have endpoints
\[
 .920,\ .922,\ .924,\ .926,\ .928,\ .929,\ .930 .
\]
The first two use Laguerre degree \(88\) and positive cap
\(.9994\); the remaining four use degree \(100\) and
cap \(.9997\). All six refine the lower row by a factor
eight. The directed tails are less than \(.00043\) and
\(.00026\) for the respective groups. Thus the loss bound
on \([.920,.930]\) is strict whenever
\[
 {\cal C}_r(p)<.00004\int W_{\rm lo}|z|^2\,d\nu
        \quad\text{and}\quad \int W_{\rm lo}|z|^2\,d\nu>0 .
                                                               \tag{SF3}
\]
In particular, together with (SF1), every width law with
all widths at least \(.28\) is covered across \([.892,.930]\).
The same checker runs both collections of slabs.
